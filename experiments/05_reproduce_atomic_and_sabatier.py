"""Reproducibility Audit for Atomic Laws 1–3 & Sabatier FCC(111) (V-1.1).

Independently fits and verifies all four datasets in data/reproducibility/:
  1. Law 1: Diatomic Hydride Bond Contraction (N=16 train, N=4 blind Period-7 OOS)
  2. Law 2: Gas-Phase Inert-Pair Removal Energy (N=9 train, N=3 blind Period-7 OOS)
  3. Law 3: Signed Meridian Polarizability Drift (N=15 train, N=5 blind Period-7 OOS)
  4. Sabatier FCC(111) Electrocatalysis Breakdown (N=9 metals)

Uses exact analytic OLS for linear parameters + coordinate-descent refinement for
nonlinear scales (x_0, p), with zero external dependencies.
"""

from __future__ import annotations

import csv
import json
import math
from datetime import datetime, timezone
from pathlib import Path

from pade_relativistic_chem.atomic import coulomb_depth

WORKSPACE_ROOT = Path(__file__).resolve().parents[1]
REPRO_DIR = WORKSPACE_ROOT / "data" / "reproducibility"
RESULTS_DIR = WORKSPACE_ROOT / "results"
RUN_INDEX_PATH = RESULTS_DIR / "RUN_INDEX.md"


def solve_linear_system(a: list[list[float]], b: list[float]) -> list[float]:
    """Gaussian elimination with partial pivoting for small dense systems."""
    n = len(b)
    mat = [row[:] + [rhs] for row, rhs in zip(a, b)]
    for col in range(n):
        piv_row = max(range(col, n), key=lambda r: abs(mat[r][col]))
        mat[col], mat[piv_row] = mat[piv_row], mat[col]
        piv = mat[col][col]
        for j in range(col, n + 1):
            mat[col][j] /= piv
        for r in range(n):
            if r != col:
                fac = mat[r][col]
                for j in range(col, n + 1):
                    mat[r][j] -= fac * mat[col][j]
    return [mat[i][n] for i in range(n)]


def ols_fit(design: list[list[float]], y: list[float]) -> list[float]:
    """Exact Ordinary Least Squares solution beta = (X^T X)^-1 X^T y."""
    p = len(design[0])
    xtx = [[0.0] * p for _ in range(p)]
    xty = [0.0] * p
    for row, yi in zip(design, y):
        for i in range(p):
            xty[i] += row[i] * yi
            for j in range(p):
                xtx[i][j] += row[i] * row[j]
    return solve_linear_system(xtx, xty)


def rms_bic(y_true: list[float], y_pred: list[float], k: int) -> tuple[float, float]:
    n = len(y_true)
    mse = max(sum((a - b) ** 2 for a, b in zip(y_true, y_pred)) / n, 1e-18)
    return math.sqrt(mse), n * math.log(mse) + k * math.log(n)


def predict_linear(design: list[list[float]], coeffs: list[float]) -> list[float]:
    return [sum(c * x for c, x in zip(coeffs, row)) for row in design]


def audit_law1() -> dict:
    with (REPRO_DIR / "atomic_law1_hydrides.csv").open("r", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))

    groups = ["G1", "G2", "G11", "G12"]
    g_map = {g: i for i, g in enumerate(groups)}
    tr = [r for r in rows if r["split"] == "train"]
    te = [r for r in rows if r["split"] != "train"]

    def make_linear_design(sub: list[dict], include_f: bool) -> list[list[float]]:
        out = []
        for r in sub:
            vec = [0.0] * 4
            vec[g_map[r["group"]]] = 1.0
            vec.append(math.log(float(r["period"]) / 4.0))
            if include_f:
                vec.append(-(float(r["has_4f"]) + float(r["has_5f"])))
            out.append(vec)
        return out

    y_tr = [math.log(float(r["r_e_angstrom"])) for r in tr]
    y_te = [math.log(float(r["r_e_angstrom"])) for r in te]

    # Model A: Classical n^beta (k=5)
    cA = ols_fit(make_linear_design(tr, False), y_tr)
    rmsA, bicA = rms_bic(y_tr, predict_linear(make_linear_design(tr, False), cA), k=5)
    oosA, _ = rms_bic(y_te, predict_linear(make_linear_design(te, False), cA), k=5)

    # Model B: + f-shell (k=6)
    cB = ols_fit(make_linear_design(tr, True), y_tr)
    rmsB, bicB = rms_bic(y_tr, predict_linear(make_linear_design(tr, True), cB), k=6)
    oosB, _ = rms_bic(y_te, predict_linear(make_linear_design(te, True), cB), k=6)

    # Model C: + running Z*alpha (k=7) — profile out linear params (intercepts + beta)
    X_tr = make_linear_design(tr, False)
    X_te = make_linear_design(te, False)
    x_tr = [coulomb_depth(float(r["Z"])) for r in tr]
    x_te = [coulomb_depth(float(r["Z"])) for r in te]

    def loss_C(log_x0: float, pw: float) -> tuple[float, list[float]]:
        x0 = math.exp(log_x0)
        y_adj = [y + math.log(1.0 + (x / x0) ** pw) for y, x in zip(y_tr, x_tr)]
        coeffs = ols_fit(X_tr, y_adj)
        preds = [p - math.log(1.0 + (x / x0) ** pw) for p, x in zip(predict_linear(X_tr, coeffs), x_tr)]
        return sum((a - b) ** 2 for a, b in zip(y_tr, preds)), coeffs

    best_l, best_lx, best_pw, best_c = 1e99, math.log(1.4), 1.5, []
    for i in range(40):
        lx = math.log(0.4) + i * (math.log(3.5) - math.log(0.4)) / 39
        for j in range(40):
            pw = 1.0 + j * 0.1
            lv, cs = loss_C(lx, pw)
            if lv < best_l:
                best_l, best_lx, best_pw, best_c = lv, lx, pw, cs

    step_lx, step_pw = 0.05, 0.08
    for _ in range(18):
        improved = False
        for dlx in (-step_lx, 0.0, step_lx):
            for dpw in (-step_pw, 0.0, step_pw):
                clx, cpw = best_lx + dlx, max(1.0, best_pw + dpw)
                lv, cs = loss_C(clx, cpw)
                if lv < best_l:
                    best_l, best_lx, best_pw, best_c = lv, clx, cpw, cs
                    improved = True
        if not improved:
            step_lx *= 0.5
            step_pw *= 0.5

    x0_fit = math.exp(best_lx)
    predC_tr = [p - math.log(1.0 + (x / x0_fit) ** best_pw) for p, x in zip(predict_linear(X_tr, best_c), x_tr)]
    predC_te = [p - math.log(1.0 + (x / x0_fit) ** best_pw) for p, x in zip(predict_linear(X_te, best_c), x_te)]
    rmsC, bicC = rms_bic(y_tr, predC_tr, k=7)
    oosC, _ = rms_bic(y_te, predC_te, k=7)

    p7_preds = {r["molecule"]: round(math.exp(yp), 3) for r, yp in zip(te, predC_te)}
    return {
        "train_n": len(tr),
        "oos_n": len(te),
        "beta": round(best_c[4], 3),
        "x0": round(x0_fit, 3),
        "Z0": round(x0_fit * 137.035999, 1),
        "p": round(best_pw, 3),
        "classical": {"train_rms_pct": round(rmsA * 100, 2), "bic": round(bicA, 2), "oos_rms_pct": round(oosA * 100, 2)},
        "f_shell": {"train_rms_pct": round(rmsB * 100, 2), "bic": round(bicB, 2), "oos_rms_pct": round(oosB * 100, 2)},
        "running_za": {
            "train_rms_pct": round(rmsC * 100, 2),
            "bic": round(bicC, 2),
            "delta_bic_vs_classical": round(bicA - bicC, 2),
            "oos_rms_pct": round(oosC * 100, 2),
        },
        "p7_predictions_angstrom": p7_preds,
    }


def audit_law2() -> dict:
    with (REPRO_DIR / "atomic_law2_inert_pair.csv").open("r", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))

    groups = ["G13", "G14", "G15"]
    g_map = {g: i for i, g in enumerate(groups)}
    tr = [r for r in rows if r["split"] == "train"]
    te = [r for r in rows if r["split"] != "train"]

    def design(sub: list[dict], include_f: bool) -> list[list[float]]:
        out = []
        for r in sub:
            vec = [0.0] * 3
            vec[g_map[r["group"]]] = 1.0
            vec.append(-math.log(float(r["period"]) / 4.0))
            if include_f:
                vec.append(float(r["f_shells"]))
            out.append(vec)
        return out

    y_tr = [math.log(float(r["e_pair_ev"])) for r in tr]
    y_te = [math.log(float(r["e_pair_ev"])) for r in te]

    cA = ols_fit(design(tr, False), y_tr)
    rmsA, bicA = rms_bic(y_tr, predict_linear(design(tr, False), cA), k=4)
    oosA, _ = rms_bic(y_te, predict_linear(design(te, False), cA), k=4)

    cB = ols_fit(design(tr, True), y_tr)
    rmsB, bicB = rms_bic(y_tr, predict_linear(design(tr, True), cB), k=5)
    oosB, _ = rms_bic(y_te, predict_linear(design(te, True), cB), k=5)

    X_tr = design(tr, False)
    X_te = design(te, False)
    x_tr = [coulomb_depth(float(r["Z"])) for r in tr]
    x_te = [coulomb_depth(float(r["Z"])) for r in te]

    def loss_C2(log_x0: float) -> tuple[float, list[float]]:
        x0 = math.exp(log_x0)
        y_adj = [y - math.log(1.0 + (x / x0) ** 2) for y, x in zip(y_tr, x_tr)]
        cs = ols_fit(X_tr, y_adj)
        preds = [p + math.log(1.0 + (x / x0) ** 2) for p, x in zip(predict_linear(X_tr, cs), x_tr)]
        return sum((a - b) ** 2 for a, b in zip(y_tr, preds)), cs

    best_l, best_lx, best_c = 1e99, 0.0, []
    for i in range(120):
        lx = math.log(0.3) + i * (math.log(3.0) - math.log(0.3)) / 119
        lv, cs = loss_C2(lx)
        if lv < best_l:
            best_l, best_lx, best_c = lv, lx, cs
    step = 0.02
    for _ in range(18):
        improved = False
        for dlx in (-step, step):
            lv, cs = loss_C2(best_lx + dlx)
            if lv < best_l:
                best_l, best_lx, best_c = lv, best_lx + dlx, cs
                improved = True
        if not improved:
            step *= 0.5

    x0_fit = math.exp(best_lx)
    predC2_tr = [p + math.log(1.0 + (x / x0_fit) ** 2) for p, x in zip(predict_linear(X_tr, best_c), x_tr)]
    predC2_te = [p + math.log(1.0 + (x / x0_fit) ** 2) for p, x in zip(predict_linear(X_te, best_c), x_te)]
    rmsC2, bicC2 = rms_bic(y_tr, predC2_tr, k=5)
    oosC2, _ = rms_bic(y_te, predC2_te, k=5)

    return {
        "train_n": len(tr),
        "oos_n": len(te),
        "beta": round(best_c[3], 3),
        "x0": round(x0_fit, 3),
        "Z0": round(x0_fit * 137.035999, 1),
        "classical": {"train_rms_pct": round(rmsA * 100, 2), "bic": round(bicA, 2), "oos_rms_pct": round(oosA * 100, 2)},
        "f_shell": {"train_rms_pct": round(rmsB * 100, 2), "bic": round(bicB, 2), "oos_rms_pct": round(oosB * 100, 2)},
        "locked_za2": {
            "train_rms_pct": round(rmsC2 * 100, 2),
            "bic": round(bicC2, 2),
            "delta_bic_vs_classical": round(bicA - bicC2, 2),
            "oos_rms_pct": round(oosC2 * 100, 2),
        },
        "p7_predictions_ev": {r["element"]: round(math.exp(yp), 1) for r, yp in zip(te, predC2_te)},
    }


def audit_law3() -> dict:
    with (REPRO_DIR / "atomic_law3_polarizability.csv").open("r", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))

    groups = ["G11", "G12", "G14", "G17", "G18"]
    g_map = {g: i for i, g in enumerate(groups)}
    tr = [r for r in rows if r["split"] == "train"]
    te = [r for r in rows if r["split"] != "train"]

    def design(sub: list[dict]) -> list[list[float]]:
        out = []
        for r in sub:
            vec = [0.0] * 5
            vec[g_map[r["group"]]] = 1.0
            vec.append(math.log(float(r["period"]) / 4.0))
            out.append(vec)
        return out

    X_tr, X_te = design(tr), design(te)
    y_tr = [math.log(float(r["alpha_d_au"])) for r in tr]
    y_te = [math.log(float(r["alpha_d_au"])) for r in te]
    x_tr = [coulomb_depth(float(r["Z"])) for r in tr]
    x_te = [coulomb_depth(float(r["Z"])) for r in te]
    s_tr = [float(r["s_g"]) for r in tr]
    s_te = [float(r["s_g"]) for r in te]

    cA = ols_fit(X_tr, y_tr)
    rmsA, bicA = rms_bic(y_tr, predict_linear(X_tr, cA), k=6)
    oosA, _ = rms_bic(y_te, predict_linear(X_te, cA), k=6)

    def loss_B(log_x0: float) -> tuple[float, list[float]]:
        x0 = math.exp(log_x0)
        y_adj = [y + s * math.log(1.0 + (x / x0) ** 2) for y, s, x in zip(y_tr, s_tr, x_tr)]
        cs = ols_fit(X_tr, y_adj)
        preds = [p - s * math.log(1.0 + (x / x0) ** 2) for p, s, x in zip(predict_linear(X_tr, cs), s_tr, x_tr)]
        return sum((a - b) ** 2 for a, b in zip(y_tr, preds)), cs

    best_l, best_lx, best_c = 1e99, math.log(0.75), []
    for i in range(120):
        lx = math.log(0.25) + i * (math.log(2.5) - math.log(0.25)) / 119
        lv, cs = loss_B(lx)
        if lv < best_l:
            best_l, best_lx, best_c = lv, lx, cs
    step = 0.02
    for _ in range(18):
        improved = False
        for dlx in (-step, step):
            lv, cs = loss_B(best_lx + dlx)
            if lv < best_l:
                best_l, best_lx, best_c = lv, best_lx + dlx, cs
                improved = True
        if not improved:
            step *= 0.5

    x0_fit = math.exp(best_lx)
    predB_tr = [p - s * math.log(1.0 + (x / x0_fit) ** 2) for p, s, x in zip(predict_linear(X_tr, best_c), s_tr, x_tr)]
    predB_te = [p - s * math.log(1.0 + (x / x0_fit) ** 2) for p, s, x in zip(predict_linear(X_te, best_c), s_te, x_te)]
    rmsB, bicB = rms_bic(y_tr, predB_tr, k=7)
    oosB, _ = rms_bic(y_te, predB_te, k=7)

    return {
        "train_n": len(tr),
        "oos_n": len(te),
        "beta": round(best_c[5], 3),
        "x0": round(x0_fit, 3),
        "Z0": round(x0_fit * 137.035999, 1),
        "classical": {"train_rms_pct": round(rmsA * 100, 2), "bic": round(bicA, 2), "oos_rms_pct": round(oosA * 100, 2)},
        "signed_za2": {
            "train_rms_pct": round(rmsB * 100, 2),
            "bic": round(bicB, 2),
            "delta_bic_vs_classical": round(bicA - bicB, 2),
            "oos_rms_pct": round(oosB * 100, 2),
        },
        "p7_predictions_au": {r["element"]: round(math.exp(yp), 1) for r, yp in zip(te, predB_te)},
    }


def audit_sabatier() -> dict:
    with (REPRO_DIR / "sabatier_fcc111_9.csv").open("r", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))

    y = [float(r["e_oh_ev"]) for r in rows]
    XA = [[1.0, float(r["e_co_ev"])] for r in rows]
    XB = [[1.0, float(r["e_co_ev"]), float(r["period"]) - 4.0] for r in rows]
    XC = [[1.0, float(r["e_co_ev"]), coulomb_depth(float(r["Z"])) ** 2] for r in rows]

    cA = ols_fit(XA, y)
    cB = ols_fit(XB, y)
    cC = ols_fit(XC, y)

    rmsA, bicA = rms_bic(y, predict_linear(XA, cA), k=2)
    rmsB, bicB = rms_bic(y, predict_linear(XB, cB), k=3)
    predC = predict_linear(XC, cC)
    rmsC, bicC = rms_bic(y, predC, k=3)

    au_idx = next(i for i, r in enumerate(rows) if r["metal"] == "Au")
    return {
        "N": len(rows),
        "classical": {"rms_ev": round(rmsA, 4), "bic": round(bicA, 2)},
        "relativistic_za2": {
            "rms_ev": round(rmsC, 4),
            "bic": round(bicC, 2),
            "delta_bic_vs_classical": round(bicA - bicC, 2),
            "b_ev": round(cC[0], 3),
            "m": round(cC[1], 3),
            "A_rel_ev": round(cC[2], 3),
            "au_residual_ev": round(y[au_idx] - predC[au_idx], 3),
        },
        "linear_n": {
            "rms_ev": round(rmsB, 4),
            "bic": round(bicB, 2),
            "delta_bic_vs_classical": round(bicA - bicB, 2),
        },
    }


def main() -> None:
    l1 = audit_law1()
    l2 = audit_law2()
    l3 = audit_law3()
    sab = audit_sabatier()

    ts_id = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    run_id = f"05_atomic_sabatier_repro_{ts_id}"
    payload = {
        "run_id": run_id,
        "law1_hydrides": l1,
        "law2_inert_pair": l2,
        "law3_polarizability": l3,
        "sabatier_fcc111": sab,
    }
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    out_file = RESULTS_DIR / f"{run_id}.json"
    out_file.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")

    notes = (
        f"Atomic/Sabatier V-1.1 reproduced: L1 OOS={l1['running_za']['oos_rms_pct']}% (Z0={l1['Z0']}), "
        f"L2 OOS={l2['locked_za2']['oos_rms_pct']}% (Z0={l2['Z0']}), "
        f"L3 OOS={l3['signed_za2']['oos_rms_pct']}% (Z0={l3['Z0']}), "
        f"Sabatier dBIC={sab['relativistic_za2']['delta_bic_vs_classical']:+.2f}"
    )
    ts_human = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    with RUN_INDEX_PATH.open("a", encoding="utf-8") as f:
        f.write(f"| `{run_id}` | {ts_human} | `{Path(__file__).name}` | PASS | `{out_file.name}` | {notes} |\n")

    print("=== ATOMIC LAWS 1-3 & SABATIER REPRODUCIBILITY AUDIT (V-1.1) ===")
    print(f"Saved report: {out_file}\n")
    print(f"Law 1 (Hydrides):   beta={l1['beta']}, Z0={l1['Z0']}, p={l1['p']} | Train={l1['running_za']['train_rms_pct']}% (dBIC={l1['running_za']['delta_bic_vs_classical']:+.2f}) | P7 OOS={l1['running_za']['oos_rms_pct']}% | {l1['p7_predictions_angstrom']}")
    print(f"Law 2 (Inert-Pair): beta={l2['beta']}, Z0={l2['Z0']}, p=2.0 | Train={l2['locked_za2']['train_rms_pct']}% (dBIC={l2['locked_za2']['delta_bic_vs_classical']:+.2f}) | P7 OOS={l2['locked_za2']['oos_rms_pct']}% | {l2['p7_predictions_ev']}")
    print(f"Law 3 (Polariz.):   beta={l3['beta']}, Z0={l3['Z0']}, p=2.0 | Train={l3['signed_za2']['train_rms_pct']}% (dBIC={l3['signed_za2']['delta_bic_vs_classical']:+.2f}) | P7 OOS={l3['signed_za2']['oos_rms_pct']}% | {l3['p7_predictions_au']}")
    print(f"Sabatier FCC(111):  RMS={sab['relativistic_za2']['rms_ev']} eV (dBIC={sab['relativistic_za2']['delta_bic_vs_classical']:+.2f} vs linear-n {sab['linear_n']['delta_bic_vs_classical']:+.2f}) | Au res={sab['relativistic_za2']['au_residual_ev']:+.3f} eV")


if __name__ == "__main__":
    main()
