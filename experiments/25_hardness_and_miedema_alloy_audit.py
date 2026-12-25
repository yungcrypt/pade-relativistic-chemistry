"""Experiment 25: Zero-Parameter Parr-Pearson Chemical Hardness (m = 1, Z_0 = 193.80)
and Conjugate Metallic Interface Audit (Miedema phi*, n_ws^(1/3)) for Binary FCC Alloys.

Reproduces two key extensions for Paper II with zero external dependencies:
  1. Parr-Pearson chemical hardness 2*eta = I_1 - EA ~ <1/r> obeys the exact
     zero-parameter m = 1 Dirac Pade [0/2] scale Z_0(1) = sqrt(2)/alpha = 193.80,
     cutting blind hardness errors 2-3x across Au, E119, and Ts and halving
     blind Gold EA error (-40.94% -> -18.37%) via EA = I_1[m=2] - 2*eta[m=1].
     Also quantifies subtraction noise amplification on E119 and the Rg 6d^9 7s^2
     orbital phase transition.
  2. Binary FCC alloy mixing enthalpies (N = 10 Hultgren equiatomic alloys):
     proves gas-phase Pauling chi fails (dBIC = -1.51, LOSO = 7.86 kJ/mol),
     whereas the solid-state Miedema metallic conjugate boundary pair
     (phi*, n_ws^(1/3)) achieves RMS = 3.23 kJ/mol, LOSO = 3.41 kJ/mol,
     dBIC = +11.20 — and adding an extra relativistic alloy operator degrades
     LOSO (6.29 kJ/mol), cleanly pruning ad-hoc alloy operators from Paper II.
"""

from __future__ import annotations

import json
import math
from datetime import datetime, timezone
from pathlib import Path

from pade_relativistic_chem.constants import ALPHA_INV

WORKSPACE_ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = WORKSPACE_ROOT / "results"

Z0_M1 = math.sqrt(2.0) * ALPHA_INV  # 193.798 (m=1, r^-1 -> chemical hardness 2*eta = I1 - EA)
Z0_M2 = ALPHA_INV                    # 137.036 (m=2, r^-2 -> ionization potential I1)


def solve_linear(a: list[list[float]], b: list[float]) -> list[float]:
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


def ols(X: list[list[float]], y: list[float]) -> list[float]:
    p = len(X[0])
    xtx = [[0.0] * p for _ in range(p)]
    xty = [0.0] * p
    for row, yi in zip(X, y):
        for i in range(p):
            xty[i] += row[i] * yi
            for j in range(p):
                xtx[i][j] += row[i] * row[j]
    return solve_linear(xtx, xty)


def predict(X: list[list[float]], beta: list[float]) -> list[float]:
    return [sum(b * x for b, x in zip(beta, row)) for row in X]


def rms_bic(y: list[float], yhat: list[float], k: int) -> tuple[float, float]:
    n = len(y)
    mse = max(sum((a - b) ** 2 for a, b in zip(y, yhat)) / n, 1e-18)
    return math.sqrt(mse), n * math.log(mse) + k * math.log(n)


def fit_power(ns: list[float], ys: list[float]) -> tuple[float, float]:
    xs = [math.log(n) for n in ns]
    lys = [math.log(y) for y in ys]
    mx, my = sum(xs) / len(xs), sum(lys) / len(lys)
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, lys))
    slope = sxy / sxx
    return math.exp(my - slope * mx), -slope


def predict_pade_series(
    train: list[tuple[str, int, int, float]],
    target: tuple[str, int, int, float],
    z0: float | None,
    sg: int = +1,
) -> float:
    ns = [float(t[2]) for t in train]
    zs = [float(t[1]) for t in train]
    ys = [float(t[3]) for t in train]
    if z0 is None:
        e0, beta = fit_power(ns, ys)
        return e0 * (target[2] ** (-beta))
    y_de = [y / ((1.0 + (z / z0) ** 2) ** sg) for y, z in zip(ys, zs)]
    e0, beta = fit_power(ns, y_de)
    return e0 * (target[2] ** (-beta)) * ((1.0 + (target[1] / z0) ** 2) ** sg)


def audit_parr_pearson_hardness() -> dict:
    groups = [
        {
            "id": "Au_from_CuAg",
            "group": "G11",
            "s_g": +1,
            "train": [("Cu", 29, 4, 7.72638, 1.23578), ("Ag", 47, 5, 7.57623, 1.30447)],
            "blind": ("Au", 79, 6, 9.22555, 2.30863),
        },
        {
            "id": "E119_from_K_Fr",
            "group": "G1",
            "s_g": +1,
            "train": [
                ("K", 19, 4, 4.34066, 0.50147),
                ("Rb", 37, 5, 4.17713, 0.48592),
                ("Cs", 55, 6, 3.89390, 0.47163),
                ("Fr", 87, 7, 4.07274, 0.49100),
            ],
            "blind": ("E119", 119, 8, 4.783, 0.6750),
        },
        {
            "id": "Ts_from_Cl_At",
            "group": "G17",
            "s_g": -1,
            "train": [
                ("Cl", 17, 3, 12.96764, 3.61272),
                ("Br", 35, 4, 11.81381, 3.36359),
                ("I", 53, 5, 10.45126, 3.05904),
                ("At", 85, 6, 9.31751, 2.41578),
            ],
            "blind": ("Ts", 117, 7, 7.634, 1.719),
        },
        {
            "id": "Rg_from_Cu_Au",
            "group": "G11",
            "s_g": +1,
            "train": [
                ("Cu", 29, 4, 7.72638, 1.23578),
                ("Ag", 47, 5, 7.57623, 1.30447),
                ("Au", 79, 6, 9.22555, 2.30863),
            ],
            "blind": ("Rg", 111, 7, 10.600, 1.910),
        },
    ]

    results = []
    for g in groups:
        tr, bl, sg = g["train"], g["blind"], g["s_g"]
        tr_i1 = [(s, z, n, i1) for s, z, n, i1, ea in tr]
        tr_ea = [(s, z, n, ea) for s, z, n, i1, ea in tr]
        tr_eta = [(s, z, n, i1 - ea) for s, z, n, i1, ea in tr]
        bl_i1 = (bl[0], bl[1], bl[2], bl[3])
        bl_ea = (bl[0], bl[1], bl[2], bl[4])
        eta_obs = bl[3] - bl[4]
        bl_eta = (bl[0], bl[1], bl[2], eta_obs)

        eta_cl = predict_pade_series(tr_eta, bl_eta, None)
        eta_m1 = predict_pade_series(tr_eta, bl_eta, Z0_M1, sg=sg)
        ea_cl = predict_pade_series(tr_ea, bl_ea, None)
        ea_1p = predict_pade_series(tr_ea, bl_ea, Z0_M2, sg=sg)
        i1_m2 = predict_pade_series(tr_i1, bl_i1, Z0_M2, sg=sg)
        ea_2p = i1_m2 - eta_m1

        results.append({
            "id": g["id"],
            "target": bl[0],
            "Z": bl[1],
            "s_g": sg,
            "obs_2eta_ev": round(eta_obs, 4),
            "obs_ea_ev": round(bl[4], 4),
            "eta_cl_err_pct": round(100.0 * (eta_cl - eta_obs) / eta_obs, 2),
            "eta_m1_ev": round(eta_m1, 4),
            "eta_m1_err_pct": round(100.0 * (eta_m1 - eta_obs) / eta_obs, 2),
            "ea_cl_err_pct": round(100.0 * (ea_cl - bl[4]) / bl[4], 2),
            "ea_1pole_m2_err_pct": round(100.0 * (ea_1p - bl[4]) / bl[4], 2),
            "ea_2pole_ev": round(ea_2p, 4),
            "ea_2pole_err_pct": round(100.0 * (ea_2p - bl[4]) / bl[4], 2),
        })

    non_inverted = [r for r in results if r["target"] != "Rg"]
    cl_rms = math.sqrt(sum(r["eta_cl_err_pct"] ** 2 for r in non_inverted) / len(non_inverted))
    m1_rms = math.sqrt(sum(r["eta_m1_err_pct"] ** 2 for r in non_inverted) / len(non_inverted))
    return {
        "Z0_m1_dirac": round(Z0_M1, 3),
        "Z0_m2_dirac": round(Z0_M2, 3),
        "hardness_3target_rms_pct": {"classical": round(cl_rms, 2), "pade_m1_zero_param": round(m1_rms, 2)},
        "targets": results,
    }


def audit_miedema_conjugate_alloys() -> dict:
    # Miedema solid-state work function phi* (V) and Wigner-Seitz boundary density n_ws^(1/3) (d.u.^(1/3))
    # from de Boer, Boom, Mattens, Miedema & Niessen (1988), Cohesion in Metals.
    EL = {
        "Cu": {"Z": 29, "chi": 1.90, "phi": 4.45, "r": 1.278, "hd": 0.0, "nws13": 1.47},
        "Ag": {"Z": 47, "chi": 1.93, "phi": 4.35, "r": 1.445, "hd": 0.0, "nws13": 1.36},
        "Au": {"Z": 79, "chi": 2.54, "phi": 5.15, "r": 1.442, "hd": 0.0, "nws13": 1.57},
        "Ni": {"Z": 28, "chi": 1.91, "phi": 5.20, "r": 1.246, "hd": 0.1, "nws13": 1.75},
        "Pd": {"Z": 46, "chi": 2.20, "phi": 5.45, "r": 1.375, "hd": 0.1, "nws13": 1.67},
        "Pt": {"Z": 78, "chi": 2.28, "phi": 5.65, "r": 1.387, "hd": 0.1, "nws13": 1.78},
    }
    ALLOYS = [
        ("Cu-Au", "Cu", "Au", -5.4),
        ("Ag-Au", "Ag", "Au", -4.6),
        ("Cu-Ag", "Cu", "Ag", +5.2),
        ("Pd-Au", "Pd", "Au", -8.0),
        ("Ag-Pd", "Ag", "Pd", -5.0),
        ("Cu-Pd", "Cu", "Pd", -11.5),
        ("Pt-Au", "Pt", "Au", +5.5),
        ("Pd-Pt", "Pd", "Pt", -2.5),
        ("Cu-Pt", "Cu", "Pt", -10.8),
        ("Ni-Au", "Ni", "Au", +7.5),
    ]
    y = [r[3] for r in ALLOYS]
    F = []
    for _, a, b, _ in ALLOYS:
        ea, eb = EL[a], EL[b]
        wa = ea["hd"] * (1.0 + (ea["Z"] / Z0_M2) ** 2)
        wb = eb["hd"] * (1.0 + (eb["Z"] / Z0_M2) ** 2)
        F.append({
            "dchi2": (ea["chi"] - eb["chi"]) ** 2,
            "dphi2": (ea["phi"] - eb["phi"]) ** 2,
            "dnws2": (ea["nws13"] - eb["nws13"]) ** 2,
            "strain2": ((ea["r"] - eb["r"]) / (0.5 * (ea["r"] + eb["r"]))) ** 2,
            "dwd2": (wa - wb) ** 2,
        })

    models = {
        "A1_pauling_chi_only": ([[-f["dchi2"]] for f in F], 1),
        "A3_pauling_chi_hdRel_strain": ([[-f["dchi2"], f["dwd2"], f["strain2"]] for f in F], 3),
        "B1_metallic_phi_only": ([[-f["dphi2"]] for f in F], 1),
        "B5_metallic_phi_hdRel_strain": ([[-f["dphi2"], f["dwd2"], f["strain2"]] for f in F], 3),
        "B3_miedema_phi_nws_conjugate": ([[-f["dphi2"], f["dnws2"]] for f in F], 2),
    }

    rms0, bic0 = rms_bic(y, [0.0] * len(y), k=0)
    out = {"A0_ideal_zero": {"k": 0, "rms_kJmol": round(rms0, 2), "bic": round(bic0, 2), "dBIC_vs_0": 0.0}}
    for name, (X, k) in models.items():
        beta = ols(X, y)
        yhat = predict(X, beta)
        rms, bic = rms_bic(y, yhat, k)
        sq = []
        for i in range(len(y)):
            bi = ols([X[j] for j in range(len(y)) if j != i], [y[j] for j in range(len(y)) if j != i])
            sq.append((sum(a * b for a, b in zip(bi, X[i])) - y[i]) ** 2)
        loso = math.sqrt(sum(sq) / len(sq))
        out[name] = {
            "k": k,
            "rms_kJmol": round(rms, 2),
            "loso_kJmol": round(loso, 2),
            "bic": round(bic, 2),
            "dBIC_vs_0": round(bic0 - bic, 2),
            "coeffs": [round(c, 2) for c in beta],
        }
    return {"N_alloys": len(ALLOYS), "models": out}


def main() -> None:
    hard = audit_parr_pearson_hardness()
    alloys = audit_miedema_conjugate_alloys()
    payload = {
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "part1_parr_pearson_hardness_m1": hard,
        "part2_miedema_conjugate_alloys": alloys,
    }
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    out_file = RESULTS_DIR / "25_hardness_and_miedema_alloy_audit.json"
    out_file.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")

    print("=== EXPERIMENT 25: PARR-PEARSON HARDNESS (m=1) & MIEDEMA CONJUGATE ALLOY AUDIT ===")
    print(f"Saved: {out_file}\n")
    print("--- PART 1: PARR-PEARSON CHEMICAL HARDNESS 2*eta = I1 - EA (Zero-Param m=1, Z0=193.80) ---")
    print(f"{'Target':8s} {'s_g':>3s} | {'2*eta Cl%':>9s} | {'2*eta m1%':>9s} | {'EA Cl%':>8s} | {'EA 1P%':>8s} | {'EA 2P%':>8s}")
    for r in hard["targets"]:
        print(
            f"{r['target']:8s} {r['s_g']:+3d} | {r['eta_cl_err_pct']:+8.2f}% | {r['eta_m1_err_pct']:+8.2f}% | "
            f"{r['ea_cl_err_pct']:+7.2f}% | {r['ea_1pole_m2_err_pct']:+7.2f}% | {r['ea_2pole_err_pct']:+7.2f}%"
        )
    print(f"3-Target Hardness RMS (Au, E119, Ts): Classical={hard['hardness_3target_rms_pct']['classical']}% -> Pade m=1={hard['hardness_3target_rms_pct']['pade_m1_zero_param']}%\n")

    print("--- PART 2: BINARY FCC ALLOY MIXING ENTHALPY (N=10 Hultgren) ---")
    for name, st in alloys["models"].items():
        print(f"  {name:30s} | k={st['k']} | RMS={st['rms_kJmol']:5.2f} | LOSO={str(st.get('loso_kJmol', '---')):>5s} | dBIC={st['dBIC_vs_0']:+6.2f}")


if __name__ == "__main__":
    main()
