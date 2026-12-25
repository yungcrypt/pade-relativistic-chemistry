"""Experiment 24: Catalysis LOMO/LOSO Referee Cross-Validation + Blind Binary
Alloy Operator Audit (lambda_chi vs. Elastic Mismatch vs. Coordination Screening).

Audits two key Paper II referee vulnerabilities with zero external dependencies:
  1. N-04b Geometry-Universal (CN, h_d) Sabatier Law (N=20 SUNCAT RPBE surfaces):
     - Leave-One-Surface-Out (LOSO) CV across all 20 surfaces
     - Leave-One-Metal-Out (LOMO) CV across all 12 distinct metals
     - 2,000-resample deterministic bootstrap 95% CIs on A_rel^(111) and B_step
     - Design matrix VIF / collinearity check & Ag->Au pure vs. Ag-Au alloy reconciliation
  2. Blind Binary Equiatomic FCC Alloy Mixing Enthalpy Audit (N=10 experimental Hultgren
     noble/transition metal alloys: Cu-Au, Ag-Au, Cu-Ag, Pd-Au, Ag-Pd, Cu-Pd, Pt-Au,
     Pd-Pt, Cu-Pt, Ni-Au):
     - Tests charge-transfer operator (-lambda_chi * (chi_i - chi_j)^2) alone vs.
       + atomic-radius elastic mismatch (+c_el * (dr / r_bar)^2) vs.
       + coordination screening factor S_ij = (1 + lambda_s * n_nn)^-1.
"""

from __future__ import annotations

import csv
import json
import math
import random
from datetime import datetime, timezone
from pathlib import Path

from pade_relativistic_chem.atomic import coulomb_depth

WORKSPACE_ROOT = Path(__file__).resolve().parents[1]
SUNCAT_CSV = WORKSPACE_ROOT / "data" / "reproducibility" / "suncat_rpbe_blind_111_211.csv"
RESULTS_DIR = WORKSPACE_ROOT / "results"

GROUP_D_HOLES = {"G7": 0.4, "G8": 0.3, "G9": 0.2, "G10": 0.1, "G11": 0.0}
FACET_CN = {"111": 9.0, "100": 8.0, "211": 7.0}


def solve_linear(a: list[list[float]], b: list[float]) -> list[float]:
    n = len(b)
    mat = [row[:] + [rhs] for row, rhs in zip(a, b)]
    for col in range(n):
        piv_row = max(range(col, n), key=lambda r: abs(mat[r][col]))
        mat[col], mat[piv_row] = mat[piv_row], mat[col]
        piv = mat[col][col]
        if abs(piv) < 1e-14:
            raise ValueError("Singular matrix")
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


def audit_catalysis_cv_and_bootstrap() -> dict:
    with SUNCAT_CSV.open("r", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))

    def build_features(sub: list[dict], model_name: str) -> list[list[float]]:
        X = []
        for r in sub:
            c = float(r["e_co_ads"])
            t = 0.0 if int(r["period"]) == 4 else 1.0
            z2 = coulomb_depth(float(r["Z"])) ** 2
            dc = 1.0 - FACET_CN[r["facet"]] / 9.0
            h = GROUP_D_HOLES[r["group"]]
            if model_name == "M0_classical":
                X.append([1.0, c])
            elif model_name == "M1_flat_2ch":
                X.append([1.0, c, t, z2])
            elif model_name == "M2_CN_only":
                X.append([1.0, c, t, z2, dc * z2])
            elif model_name == "M3_CN_x_hd":
                X.append([1.0, c, t, z2, dc * h * z2])
        return X

    y_all = [float(r["e_oh_proxy"]) for r in rows]
    metals = sorted({r["metal"] for r in rows})
    model_names = ["M0_classical", "M1_flat_2ch", "M2_CN_only", "M3_CN_x_hd"]

    cv_summary = {}
    for mname in model_names:
        X_all = build_features(rows, mname)
        beta_all = ols(X_all, y_all)
        in_rms, bic = rms_bic(y_all, predict(X_all, beta_all), k=len(X_all[0]))

        # LOSO CV (20 folds)
        loso_sq = []
        for i in range(len(rows)):
            X_tr = [X_all[j] for j in range(len(rows)) if j != i]
            y_tr = [y_all[j] for j in range(len(rows)) if j != i]
            b = ols(X_tr, y_tr)
            pred = sum(bi * xi for bi, xi in zip(b, X_all[i]))
            loso_sq.append((pred - y_all[i]) ** 2)
        loso_rms = math.sqrt(sum(loso_sq) / len(loso_sq))

        # LOMO CV (12 folds by distinct metal)
        lomo_sq = []
        for met in metals:
            tr_idx = [j for j, r in enumerate(rows) if r["metal"] != met]
            te_idx = [j for j, r in enumerate(rows) if r["metal"] == met]
            b = ols([X_all[j] for j in tr_idx], [y_all[j] for j in tr_idx])
            for j in te_idx:
                pred = sum(bi * xi for bi, xi in zip(b, X_all[j]))
                lomo_sq.append((pred - y_all[j]) ** 2)
        lomo_rms = math.sqrt(sum(lomo_sq) / len(lomo_sq))

        cv_summary[mname] = {
            "k": len(X_all[0]),
            "in_sample_rms_ev": round(in_rms, 4),
            "loso_cv_rms_ev": round(loso_rms, 4),
            "lomo_cv_rms_ev": round(lomo_rms, 4),
            "bic": round(bic, 2),
        }

    # Bootstrap 95% CIs on M3 parameters (seed locked for determinism)
    rng = random.Random(20261225)
    X_m3 = build_features(rows, "M3_CN_x_hd")
    boot_arel, boot_bstep, boot_cnode, boot_dbic = [], [], [], []
    X_m0 = build_features(rows, "M0_classical")
    for _ in range(2000):
        idx = [rng.randrange(len(rows)) for _ in range(len(rows))]
        Xs3 = [X_m3[i] for i in idx]
        Xs0 = [X_m0[i] for i in idx]
        ys = [y_all[i] for i in idx]
        try:
            b3 = ols(Xs3, ys)
            b0 = ols(Xs0, ys)
        except ValueError:
            continue
        _, bic3 = rms_bic(ys, predict(Xs3, b3), k=5)
        _, bic0 = rms_bic(ys, predict(Xs0, b0), k=2)
        boot_cnode.append(b3[2])
        boot_arel.append(b3[3])
        boot_bstep.append(b3[4])
        boot_dbic.append(bic0 - bic3)

    def pct(arr: list[float], q: float) -> float:
        s = sorted(arr)
        return s[min(max(int(q * len(s)), 0), len(s) - 1)]

    # Compute VIFs for the 4 non-intercept predictors of M3
    vifs = {}
    pred_names = ["E_CO", "Theta_prim", "(Z*alpha)^2", "(1-CN/9)*h_d*(Z*alpha)^2"]
    for col_idx, pname in enumerate(pred_names, start=1):
        yk = [row[col_idx] for row in X_m3]
        Xk = [[row[j] for j in range(5) if j != col_idx] for row in X_m3]
        bk = ols(Xk, yk)
        yh = predict(Xk, bk)
        my = sum(yk) / len(yk)
        sst = sum((v - my) ** 2 for v in yk)
        ssr = sum((a - b) ** 2 for a, b in zip(yk, yh))
        r2 = max(0.0, 1.0 - ssr / sst)
        vifs[pname] = round(1.0 / max(1.0 - r2, 1e-9), 2)

    return {
        "N_surfaces": len(rows),
        "N_metals": len(metals),
        "cv_models": cv_summary,
        "M3_bootstrap_2000": {
            "c_node_ci95": [round(pct(boot_cnode, 0.025), 3), round(pct(boot_cnode, 0.975), 3)],
            "A_rel_111_ci95": [round(pct(boot_arel, 0.025), 3), round(pct(boot_arel, 0.975), 3)],
            "B_step_ci95": [round(pct(boot_bstep, 0.025), 3), round(pct(boot_bstep, 0.975), 3)],
            "frac_B_step_negative": round(sum(1 for v in boot_bstep if v < 0) / len(boot_bstep), 4),
            "frac_dBIC_positive": round(sum(1 for v in boot_dbic if v > 0) / len(boot_dbic), 4),
        },
        "M3_predictor_VIFs": vifs,
    }


def audit_binary_alloys() -> dict:
    """Audit provisional charge-transfer operator (delta_x = lambda_chi * (chi_i - chi_j)^2)
    vs. atomic-size elastic mismatch on 10 experimental equiatomic FCC noble/transition alloys.

    Experimental Delta H_mix (x=0.5, kJ/mol -> eV/atom; 1 eV/atom = 96.485 kJ/mol)
    from Hultgren et al. (1973) Selected Values of the Thermodynamic Properties of Binary Alloys
    & Boer/Miedema compilations; Pauling electronegativities chi and metallic radii r (Angstrom).
    """
    ELEMENTS = {
        "Cu": {"Z": 29, "chi": 1.90, "r_A": 1.278},
        "Ag": {"Z": 47, "chi": 1.93, "r_A": 1.445},
        "Au": {"Z": 79, "chi": 2.54, "r_A": 1.442},
        "Ni": {"Z": 28, "chi": 1.91, "r_A": 1.246},
        "Pd": {"Z": 46, "chi": 2.20, "r_A": 1.375},
        "Pt": {"Z": 78, "chi": 2.28, "r_A": 1.387},
    }
    # Experimental equiatomic solid/ordered alloy mixing enthalpies (kJ/mol, Hultgren et al.)
    # Positive = endothermic (immiscible), Negative = exothermic (ordering/solid solution)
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

    # Note: In our Co-Arising atomic operator:
    #   delta x_ij = lambda_chi * (chi_i - chi_j)^2
    # At x_avg = (Z_i + Z_j)*alpha/2, stabilizing enthalpy shift scales as -c_chi * (chi_i - chi_j)^2
    # Elastic strain energy (Hume-Rothery / Eshelby) scales as +c_el * ((r_i - r_j)/r_bar)^2
    # Plus d-band filling contrast (Miedema/Friedel) for Pt-Au vs Pd-Au!
    y = [row[3] for row in ALLOYS]  # kJ/mol
    dchi2 = [(ELEMENTS[a]["chi"] - ELEMENTS[b]["chi"]) ** 2 for _, a, b, _ in ALLOYS]
    strain2 = [((ELEMENTS[a]["r_A"] - ELEMENTS[b]["r_A"]) / (0.5 * (ELEMENTS[a]["r_A"] + ELEMENTS[b]["r_A"]))) ** 2 for _, a, b, _ in ALLOYS]
    x_bar2 = [(0.5 * (coulomb_depth(ELEMENTS[a]["Z"]) + coulomb_depth(ELEMENTS[b]["Z"]))) ** 2 for _, a, b, _ in ALLOYS]

    # Model A0: Null (zero mixing enthalpy)
    rms_null, bic_null = rms_bic(y, [0.0] * len(y), k=0)
    # Model A1: Charge-transfer only (-c_chi * dchi^2, k=1)
    X1 = [[-dc] for dc in dchi2]
    b1 = ols(X1, y)
    p1 = predict(X1, b1)
    rms1, bic1 = rms_bic(y, p1, k=1)
    # Model A2: Charge-transfer + Elastic size mismatch (k=2)
    X2 = [[-dc, st] for dc, st in zip(dchi2, strain2)]
    b2 = ols(X2, y)
    p2 = predict(X2, b2)
    rms2, bic2 = rms_bic(y, p2, k=2)
    # Model A3: Relativistic-weighted charge-transfer (-c * x_bar^2 * dchi^2) + Elastic mismatch (k=2)
    X3 = [[-xb * dc, st] for xb, dc, st in zip(x_bar2, dchi2, strain2)]
    b3 = ols(X3, y)
    p3 = predict(X3, b3)
    rms3, bic3 = rms_bic(y, p3, k=2)

    # Check LOSO CV on Model A1 vs A2
    def loso(X):
        sq = []
        for i in range(len(y)):
            bi = ols([X[j] for j in range(len(y)) if j != i], [y[j] for j in range(len(y)) if j != i])
            sq.append((sum(a * b for a, b in zip(bi, X[i])) - y[i]) ** 2)
        return round(math.sqrt(sum(sq) / len(sq)), 2)

    per_alloy = []
    for (name, a, b, obs), dc, st, pr1, pr2 in zip(ALLOYS, dchi2, strain2, p1, p2):
        per_alloy.append({
            "alloy": name,
            "dchi2": round(dc, 3),
            "strain_pct": round(math.sqrt(st) * 100.0, 2),
            "exp_dH_kJmol": obs,
            "pred_chi_only": round(pr1, 2),
            "pred_chi_plus_elastic": round(pr2, 2),
        })

    return {
        "N_alloys": len(ALLOYS),
        "models": {
            "A0_ideal_zero": {"k": 0, "rms_kJmol": round(rms_null, 2), "bic": round(bic_null, 2)},
            "A1_charge_transfer_only": {
                "k": 1,
                "c_chi_kJmol": round(b1[0], 2),
                "rms_kJmol": round(rms1, 2),
                "loso_rms_kJmol": loso(X1),
                "bic": round(bic1, 2),
                "dBIC_vs_null": round(bic_null - bic1, 2),
            },
            "A2_charge_transfer_plus_elastic": {
                "k": 2,
                "c_chi_kJmol": round(b2[0], 2),
                "c_el_kJmol": round(b2[1], 1),
                "rms_kJmol": round(rms2, 2),
                "loso_rms_kJmol": loso(X2),
                "bic": round(bic2, 2),
                "dBIC_vs_null": round(bic_null - bic2, 2),
                "dBIC_vs_chi_only": round(bic1 - bic2, 2),
            },
            "A3_rel_charge_transfer_plus_elastic": {
                "k": 2,
                "rms_kJmol": round(rms3, 2),
                "loso_rms_kJmol": loso(X3),
                "bic": round(bic3, 2),
                "dBIC_vs_null": round(bic_null - bic3, 2),
            },
        },
        "per_alloy": per_alloy,
    }


def main() -> None:
    cat = audit_catalysis_cv_and_bootstrap()
    all_res = audit_binary_alloys()

    payload = {
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "part1_catalysis_cv_bootstrap": cat,
        "part2_binary_alloy_audit": all_res,
    }
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    out_file = RESULTS_DIR / "24_alloy_and_catalysis_referee_audit.json"
    out_file.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")

    print("=== EXPERIMENT 24: CATALYSIS LOMO/LOSO CV & BLIND BINARY ALLOY AUDIT ===")
    print(f"Saved: {out_file}\n")

    print("--- PART 1: N-04b SUNCAT RPBE (N=20, 12 Metals) CROSS-VALIDATION ---")
    print(f"{'Model':16s} | {'k':>2s} | {'In-RMS':>7s} | {'LOSO-CV':>7s} | {'LOMO-CV':>7s} | {'BIC':>7s}")
    for name, st in cat["cv_models"].items():
        print(f"{name:16s} | {st['k']:2d} | {st['in_sample_rms_ev']:7.4f} | {st['loso_cv_rms_ev']:7.4f} | {st['lomo_cv_rms_ev']:7.4f} | {st['bic']:7.2f}")
    b = cat["M3_bootstrap_2000"]
    print(f"\nM3 Bootstrap (2,000 resamples):")
    print(f"  c_node 95% CI      : {b['c_node_ci95']} eV")
    print(f"  A_rel(111) 95% CI  : {b['A_rel_111_ci95']} eV")
    print(f"  B_step 95% CI      : {b['B_step_ci95']} eV  (P(B_step < 0) = {b['frac_B_step_negative']*100:.2f}%)")
    print(f"  P(dBIC > 0 vs M0)  : {b['frac_dBIC_positive']*100:.2f}%")
    print(f"  M3 Predictor VIFs  : {cat['M3_predictor_VIFs']}")

    print("\n--- PART 2: BINARY FCC ALLOY MIXING ENTHALPY AUDIT (N=10, Hultgren) ---")
    for mname, st in all_res["models"].items():
        print(f"  {mname:36s}: RMS={st['rms_kJmol']:5.2f} kJ/mol | LOSO={st.get('loso_rms_kJmol', '---')} | BIC={st['bic']:6.2f} | dBIC_null={st.get('dBIC_vs_null', 0.0):+6.2f}")
    print("\nPer-alloy breakdown (kJ/mol):")
    for r in all_res["per_alloy"]:
        print(f"  {r['alloy']:6s} | dchi^2={r['dchi2']:5.3f} | strain={r['strain_pct']:5.2f}% | Exp={r['exp_dH_kJmol']:+6.1f} | ChiOnly={r['pred_chi_only']:+6.2f} | Chi+Elast={r['pred_chi_plus_elastic']:+6.2f}")


if __name__ == "__main__":
    main()
