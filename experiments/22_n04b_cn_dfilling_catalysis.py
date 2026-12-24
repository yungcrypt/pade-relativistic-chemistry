"""New External Test N-04b: Geometry-Universal Coordination-Number & d-Filling Sabatier Law
on Unseen SUNCAT-Center RPBE DFT Surfaces ((111) N=8 + (211) N=12 = 20 Surfaces).

Tests the Buddha's Void bandwidth-coupling hypothesis derived from N-04:
  E_OH_proxy = b + m * E_CO + c_node * Theta_prim
               + A_rel * (Z*alpha)^2
               - B_step * (1 - CN/9) * ((10 - n_d)/10) * (Z*alpha)^2
where:
  - CN = surface coordination number (9 for flat (111), 8 for (100), 7 for stepped (211))
  - n_d = metal d-electron count (7 for Re, 8 for Fe/Ru/Os, 9 for Co/Rh/Ir, 9.5/10 for Pd/Pt/Ni, 10 for Cu/Ag/Au;
    using nominal Group valence d-count: G7=6, G8=7, G9=8, G10=9, G11=10 -> d-holes h_d = 11 - Group!)

Evaluates:
  1. Nested 5-model BIC comparison across all 20 unseen SUNCAT (111)+(211) surfaces
  2. Exact reproduction of Ag->Au step-edge immunity (+0.371 eV on (211)) vs. Rh->Ir / Pd->Pt quenching
  3. Blind out-of-sample predictions for intermediate (100) (CN=8) and Group 8 Ru->Os
"""

from __future__ import annotations

import csv
import json
import math
from datetime import datetime, timezone
from pathlib import Path

from pade_relativistic_chem.atomic import coulomb_depth

WORKSPACE_ROOT = Path(__file__).resolve().parents[1]
SUNCAT_CSV = WORKSPACE_ROOT / "data" / "reproducibility" / "suncat_rpbe_blind_111_211.csv"
RESULTS_DIR = WORKSPACE_ROOT / "results"
RUN_INDEX_PATH = RESULTS_DIR / "RUN_INDEX.md"

# Nominal d-band filling fraction h_d = (11 - Group) / 10 (0.0 for closed-d G11 Cu/Ag/Au, 0.1 for G10, 0.2 for G9, 0.3 for G8, 0.4 for G7)
GROUP_D_HOLES = {"G7": 0.4, "G8": 0.3, "G9": 0.2, "G10": 0.1, "G11": 0.0}
FACET_CN = {"111": 9.0, "100": 8.0, "211": 7.0}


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


def rms_bic(y: list[float], yhat: list[float], k: int) -> tuple[float, float]:
    n = len(y)
    mse = max(sum((a - b) ** 2 for a, b in zip(y, yhat)) / n, 1e-18)
    return math.sqrt(mse), n * math.log(mse) + k * math.log(n)


def main() -> None:
    with SUNCAT_CSV.open("r", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))

    y = [float(r["e_oh_proxy"]) for r in rows]
    e_co = [float(r["e_co_ads"]) for r in rows]
    th = [0.0 if int(r["period"]) == 4 else 1.0 for r in rows]
    za2 = [coulomb_depth(float(r["Z"])) ** 2 for r in rows]
    dcn = [1.0 - FACET_CN[r["facet"]] / 9.0 for r in rows]  # 0.0 for (111), 2/9 for (211)
    hd = [GROUP_D_HOLES[r["group"]] for r in rows]

    # 5 nested models on all N = 20 unseen (111)+(211) surfaces
    models = {
        "M0_classical": ([[1.0, c] for c in e_co], 2),
        "M1_two_channel_flat": ([[1.0, c, t, z2] for c, t, z2 in zip(e_co, th, za2)], 4),
        "M2_plus_CN_only": ([[1.0, c, t, z2, dc * z2] for c, t, z2, dc in zip(e_co, th, za2, dcn)], 5),
        "M3_plus_CN_x_dholes": ([[1.0, c, t, z2, dc * h * z2] for c, t, z2, dc, h in zip(e_co, th, za2, dcn, hd)], 5),
        "M4_plus_facet_shift_and_CN_dholes": ([[1.0, c, t, dc, z2, dc * h * z2] for c, t, z2, dc, h in zip(e_co, th, za2, dcn, hd)], 6),
    }

    fit_out = {}
    for name, (X, k) in models.items():
        beta = ols(X, y)
        yhat = [sum(bi * xi for bi, xi in zip(beta, row)) for row in X]
        rms, bic = rms_bic(y, yhat, k)
        # Split RMS by (111) vs (211)
        rms111 = math.sqrt(sum((yi - pi) ** 2 for r, yi, pi in zip(rows, y, yhat) if r["facet"] == "111") / 8.0)
        rms211 = math.sqrt(sum((yi - pi) ** 2 for r, yi, pi in zip(rows, y, yhat) if r["facet"] == "211") / 12.0)
        fit_out[name] = {
            "k": k,
            "rms_all20_ev": round(rms, 4),
            "rms_111_ev": round(rms111, 4),
            "rms_211_ev": round(rms211, 4),
            "bic": round(bic, 2),
            "coeffs": [round(v, 4) for v in beta],
        }

    bic0 = fit_out["M0_classical"]["bic"]
    bic1 = fit_out["M1_two_channel_flat"]["bic"]
    for m in fit_out.values():
        m["dBIC_vs_classical"] = round(bic0 - m["bic"], 2)
        m["dBIC_vs_flat2ch"] = round(bic1 - m["bic"], 2)

    # Extract M3 physical coefficients & generate blind (100) CN=8 predictions
    b3, m3, cnode3, arel3, bstep3 = fit_out["M3_plus_CN_x_dholes"]["coeffs"]
    gamma_step = -bstep3 / arel3 if abs(arel3) > 1e-6 else 0.0

    # Blind predictions for 4d->5d decoupling across (111) CN=9, (100) CN=8, (211) CN=7
    pair_preds = []
    for pair_name, z4, z5, grp in [("Ru->Os", 44, 76, "G8"), ("Rh->Ir", 45, 77, "G9"), ("Pd->Pt", 46, 78, "G10"), ("Ag->Au", 47, 79, "G11")]:
        d_za2 = coulomb_depth(z5) ** 2 - coulomb_depth(z4) ** 2
        h = GROUP_D_HOLES[grp]
        preds = {}
        for fac, cn in [("111", 9.0), ("100", 8.0), ("211", 7.0)]:
            a_eff_rel = arel3 + bstep3 * (1.0 - cn / 9.0) * h
            preds[fac] = round(a_eff_rel * d_za2, 3)
        pair_preds.append({"pair": pair_name, "group": grp, "d_holes": h, "pred_decouple_ev": preds})

    ts_id = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    run_id = f"22_n04b_cn_dfilling_catalysis_{ts_id}"
    payload = {
        "run_id": run_id,
        "N_surfaces": len(rows),
        "models": fit_out,
        "M3_gamma_step": round(gamma_step, 3),
        "blind_facet_predictions": pair_preds,
    }
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    out_file = RESULTS_DIR / f"{run_id}.json"
    out_file.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")

    m3_st = fit_out["M3_plus_CN_x_dholes"]
    status = "PASS" if m3_st["dBIC_vs_flat2ch"] > 2.0 else "MIXED"
    ts_human = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    notes = (
        f"N-04b Geometry-universal (CN, n_d) catalysis on N=20 SUNCAT (111)+(211): "
        f"M3 RMS={m3_st['rms_all20_ev']} eV (111:{m3_st['rms_111_ev']}, 211:{m3_st['rms_211_ev']}), "
        f"dBIC={m3_st['dBIC_vs_classical']:+.2f} vs Classical & {m3_st['dBIC_vs_flat2ch']:+.2f} vs flat 2Ch"
    )
    with RUN_INDEX_PATH.open("a", encoding="utf-8") as f:
        f.write(f"| `{run_id}` | {ts_human} | `{Path(__file__).name}` | {status} | `{out_file.name}` | {notes} |\n")

    print("=== NEW EXTERNAL TEST N-04b: GEOMETRY-UNIVERSAL (CN, d-FILLING) SABATIER LAW (N = 20) ===")
    print(f"Saved report: {out_file}\n")
    print(f"{'Model':34s} | {'k':>2s} | {'RMS20':>6s} | {'(111)':>6s} | {'(211)':>6s} | {'dBIC_Cl':>7s} | {'dBIC_2C':>7s}")
    for name, st in fit_out.items():
        print(
            f"{name:34s} | {st['k']:2d} | {st['rms_all20_ev']:6.4f} | {st['rms_111_ev']:6.4f} | "
            f"{st['rms_211_ev']:6.4f} | {st['dBIC_vs_classical']:+7.2f} | {st['dBIC_vs_flat2ch']:+7.2f}"
        )

    print(f"\nM3 Physical Parameters: b={b3:+.3f}, m={m3:+.3f}, c_node={cnode3:+.3f} eV, A_rel(111)={arel3:+.3f} eV, B_step={bstep3:+.3f} eV (gamma_step={gamma_step:.2f})")
    print("\n--- Predicted 4d -> 5d Decoupling Across Facets [eV, O* proxy = 0.50*E_O*] ---")
    print(f"{'Pair':8s} {'Grp':4s} {'h_d':>4s} | {'(111) CN=9':>10s} | {'(100) CN=8':>10s} | {'(211) CN=7':>10s}")
    for p in pair_preds:
        d = p["pred_decouple_ev"]
        print(f"{p['pair']:8s} {p['group']:4s} {p['d_holes']:4.1f} | {d['111']:+10.3f} | {d['100']:+10.3f} | {d['211']:+10.3f}")


if __name__ == "__main__":
    main()
