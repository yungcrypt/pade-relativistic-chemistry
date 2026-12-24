"""New External Test N-04: Blind Out-of-Sample Catalysis Test on Unseen SUNCAT-Center RPBE DFT Data.

Confronts the frozen Two-Channel Sabatier Law from Exp 12 (fit on N = 9 FCC(111) metals:
m = +0.4020, c_node = +0.3541 eV, A_rel = +1.9979 eV) against the completely unseen external
SUNCAT-Center / CatMAP RPBE DFT database (data/reproducibility/raw/catalysis/suncat_catmap_energies.txt):
  1. SUNCAT Terrace (111): N = 8 metals (Ru, Ni, Rh, Pd, Pt, Cu, Ag, Au — includes unseen Group 8 Ru)
  2. SUNCAT Stepped (211): N = 12 metals (Fe, Ru, Re, Co, Rh, Ir, Ni, Pd, Pt, Cu, Ag, Au —
     includes unseen Groups 7-8 AND unseen stepped (211) facet!)

Uses the exact Abild-Pedersen (2007) valence scaling E_OH_proxy = 0.50 * E_O* to test:
  (a) Blind transfer (m, c_node, A_rel 100% frozen from Exp 12; only 1 global gas-reference offset)
  (b) Independent 4-model refit (Classical Sabatier, Linear-n, (Z*alpha)^2, Two-Channel) on both facets
  (c) Direct 4d -> 5d decoupling audit on stepped (211) pairs (Rh->Ir, Pd->Pt, Ag->Au)
"""

from __future__ import annotations

import csv
import json
import math
import statistics
from datetime import datetime, timezone
from pathlib import Path

from pade_relativistic_chem.atomic import coulomb_depth

WORKSPACE_ROOT = Path(__file__).resolve().parents[1]
SUNCAT_TXT = WORKSPACE_ROOT / "data" / "reproducibility" / "raw" / "catalysis" / "suncat_catmap_energies.txt"
OUT_CSV = WORKSPACE_ROOT / "data" / "reproducibility" / "suncat_rpbe_blind_111_211.csv"
RESULTS_DIR = WORKSPACE_ROOT / "results"
RUN_INDEX_PATH = RESULTS_DIR / "RUN_INDEX.md"

METAL_META = {
    "Fe": (26, 4, "G8"), "Ru": (44, 5, "G8"), "Os": (76, 6, "G8"),
    "Re": (75, 6, "G7"),
    "Co": (27, 4, "G9"), "Rh": (45, 5, "G9"), "Ir": (77, 6, "G9"),
    "Ni": (28, 4, "G10"), "Pd": (46, 5, "G10"), "Pt": (78, 6, "G10"),
    "Cu": (29, 4, "G11"), "Ag": (47, 5, "G11"), "Au": (79, 6, "G11"),
}

# Frozen Exp 12 parameters (fitted ONLY on sabatier_fcc111_9.csv)
FROZEN_CLASSICAL_M = 0.4539
FROZEN_2CH_M = 0.4020
FROZEN_2CH_CNODE = 0.3541
FROZEN_2CH_AREL = 1.9979


def solve_linear_system(a: list[list[float]], b: list[float]) -> list[float]:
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


def parse_suncat(path: Path) -> list[dict]:
    co_gas = 0.0
    table: dict[tuple[str, str], dict] = {}
    with path.open("r", encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            surf = row["surface_name"].strip()
            site = row["site_name"].strip()
            spec = row["species_name"].strip()
            ef = float(row["formation_energy"])
            if surf == "None" and spec == "CO":
                co_gas = ef
                continue
            if surf not in METAL_META or site not in ("111", "211") or spec not in ("CO", "O"):
                continue
            key = (surf, site)
            if key not in table:
                z, per, grp = METAL_META[surf]
                table[key] = {"metal": surf, "facet": site, "Z": z, "period": per, "group": grp}
            table[key][f"ef_{spec}"] = ef

    rows = []
    for (surf, site), d in sorted(table.items(), key=lambda kv: (kv[0][1], kv[1]["Z"])):
        if "ef_CO" in d and "ef_O" in d:
            d["e_co_ads"] = round(d["ef_CO"] - co_gas, 4)
            d["e_o_ef"] = round(d["ef_O"], 4)
            d["e_oh_proxy"] = round(0.50 * d["ef_O"], 4)
            rows.append(d)
    return rows


def evaluate_facet(rows: list[dict], facet: str) -> dict:
    sub = [r for r in rows if r["facet"] == facet]
    y = [r["e_oh_proxy"] for r in sub]
    e_co = [r["e_co_ads"] for r in sub]
    n_vals = [float(r["period"]) for r in sub]
    za2 = [coulomb_depth(float(r["Z"])) ** 2 for r in sub]
    th = [0.0 if r["period"] == 4 else 1.0 for r in sub]

    # 1. Zero-free-parameter blind transfer (only 1 constant reference-state offset delta_b)
    raw_cl = [FROZEN_CLASSICAL_M * c for c in e_co]
    off_cl = statistics.mean(yi - pi for yi, pi in zip(y, raw_cl))
    pred_blind_cl = [pi + off_cl for pi in raw_cl]
    rms_blind_cl, _ = rms_bic(y, pred_blind_cl, k=1)

    raw_2ch = [FROZEN_2CH_M * c + FROZEN_2CH_CNODE * t + FROZEN_2CH_AREL * z2 for c, t, z2 in zip(e_co, th, za2)]
    off_2ch = statistics.mean(yi - pi for yi, pi in zip(y, raw_2ch))
    pred_blind_2ch = [pi + off_2ch for pi in raw_2ch]
    rms_blind_2ch, _ = rms_bic(y, pred_blind_2ch, k=1)

    # 2. Independent refit on this unseen facet
    XA = [[1.0, c] for c in e_co]
    XB = [[1.0, c, n - 4.0] for c, n in zip(e_co, n_vals)]
    XC = [[1.0, c, z2] for c, z2 in zip(e_co, za2)]
    XD = [[1.0, c, t, z2] for c, t, z2 in zip(e_co, th, za2)]

    cA, cB, cC, cD = ols_fit(XA, y), ols_fit(XB, y), ols_fit(XC, y), ols_fit(XD, y)
    def p(X, c):
        return [sum(ci * xi for ci, xi in zip(c, row)) for row in X]

    rmsA, bicA = rms_bic(y, p(XA, cA), k=2)
    rmsB, bicB = rms_bic(y, p(XB, cB), k=3)
    rmsC, bicC = rms_bic(y, p(XC, cC), k=3)
    rmsD, bicD = rms_bic(y, p(XD, cD), k=4)

    # 3. Direct 4d -> 5d empirical pairs on this facet
    by_m = {r["metal"]: r for r in sub}
    pairs = []
    for m4, m5 in [("Rh", "Ir"), ("Pd", "Pt"), ("Ag", "Au")]:
        if m4 in by_m and m5 in by_m:
            r4, r5 = by_m[m4], by_m[m5]
            d_oh_obs = r5["e_oh_proxy"] - r4["e_oh_proxy"]
            d_co_obs = r5["e_co_ads"] - r4["e_co_ads"]
            # Pure decoupling at fixed CO* = d_oh_obs - m * d_co_obs
            decouple_obs = d_oh_obs - FROZEN_2CH_M * d_co_obs
            d_za2 = coulomb_depth(r5["Z"]) ** 2 - coulomb_depth(r4["Z"]) ** 2
            decouple_pred = FROZEN_2CH_AREL * d_za2
            pairs.append(
                {
                    "pair": f"{m4}->{m5}",
                    "d_e_co_ev": round(d_co_obs, 3),
                    "d_e_oh_proxy_ev": round(d_oh_obs, 3),
                    "decouple_obs_ev": round(decouple_obs, 3),
                    "decouple_pred_v61_ev": round(decouple_pred, 3),
                    "err_ev": round(decouple_obs - decouple_pred, 3),
                }
            )

    return {
        "facet": facet,
        "N": len(sub),
        "metals": [r["metal"] for r in sub],
        "blind_transfer_frozen_Exp12": {
            "classical_sabatier_rms_ev": round(rms_blind_cl, 4),
            "two_channel_v61_rms_ev": round(rms_blind_2ch, 4),
            "rms_improvement_pct": round(100.0 * (rms_blind_cl - rms_blind_2ch) / rms_blind_cl, 1),
        },
        "independent_refit": {
            "A_classical": {"rms_ev": round(rmsA, 4), "bic": round(bicA, 2), "coeffs": [round(v, 4) for v in cA]},
            "B_linear_n": {"rms_ev": round(rmsB, 4), "bic": round(bicB, 2), "coeffs": [round(v, 4) for v in cB]},
            "C_za2_only": {"rms_ev": round(rmsC, 4), "bic": round(bicC, 2), "coeffs": [round(v, 4) for v in cC]},
            "D_two_channel": {
                "rms_ev": round(rmsD, 4),
                "bic": round(bicD, 2),
                "dBIC_vs_A": round(bicA - bicD, 2),
                "b": round(cD[0], 4),
                "m": round(cD[1], 4),
                "c_node": round(cD[2], 4),
                "A_rel": round(cD[3], 4),
            },
        },
        "pairs_4d_to_5d": pairs,
    }


def main() -> None:
    rows = parse_suncat(SUNCAT_TXT)
    with OUT_CSV.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=["facet", "group", "metal", "Z", "period", "e_co_ads", "e_o_ef", "e_oh_proxy"])
        w.writeheader()
        for r in rows:
            w.writerow({k: r[k] for k in w.fieldnames})

    res_111 = evaluate_facet(rows, "111")
    res_211 = evaluate_facet(rows, "211")

    ts_id = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    run_id = f"19_n04_blind_suncat_catalysis_{ts_id}"
    payload = {
        "run_id": run_id,
        "source": "SUNCAT-Center/catmap tutorials/3-refining_microkinetic_model/energies.txt (RPBE DFT)",
        "facets": {"111": res_111, "211": res_211},
    }
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    out_file = RESULTS_DIR / f"{run_id}.json"
    out_file.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")

    b111 = res_111["blind_transfer_frozen_Exp12"]
    b211 = res_211["blind_transfer_frozen_Exp12"]
    status = "PASS" if (b111["two_channel_v61_rms_ev"] < b111["classical_sabatier_rms_ev"] and b211["two_channel_v61_rms_ev"] < b211["classical_sabatier_rms_ev"]) else "MIXED"
    ts_human = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    notes = (
        f"N-04 Blind SUNCAT RPBE catalysis: (111) N=8 blind 2Ch RMS={b111['two_channel_v61_rms_ev']} vs Classical {b111['classical_sabatier_rms_ev']} eV; "
        f"(211) N=12 blind 2Ch RMS={b211['two_channel_v61_rms_ev']} vs Classical {b211['classical_sabatier_rms_ev']} eV"
    )
    with RUN_INDEX_PATH.open("a", encoding="utf-8") as f:
        f.write(f"| `{run_id}` | {ts_human} | `{Path(__file__).name}` | {status} | `{out_file.name}` | {notes} |\n")

    print("=== NEW EXTERNAL TEST N-04: BLIND SUNCAT-CENTER RPBE DFT CATALYSIS TEST ===")
    print(f"Exported CSV: {OUT_CSV}")
    print(f"Saved report: {out_file}\n")
    for label, res in [("Terrace (111)", res_111), ("Stepped (211)", res_211)]:
        bt = res["blind_transfer_frozen_Exp12"]
        rf = res["independent_refit"]
        print(f"--- {label} (N = {res['N']}: {', '.join(res['metals'])}) ---")
        print(f"  BLIND TRANSFER (Exp 12 frozen, 0 slope/channel params):")
        print(f"    Classical Sabatier RMS : {bt['classical_sabatier_rms_ev']:.4f} eV")
        print(f"    Two-Channel v6.1 RMS   : {bt['two_channel_v61_rms_ev']:.4f} eV  ({bt['rms_improvement_pct']:+.1f}%)")
        print(f"  INDEPENDENT REFIT:")
        print(f"    A Classical  : RMS = {rf['A_classical']['rms_ev']:.4f} eV | BIC = {rf['A_classical']['bic']:+.2f}")
        print(f"    B Linear-n   : RMS = {rf['B_linear_n']['rms_ev']:.4f} eV | BIC = {rf['B_linear_n']['bic']:+.2f}")
        print(f"    C (Z*a)^2    : RMS = {rf['C_za2_only']['rms_ev']:.4f} eV | BIC = {rf['C_za2_only']['bic']:+.2f}")
        print(
            f"    D Two-Channel: RMS = {rf['D_two_channel']['rms_ev']:.4f} eV | BIC = {rf['D_two_channel']['bic']:+.2f} "
            f"(dBIC vs A = {rf['D_two_channel']['dBIC_vs_A']:+.2f}; c_node={rf['D_two_channel']['c_node']:+.3f}, A_rel={rf['D_two_channel']['A_rel']:+.3f})"
        )
        print("  4d -> 5d Pairs (at fixed CO*):")
        for pr in res["pairs_4d_to_5d"]:
            print(
                f"    {pr['pair']:7s}: dCO={pr['d_e_co_ev']:+.3f}, dOH_proxy={pr['d_e_oh_proxy_ev']:+.3f} | "
                f"decouple obs={pr['decouple_obs_ev']:+.3f} vs v6.1 pred={pr['decouple_pred_v61_ev']:+.3f} (err={pr['err_ev']:+.3f} eV)"
            )
        print()


if __name__ == "__main__":
    main()
