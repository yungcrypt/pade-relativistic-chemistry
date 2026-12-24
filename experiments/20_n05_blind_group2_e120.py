"""New External Test N-05: Brand-New Atomic Observable Never Used in v6.0/v6.1 —
Group 2 Second (I_2) & First (I_1) Ionization Energies into Period-8 Element 120 (E120).

Confronts the locked universal Potential Funnel m = 2 energy scale:
    Z_0(m = 2) = Z_1 / sqrt(2) = 189.1 / sqrt(2) = 133.7139   (p = 2, ZERO free rel. params)
    E(n, Z) = E_0 * n^(-beta) * [1 + (Z / Z_0)^2]

against completely unseen NIST experimental Group 2 alkaline-earth ionization potentials
(Ca, Sr, Ba, Ra; plus Mg sensitivity check) and predicts Period-8 E120 (Z = 120, n = 8)
completely blindly against high-level relativistic FS-CCSDT+QED benchmarks:
  - Borschevsky, Pershina, Eliav & Kaldor (2013), Phys. Rev. A 88, 012510:
      I_2(E120) = 11.137 eV
      I_1(E120) =  5.851 eV

Kill Criterion (docs/NEW_EXTERNAL_TESTS.md):
  Blind prediction misses published relativistic QED I_2(E120) by > 3% or fails to beat
  classical n^(-beta) scaling.
"""

from __future__ import annotations

import csv
import json
import math
from datetime import datetime, timezone
from pathlib import Path

from pade_relativistic_chem.constants import Z1_UNIVERSAL

WORKSPACE_ROOT = Path(__file__).resolve().parents[1]
OUT_CSV = WORKSPACE_ROOT / "data" / "reproducibility" / "atomic_n05_group2_e120.csv"
RESULTS_DIR = WORKSPACE_ROOT / "results"
RUN_INDEX_PATH = RESULTS_DIR / "RUN_INDEX.md"

Z0_M2_LOCKED = Z1_UNIVERSAL / math.sqrt(2.0)  # 133.7139

# NIST ASD critically evaluated Group 2 I_1 & I_2 [eV] + Borschevsky+13 PRA 88, 012510 E120
GROUP2_DATA = [
    {"element": "Mg", "Z": 12, "n": 3, "I1_ev": 7.64624, "I2_ev": 15.03527, "split": "sensitivity", "source": "NIST ASD"},
    {"element": "Ca", "Z": 20, "n": 4, "I1_ev": 6.11316, "I2_ev": 11.87172, "split": "train", "source": "NIST ASD"},
    {"element": "Sr", "Z": 38, "n": 5, "I1_ev": 5.69487, "I2_ev": 11.03010, "split": "train", "source": "NIST ASD"},
    {"element": "Ba", "Z": 56, "n": 6, "I1_ev": 5.21170, "I2_ev": 10.00383, "split": "train", "source": "NIST ASD"},
    {"element": "Ra", "Z": 88, "n": 7, "I1_ev": 5.27842, "I2_ev": 10.14715, "split": "train", "source": "NIST ASD"},
    {"element": "E120", "Z": 120, "n": 8, "I1_ev": 5.85100, "I2_ev": 11.13700, "split": "blind_oos", "source": "Borschevsky+13 PRA 88 012510"},
]


def fit_log_power_law(ns: list[float], ys: list[float]) -> tuple[float, float]:
    """Fit y = E_0 * n^(-beta) via exact OLS in log space."""
    xs = [math.log(n) for n in ns]
    lys = [math.log(y) for y in ys]
    mx = sum(xs) / len(xs)
    my = sum(lys) / len(lys)
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, lys))
    slope = sxy / sxx
    beta = -slope
    e0 = math.exp(my - slope * mx)
    return e0, beta


def evaluate_observable(train_rows: list[dict], blind_row: dict, key: str) -> dict:
    ns = [float(r["n"]) for r in train_rows]
    zs = [float(r["Z"]) for r in train_rows]
    ys = [float(r[key]) for r in train_rows]

    # 1. Classical power law: E(n) = E_0 * n^(-beta)
    e0_cl, beta_cl = fit_log_power_law(ns, ys)
    pred_tr_cl = [e0_cl * (n ** (-beta_cl)) for n in ns]
    rms_tr_cl = 100.0 * math.sqrt(sum(((p - y) / y) ** 2 for p, y in zip(pred_tr_cl, ys)) / len(ys))
    pred_oos_cl = e0_cl * (blind_row["n"] ** (-beta_cl))
    err_oos_cl = 100.0 * (pred_oos_cl - blind_row[key]) / blind_row[key]

    # 2. Locked Void m = 2: E(n, Z) = E_0 * n^(-beta) * [1 + (Z / Z0_M2_LOCKED)^2]
    # Divide out the locked relativistic factor, then fit ONLY classical (E_0, beta)
    y_de_rel = [y / (1.0 + (z / Z0_M2_LOCKED) ** 2) for y, z in zip(ys, zs)]
    e0_v, beta_v = fit_log_power_law(ns, y_de_rel)
    pred_tr_v = [e0_v * (n ** (-beta_v)) * (1.0 + (z / Z0_M2_LOCKED) ** 2) for n, z in zip(ns, zs)]
    rms_tr_v = 100.0 * math.sqrt(sum(((p - y) / y) ** 2 for p, y in zip(pred_tr_v, ys)) / len(ys))
    pred_oos_v = e0_v * (blind_row["n"] ** (-beta_v)) * (1.0 + (blind_row["Z"] / Z0_M2_LOCKED) ** 2)
    err_oos_v = 100.0 * (pred_oos_v - blind_row[key]) / blind_row[key]

    # 3. Diagnostic: what Z_0 does the training set ALONE prefer (without seeing E120)?
    best_z0 = Z0_M2_LOCKED
    best_rms = 1e9
    for z0_i in range(900, 2001):
        z0 = z0_i / 10.0
        ydr = [y / (1.0 + (z / z0) ** 2) for y, z in zip(ys, zs)]
        e0_t, b_t = fit_log_power_law(ns, ydr)
        pt = [e0_t * (n ** (-b_t)) * (1.0 + (z / z0) ** 2) for n, z in zip(ns, zs)]
        rms_t = 100.0 * math.sqrt(sum(((p - y) / y) ** 2 for p, y in zip(pt, ys)) / len(ys))
        if rms_t < best_rms:
            best_rms = rms_t
            best_z0 = z0

    ydr_b = [y / (1.0 + (z / best_z0) ** 2) for y, z in zip(ys, zs)]
    e0_b, beta_b = fit_log_power_law(ns, ydr_b)
    pred_oos_free = e0_b * (blind_row["n"] ** (-beta_b)) * (1.0 + (blind_row["Z"] / best_z0) ** 2)
    err_oos_free = 100.0 * (pred_oos_free - blind_row[key]) / blind_row[key]

    per_el = []
    for r, pc, pv in zip(train_rows, pred_tr_cl, pred_tr_v):
        per_el.append(
            {
                "element": r["element"],
                "obs_ev": r[key],
                "classical_ev": round(pc, 4),
                "void_m2_ev": round(pv, 4),
                "void_err_pct": round(100.0 * (pv - r[key]) / r[key], 2),
            }
        )

    return {
        "observable": key,
        "train_elements": [r["element"] for r in train_rows],
        "target_E120_ev": blind_row[key],
        "classical": {
            "E0": round(e0_cl, 4),
            "beta": round(beta_cl, 4),
            "train_rms_pct": round(rms_tr_cl, 2),
            "blind_E120_pred_ev": round(pred_oos_cl, 4),
            "blind_E120_err_pct": round(err_oos_cl, 2),
        },
        "void_m2_locked": {
            "Z0_locked": round(Z0_M2_LOCKED, 2),
            "E0": round(e0_v, 4),
            "beta": round(beta_v, 4),
            "train_rms_pct": round(rms_tr_v, 2),
            "blind_E120_pred_ev": round(pred_oos_v, 4),
            "blind_E120_err_pct": round(err_oos_v, 2),
            "passed_3pct_criterion": abs(err_oos_v) <= 3.0,
        },
        "free_Z0_diagnostic": {
            "Z0_train_preferred": round(best_z0, 1),
            "Z0_deviation_from_133p7_pct": round(100.0 * (best_z0 - Z0_M2_LOCKED) / Z0_M2_LOCKED, 1),
            "train_rms_pct": round(best_rms, 2),
            "blind_E120_pred_ev": round(pred_oos_free, 4),
            "blind_E120_err_pct": round(err_oos_free, 2),
        },
        "train_residuals": per_el,
    }


def main() -> None:
    with OUT_CSV.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=["element", "Z", "n", "I1_ev", "I2_ev", "split", "source"])
        w.writeheader()
        w.writerows(GROUP2_DATA)

    train_4 = [r for r in GROUP2_DATA if r["split"] == "train"]       # Ca, Sr, Ba, Ra (n=4..7)
    train_5 = [r for r in GROUP2_DATA if r["split"] in ("sensitivity", "train")]  # Mg..Ra (n=3..7)
    blind = [r for r in GROUP2_DATA if r["split"] == "blind_oos"][0]  # E120 (n=8)

    res_i2_4 = evaluate_observable(train_4, blind, "I2_ev")
    res_i1_4 = evaluate_observable(train_4, blind, "I1_ev")
    res_i2_5 = evaluate_observable(train_5, blind, "I2_ev")
    res_i1_5 = evaluate_observable(train_5, blind, "I1_ev")

    ts_id = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    run_id = f"20_n05_blind_group2_e120_{ts_id}"
    payload = {
        "run_id": run_id,
        "Z0_m2_locked": round(Z0_M2_LOCKED, 4),
        "primary_Ca_to_Ra": {"I2": res_i2_4, "I1": res_i1_4},
        "sensitivity_Mg_to_Ra": {"I2": res_i2_5, "I1": res_i1_5},
    }
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    out_file = RESULTS_DIR / f"{run_id}.json"
    out_file.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")

    v_i2 = res_i2_4["void_m2_locked"]
    c_i2 = res_i2_4["classical"]
    v_i1 = res_i1_4["void_m2_locked"]
    status = "PASS" if v_i2["passed_3pct_criterion"] else "FAIL"
    ts_human = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    notes = (
        f"N-05 Blind Group 2 -> Period-8 E120 (locked Z0=133.71, 0 rel params): "
        f"I_2(E120) pred={v_i2['blind_E120_pred_ev']} vs QED 11.137 eV ({v_i2['blind_E120_err_pct']:+.2f}%, vs Classical {c_i2['blind_E120_err_pct']:+.2f}%); "
        f"I_1(E120) pred={v_i1['blind_E120_pred_ev']} vs 5.851 eV ({v_i1['blind_E120_err_pct']:+.2f}%)"
    )
    with RUN_INDEX_PATH.open("a", encoding="utf-8") as f:
        f.write(f"| `{run_id}` | {ts_human} | `{Path(__file__).name}` | {status} | `{out_file.name}` | {notes} |\n")

    print("=== NEW EXTERNAL TEST N-05: BRAND-NEW BLIND PERIOD-8 E120 (GROUP 2 I_2 & I_1) ===")
    print(f"Locked Universal Scale: Z_0(m=2) = {Z0_M2_LOCKED:.2f} (ZERO free relativistic parameters)")
    print(f"Exported CSV: {OUT_CSV}")
    print(f"Saved report: {out_file}\n")

    for title, res in [
        ("PRIMARY: Group 2 I_2 (Ca..Ra -> Blind E120)", res_i2_4),
        ("BONUS:   Group 2 I_1 (Ca..Ra -> Blind E120)", res_i1_4),
        ("SENSITIVITY: I_2 (Mg..Ra -> Blind E120)", res_i2_5),
        ("SENSITIVITY: I_1 (Mg..Ra -> Blind E120)", res_i1_5),
    ]:
        cl = res["classical"]
        vd = res["void_m2_locked"]
        fr = res["free_Z0_diagnostic"]
        print(f"--- {title} (QED Target = {res['target_E120_ev']:.3f} eV) ---")
        print(f"  Classical n^-beta : train RMS={cl['train_rms_pct']:5.2f}% | Blind E120 = {cl['blind_E120_pred_ev']:7.3f} eV ({cl['blind_E120_err_pct']:+6.2f}%)")
        print(f"  Locked Void m=2   : train RMS={vd['train_rms_pct']:5.2f}% | Blind E120 = {vd['blind_E120_pred_ev']:7.3f} eV ({vd['blind_E120_err_pct']:+6.2f}%)  [{'PASS' if vd['passed_3pct_criterion'] else 'FAIL'}]")
        print(f"  Free-Z0 (train)   : preferred Z0={fr['Z0_train_preferred']:5.1f} ({fr['Z0_deviation_from_133p7_pct']:+.1f}% vs 133.7) | Blind E120 = {fr['blind_E120_pred_ev']:7.3f} eV ({fr['blind_E120_err_pct']:+6.2f}%)")
        print()


if __name__ == "__main__":
    main()
