"""New External Test N-05b: Buddha's Void Potential Funnel Channel-Counting Rule
Across 4 Independent Superheavy Ionization Series (E119, E120, Rg, Cn — 6 Blind Targets).

Tests the zero-free-parameter Buddha's Void selection rule for Z_0(m) = Z_1 / sqrt(m) (Z_1 = 189.1):
  - Noble-gas p^6-core s-block (single relativistic channel: s contraction only) -> m = 1 (Z_0 = 189.10)
      * Group 1  I_1: K, Rb, Cs, Fr  -> Blind E119 (4.783 eV, Borschevsky+13)
      * Group 2  I_1: Ca, Sr, Ba, Ra -> Blind E120 (5.851 eV, Borschevsky+13)
      * Group 2  I_2: Ca, Sr, Ba, Ra -> Blind E120 (11.137 eV, Borschevsky+13)
  - Filled d^10-core s-block (two coupled relativistic channels: s contraction + d^10 expansion) -> m = 2 (Z_0 = 133.71)
      * Group 11 I_1: Cu, Ag, Au     -> Blind Rg   (10.60 eV, Eliav+94 / Pershina)
      * Group 12 I_1: Zn, Cd, Hg     -> Blind Cn   (11.97 eV, Eliav+95 / Yu+07)
      * Group 12 I_2: Zn, Cd, Hg     -> Blind Cn   (22.49 eV, Eliav+95 / Yu+07)

Compares Classical n^-beta, Always m=1, Always m=2, and the Channel-Counting Rule (p^6->m=1, d^10->m=2)
with ZERO free relativistic parameters.
"""

from __future__ import annotations

import json
import math
from datetime import datetime, timezone
from pathlib import Path

from pade_relativistic_chem.constants import Z1_UNIVERSAL

WORKSPACE_ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = WORKSPACE_ROOT / "results"
RUN_INDEX_PATH = RESULTS_DIR / "RUN_INDEX.md"

Z0_M1 = Z1_UNIVERSAL                  # 189.10
Z0_M2 = Z1_UNIVERSAL / math.sqrt(2.0) # 133.7139

SERIES = [
    {
        "id": "G1_I1_E119",
        "core_type": "p6_core",
        "predicted_m": 1,
        "train": [
            ("K", 19, 4, 4.34066),
            ("Rb", 37, 5, 4.17713),
            ("Cs", 55, 6, 3.89390),
            ("Fr", 87, 7, 4.07274),
        ],
        "blind": ("E119", 119, 8, 4.783),
    },
    {
        "id": "G2_I1_E120",
        "core_type": "p6_core",
        "predicted_m": 1,
        "train": [
            ("Ca", 20, 4, 6.11316),
            ("Sr", 38, 5, 5.69487),
            ("Ba", 56, 6, 5.21170),
            ("Ra", 88, 7, 5.27842),
        ],
        "blind": ("E120", 120, 8, 5.851),
    },
    {
        "id": "G2_I2_E120",
        "core_type": "p6_core",
        "predicted_m": 1,
        "train": [
            ("Ca", 20, 4, 11.87172),
            ("Sr", 38, 5, 11.03010),
            ("Ba", 56, 6, 10.00383),
            ("Ra", 88, 7, 10.14715),
        ],
        "blind": ("E120", 120, 8, 11.137),
    },
    {
        "id": "G11_I1_Rg",
        "core_type": "d10_core",
        "predicted_m": 2,
        "train": [
            ("Cu", 29, 4, 7.72638),
            ("Ag", 47, 5, 7.57623),
            ("Au", 79, 6, 9.22555),
        ],
        "blind": ("Rg", 111, 7, 10.600),
    },
    {
        "id": "G12_I1_Cn",
        "core_type": "d10_core",
        "predicted_m": 2,
        "train": [
            ("Zn", 30, 4, 9.39420),
            ("Cd", 48, 5, 8.99382),
            ("Hg", 80, 6, 10.43750),
        ],
        "blind": ("Cn", 112, 7, 11.970),
    },
    {
        "id": "G12_I2_Cn",
        "core_type": "d10_core",
        "predicted_m": 2,
        "train": [
            ("Zn", 30, 4, 17.96440),
            ("Cd", 48, 5, 16.90830),
            ("Hg", 80, 6, 18.75600),
        ],
        "blind": ("Cn", 112, 7, 22.490),
    },
]


def fit_power(ns: list[float], ys: list[float]) -> tuple[float, float]:
    xs = [math.log(n) for n in ns]
    lys = [math.log(y) for y in ys]
    mx, my = sum(xs) / len(xs), sum(lys) / len(lys)
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, lys))
    slope = sxy / sxx
    return math.exp(my - slope * mx), -slope


def predict_blind(train: list[tuple], blind: tuple, z0: float | None) -> tuple[float, float]:
    ns = [float(t[2]) for t in train]
    zs = [float(t[1]) for t in train]
    ys = [float(t[3]) for t in train]
    if z0 is None:
        e0, beta = fit_power(ns, ys)
        pred = e0 * (blind[2] ** (-beta))
    else:
        y_de = [y / (1.0 + (z / z0) ** 2) for y, z in zip(ys, zs)]
        e0, beta = fit_power(ns, y_de)
        pred = e0 * (blind[2] ** (-beta)) * (1.0 + (blind[1] / z0) ** 2)
    err_pct = 100.0 * (pred - blind[3]) / blind[3]
    return pred, err_pct


def main() -> None:
    rows = []
    errs_cl, errs_m1, errs_m2, errs_rule = [], [], [], []

    for s in SERIES:
        tr, bl = s["train"], s["blind"]
        p_cl, e_cl = predict_blind(tr, bl, None)
        p_m1, e_m1 = predict_blind(tr, bl, Z0_M1)
        p_m2, e_m2 = predict_blind(tr, bl, Z0_M2)
        p_rule, e_rule = (p_m1, e_m1) if s["predicted_m"] == 1 else (p_m2, e_m2)

        errs_cl.append(e_cl)
        errs_m1.append(e_m1)
        errs_m2.append(e_m2)
        errs_rule.append(e_rule)

        rows.append(
            {
                "id": s["id"],
                "core_type": s["core_type"],
                "predicted_m": s["predicted_m"],
                "target_ev": bl[3],
                "classical_ev": round(p_cl, 3),
                "classical_err_pct": round(e_cl, 2),
                "m1_ev": round(p_m1, 3),
                "m1_err_pct": round(e_m1, 2),
                "m2_ev": round(p_m2, 3),
                "m2_err_pct": round(e_m2, 2),
                "rule_ev": round(p_rule, 3),
                "rule_err_pct": round(e_rule, 2),
            }
        )

    def rms(vals: list[float]) -> float:
        return round(math.sqrt(sum(v * v for v in vals) / len(vals)), 2)

    summary = {
        "classical_oos_rms_pct": rms(errs_cl),
        "always_m1_oos_rms_pct": rms(errs_m1),
        "always_m2_oos_rms_pct": rms(errs_m2),
        "channel_rule_oos_rms_pct": rms(errs_rule),
        "p6_core_m1_rms_pct": rms([r["m1_err_pct"] for r in rows if r["core_type"] == "p6_core"]),
        "p6_core_m2_rms_pct": rms([r["m2_err_pct"] for r in rows if r["core_type"] == "p6_core"]),
        "d10_core_m1_rms_pct": rms([r["m1_err_pct"] for r in rows if r["core_type"] == "d10_core"]),
        "d10_core_m2_rms_pct": rms([r["m2_err_pct"] for r in rows if r["core_type"] == "d10_core"]),
    }

    ts_id = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    run_id = f"21_n05b_channel_counting_{ts_id}"
    payload = {"run_id": run_id, "Z0_m1": round(Z0_M1, 2), "Z0_m2": round(Z0_M2, 2), "summary": summary, "series": rows}
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    out_file = RESULTS_DIR / f"{run_id}.json"
    out_file.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")

    passed = summary["channel_rule_oos_rms_pct"] < min(summary["always_m1_oos_rms_pct"], summary["always_m2_oos_rms_pct"])
    status = "PASS" if passed else "MIXED"
    ts_human = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    notes = (
        f"N-05b 4-group channel-counting blind test (6 superheavy targets, 0 rel params): "
        f"Rule OOS RMS={summary['channel_rule_oos_rms_pct']}% vs Classical {summary['classical_oos_rms_pct']}%, "
        f"Always-m1 {summary['always_m1_oos_rms_pct']}%, Always-m2 {summary['always_m2_oos_rms_pct']}%"
    )
    with RUN_INDEX_PATH.open("a", encoding="utf-8") as f:
        f.write(f"| `{run_id}` | {ts_human} | `{Path(__file__).name}` | {status} | `{out_file.name}` | {notes} |\n")

    print("=== NEW EXTERNAL TEST N-05b: 4-GROUP CHANNEL-COUNTING RULE (6 BLIND SUPERHEAVY TARGETS) ===")
    print(f"Saved report: {out_file}\n")
    print(f"{'Series':12s} {'Core':8s} {'m':>2s} | {'QED':>6s} | {'Class%':>7s} | {'m=1 %':>7s} | {'m=2 %':>7s} | {'Rule %':>7s}")
    for r in rows:
        print(
            f"{r['id']:12s} {r['core_type']:8s} {r['predicted_m']:2d} | {r['target_ev']:6.3f} | "
            f"{r['classical_err_pct']:+6.2f}% | {r['m1_err_pct']:+6.2f}% | {r['m2_err_pct']:+6.2f}% | {r['rule_err_pct']:+6.2f}%"
        )
    print("\n--- Aggregate Blind OOS RMS Across All 6 Superheavy Targets (0 Free Rel. Params) ---")
    print(f"  Classical n^-beta : {summary['classical_oos_rms_pct']:5.2f}%")
    print(f"  Always m = 1      : {summary['always_m1_oos_rms_pct']:5.2f}%  (p6-core: {summary['p6_core_m1_rms_pct']:.2f}%, d10-core: {summary['d10_core_m1_rms_pct']:.2f}%)")
    print(f"  Always m = 2      : {summary['always_m2_oos_rms_pct']:5.2f}%  (p6-core: {summary['p6_core_m2_rms_pct']:.2f}%, d10-core: {summary['d10_core_m2_rms_pct']:.2f}%)")
    print(f"  CHANNEL RULE      : {summary['channel_rule_oos_rms_pct']:5.2f}%  [{'PASS' if passed else 'MIXED'}]")


if __name__ == "__main__":
    main()
