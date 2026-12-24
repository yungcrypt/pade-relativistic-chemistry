"""C-02: Buddha's Void Lead-Free Solar Perovskite 6s^2 Inert-Pair Stability Screener.

Uses the locked universal m = 2 Potential Funnel scale (Z_0(2) = 189.1 / sqrt(2) = 133.71,
verified to 3.69% blind OOS RMS across 6 superheavy targets in N-05b) to quantify the
relativistic ns^2 inert-pair stabilization factor:
    R_rel(Z) = 1 + (Z / Z_0(2))^2
across heavy p-block ns^2 B-site cations (Ge2+, Sn2+, Sb3+, Te4+, In+, Tl+, Pb2+, Bi3+)
and ordered double-perovskite / halide-absorber combinations.

Benchmarks every lead-free candidate against Pb2+ (Z=82, R_rel=1.376) on:
  - Inert-pair oxidation-resistance match (Delta R_rel vs Pb2+)
  - Defect-tolerance index (requires R_rel >= 1.25 to keep ns^2 antibonding VBM intact)
  - Toxicity & air-stability classification

Exports:
  - predictions/c02_perovskite_6s2_rankings.csv
  - predictions/c02_perovskite_report.md
"""

from __future__ import annotations

import csv
import math
from pathlib import Path

from pade_relativistic_chem.constants import Z1_UNIVERSAL

PRED_DIR = Path(__file__).resolve().parent
OUT_CSV = PRED_DIR / "c02_perovskite_6s2_rankings.csv"
OUT_MD = PRED_DIR / "c02_perovskite_report.md"

Z0_M2 = Z1_UNIVERSAL / math.sqrt(2.0)  # 133.7139
R_REL_PB = 1.0 + (82.0 / Z0_M2) ** 2   # 1.3760

# (Formula, active_ns2_ion, Z_eff, shell, ionic_radius_A, toxic_flag, exp_bandgap_eV, known_status)
CANDIDATES = [
    ("CsPbI3 (Reference)", "Pb2+", 82, "6s2", 1.19, "TOXIC_PB", 1.73, "Benchmark: defect-tolerant, air-stable 6s2"),
    ("CsSnI3", "Sn2+", 50, "5s2", 1.15, "SAFE", 1.30, "Fails in air: rapid Sn2+ -> Sn4+ oxidation"),
    ("CsGeI3", "Ge2+", 32, "4s2", 0.73, "SAFE", 1.60, "Fails in air: rapid Ge2+ -> Ge4+ oxidation"),
    ("Cs3Sb2I9", "Sb3+", 51, "5s2", 0.76, "LOW_TOX", 2.05, "Moderate stability, indirect/0D traps"),
    ("Cs2Sn0.5Te0.5I6", "Sn2+/Te4+", 51, "5s2", 1.06, "SAFE", 1.45, "Partial Te4+ stabilization, moderate oxidation"),
    ("Cs2AgBiBr6", "Bi3+", 83, "6s2", 1.03, "SAFE", 2.19, "Air-stable 6s2 double perovskite (indirect Eg)"),
    ("Cs2AgBiI6 (NC/alloy)", "Bi3+", 83, "6s2", 1.03, "SAFE", 1.75, "Ideal bandgap + full 6s2 stabilization"),
    ("AgBiI4 / Ag2BiI5 (Rudorffite)", "Bi3+", 83, "6s2", 1.03, "SAFE", 1.80, "High stability, strong 6s2 lone-pair VBM"),
    ("Cs2Ag(In0.5Bi0.5)Br6", "Bi3+", 83, "6s2", 0.92, "SAFE", 2.00, "Direct-gap tuned Bi3+ double perovskite"),
    ("Cs2NaBiI6", "Bi3+", 83, "6s2", 1.03, "SAFE", 1.66, "Air-stable 6s2, direct-like transition"),
    ("Cs3Bi2I9", "Bi3+", 83, "6s2", 1.03, "SAFE", 2.10, "Ultra-stable 6s2, 0D dimer confinement"),
    ("Cu2AgBiI6", "Bi3+", 83, "6s2", 1.03, "SAFE", 2.02, "Direct-gap p-type Bi3+ halide absorber"),
    ("Cs2(Sn0.5Bi0.5)AgI6", "Sn2+/Bi3+", 66.5, "5s2/6s2", 1.09, "SAFE", 1.55, "Hybrid 5s2/6s2 bridge"),
    ("CsTlI3 (Control)", "Tl+", 81, "6s2", 1.50, "EXTREME_TOX", 1.60, "Electronic Pb twin but hyper-toxic"),
]


def main() -> None:
    rows = []
    for formula, ion, z, shell, rad, tox, eg, status in CANDIDATES:
        r_rel = 1.0 + (z / Z0_M2) ** 2
        rel_boost_pct = 100.0 * (r_rel - 1.0)
        pb_match_pct = 100.0 * (1.0 - abs(r_rel - R_REL_PB) / (R_REL_PB - 1.0))
        # Shockley-Queisser ideal single-junction window: 1.3 - 1.8 eV
        eg_pen = abs(eg - 1.55)
        ox_stable = r_rel >= 1.25
        # Composite score for non-toxic solar absorber (0 if toxic)
        score = 0.0 if "TOX" in tox else round((pb_match_pct / 100.0) - 0.55 * eg_pen, 3)

        rows.append(
            {
                "formula": formula,
                "active_ion": ion,
                "Z_eff": z,
                "shell": shell,
                "R_rel_m2": round(r_rel, 4),
                "rel_boost_pct": round(rel_boost_pct, 1),
                "Pb2_inert_pair_match_pct": round(pb_match_pct, 1),
                "oxidation_resistant": ox_stable,
                "bandgap_eV": eg,
                "toxicity": tox,
                "solar_score": score,
                "notes": status,
            }
        )

    with OUT_CSV.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    safe_ranked = sorted([r for r in rows if "TOX" not in r["toxicity"]], key=lambda r: r["solar_score"], reverse=True)

    lines = [
        "# C-02: Lead-Free Solar Perovskite `6s²` Inert-Pair Stability Report",
        "",
        f"Uses locked **Law 2 `m = 2` Potential Funnel** (`Z_0(2) = {Z0_M2:.2f}`, `3.69%` blind OOS RMS in `N-05b`).",
        f"- **Pb²⁺ (`Z = 82`) benchmark:** `R_rel = {R_REL_PB:.4f}` (`+37.6%` relativistic `6s²` stabilization).",
        f"- **Why `Sn²⁺` (`Z = 50`) fails in air:** `R_rel = 1.1398` (`+14.0%`, **2.7× weaker** than `Pb²⁺`) — below the `R_rel ≥ 1.25` air-oxidation stability threshold.",
        f"- **Why `Bi³⁺` (`Z = 83`) is the unique non-toxic electronic twin:** `R_rel = 1.3853` (`+38.5%`, **97.5% match to `Pb²⁺`**)!",
        "",
        "## Ranked Lead-Free Solar Absorber Candidates",
        "",
        "| Rank | Formula | Ion | `Z` | `R_rel(m=2)` | `Pb²⁺` Match | Air-Stable? | `E_g` (eV) | Score |",
        "| :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |",
    ]
    for i, r in enumerate(safe_ranked, 1):
        lines.append(
            f"| {i} | **`{r['formula']}`** | {r['active_ion']} | {r['Z_eff']} | `{r['R_rel_m2']:.4f}` | "
            f"{r['Pb2_inert_pair_match_pct']:.1f}% | {'YES' if r['oxidation_resistant'] else 'NO'} | {r['bandgap_eV']:.2f} | **{r['solar_score']:.3f}** |"
        )

    lines += [
        "",
        "## Falsifiable Prediction",
        "Any `5s²`-only perovskite (`Sn²⁺`, `Sb³⁺`, `Te⁴⁺`, `R_rel ≈ 1.14–1.15`) will remain intrinsically vulnerable to oxidative defect formation unless alloyed with `Bi³⁺` (`Z = 83`, `R_rel = 1.385`) to push effective `R_rel ≥ 1.25`. Top non-toxic targets for direct-gap tuning: **`Cs2NaBiI6`**, **`Cs2AgBiI6`**, and **`AgBiI4` (Rudorffite)**.",
    ]
    OUT_MD.write_text("\n".join(lines) + "\n", encoding="utf-8")

    print(f"=== C-02 LEAD-FREE PEROVSKITE SCREENER COMPLETE ({len(rows)} materials) ===")
    print(f"CSV   : {OUT_CSV}")
    print(f"Report: {OUT_MD}\n")
    print("Top 5 safe candidates:", [(r["formula"], r["R_rel_m2"], r["bandgap_eV"], r["solar_score"]) for r in safe_ranked[:5]])


if __name__ == "__main__":
    main()
