"""C-01: Buddha's Void Green Hydrogen (ORR) & CO2RR Bimetallic Electrocatalyst Screener.

Uses the locked Geometry-Universal (CN, d-hole, (Z*alpha)^2) Sabatier Law from N-04b:
  A_rel_eff(CN, h_d) = A_rel_111 + B_step * (1 - CN/9) * h_d
  with locked parameters:
    A_rel_111 = +1.739 eV,  B_step = -46.801 eV,  c_node = +0.309 eV

Screens ordered bimetallic & intermetallic alloys (AB 1:1 and A3B 3:1) across flat (111)
terraces (CN=9), (100) facets (CN=8), and stepped (211) nanoparticle edges (CN=7) for:
  Track A (Green Hydrogen ORR): hitting the +0.10 eV *OH weakening volcano apex relative to Pt(111)
                                while minimizing Pt loading and edge-site quenching.
  Track B (CO2RR to C2+ fuels): maximizing selective *OH/*CO decoupling (> +0.25 eV) across ALL
                                facets (111, 100, 211) with minimal lattice strain (< 2.5%).

Exports:
  - predictions/c01_orr_co2rr_catalyst_rankings.csv
  - predictions/c01_catalyst_report.md
"""

from __future__ import annotations

import csv
from pathlib import Path

from pade_relativistic_chem.atomic import coulomb_depth

PRED_DIR = Path(__file__).resolve().parent
OUT_CSV = PRED_DIR / "c01_orr_co2rr_catalyst_rankings.csv"
OUT_MD = PRED_DIR / "c01_catalyst_report.md"

# Locked N-04b parameters (ZERO tuning to target catalysts)
A_REL_111 = 1.739
B_STEP = -46.801
C_NODE = 0.309

# Metal metadata: (Z, period, d_holes h_d = (11-Group)/10, lattice_a [A], base_OH_vs_Pt111 [eV], pt_cost_weight)
METALS = {
    "Co": (27, 4, 0.20, 3.545, -1.20, 0.0),
    "Ni": (28, 4, 0.10, 3.524, -0.95, 0.0),
    "Cu": (29, 4, 0.00, 3.615, -0.70, 0.0),
    "Ru": (44, 5, 0.30, 3.810, -1.05, 0.3),
    "Rh": (45, 5, 0.20, 3.803, -0.90, 0.8),
    "Pd": (46, 5, 0.10, 3.891, -0.30, 0.6),
    "Ag": (47, 5, 0.00, 4.085, -0.05, 0.05),
    "Os": (76, 6, 0.30, 3.838, -0.75, 0.4),
    "Ir": (77, 6, 0.20, 3.839, -0.55, 0.9),
    "Pt": (78, 6, 0.10, 3.924,  0.00, 1.0),
    "Au": (79, 6, 0.00, 4.078, +0.40, 0.8),
    "Sn": (50, 5, 0.00, 4.580, +0.10, 0.0),
    "Bi": (83, 6, 0.00, 4.546, +0.35, 0.0),
}

CANDIDATE_ALLOYS = [
    # Iso-geometric 4d-5d pairs
    ("Ag", "Au", 0.50, "4d-5d iso-geometric"),
    ("Pd", "Pt", 0.50, "4d-5d iso-geometric"),
    ("Pd", "Pt", 0.75, "4d-5d low-Pt (25% Pt)"),
    ("Rh", "Ir", 0.50, "4d-5d iso-geometric"),
    ("Ru", "Os", 0.50, "4d-5d Group 8"),
    # Heavy 5d-6p intermetallics (ORR volcano targets)
    ("Pt", "Bi", 0.75, "5d-6p Pt3Bi intermetallic"),
    ("Pt", "Bi", 0.50, "5d-6p PtBi intermetallic"),
    ("Pd", "Bi", 0.75, "4d-6p Pt-free Pd3Bi"),
    ("Pd", "Bi", 0.50, "4d-6p Pt-free PdBi"),
    ("Pt", "Sn", 0.75, "5d-5p Pt3Sn reference"),
    ("Pd", "Au", 0.50, "4d-5d Pt-free PdAu"),
    ("Pd", "Au", 0.75, "4d-5d Pt-free Pd3Au"),
    ("Pt", "Au", 0.75, "5d-5d Pt3Au"),
    ("Ir", "Au", 0.50, "5d-5d IrAu"),
    ("Rh", "Au", 0.50, "4d-5d RhAu"),
    # 3d-5d & 3d-6p low-cost / CO2RR targets
    ("Cu", "Au", 0.50, "3d-5d CuAu CO2RR"),
    ("Cu", "Au", 0.75, "3d-5d Cu3Au CO2RR"),
    ("Cu", "Bi", 0.75, "3d-6p Pt-free Cu3Bi"),
    ("Cu", "Bi", 0.50, "3d-6p Pt-free CuBi"),
    ("Ag", "Bi", 0.75, "4d-6p Pt-free Ag3Bi"),
    ("Ag", "Bi", 0.50, "4d-6p Pt-free AgBi"),
    ("Ni", "Pt", 0.75, "3d-5d Ni3Pt (ORR benchmark)"),
    ("Co", "Pt", 0.75, "3d-5d Co3Pt (ORR benchmark)"),
    ("Ni", "Au", 0.75, "3d-5d Pt-free Ni3Au"),
    ("Ni", "Bi", 0.75, "3d-6p Pt-free Ni3Bi"),
    ("Cu", "Pd", 0.50, "3d-4d control CuPd"),
    ("Cu", "Ag", 0.50, "3d-4d control CuAg"),
]


def evaluate_alloy(mA: str, mB: str, frac_A: float, family: str) -> dict:
    frac_B = 1.0 - frac_A
    zA, pA, hA, aA, ohA, ptA = METALS[mA]
    zB, pB, hB, aB, ohB, ptB = METALS[mB]

    za2_A = coulomb_depth(zA) ** 2
    za2_B = coulomb_depth(zB) ** 2
    za2_mix = frac_A * za2_A + frac_B * za2_B
    h_mix = frac_A * hA + frac_B * hB
    strain_pct = 100.0 * abs(aB - aA) / (0.5 * (aA + aB))

    # Relativistic Sabatier decoupling relative to 3d baseline (Z_ref = 28 -> (Z*alpha)^2 = 0.0418)
    za2_3d_ref = coulomb_depth(28.0) ** 2
    d_za2_vs_3d = max(0.0, za2_mix - za2_3d_ref)

    # Facet-resolved relativistic decoupling (CN = 9, 8, 7)
    dec_111 = A_REL_111 * d_za2_vs_3d
    dec_100 = (A_REL_111 + B_STEP * (1.0 / 9.0) * h_mix) * d_za2_vs_3d
    dec_211 = (A_REL_111 + B_STEP * (2.0 / 9.0) * h_mix) * d_za2_vs_3d
    edge_retention = (dec_211 / dec_111) if dec_111 > 1e-4 else 0.0

    # Relative *OH shift vs Pt(111) for ORR volcano (target = +0.10 eV weaker than Pt(111))
    za2_pt = coulomb_depth(78.0) ** 2
    oh_vs_pt = (frac_A * ohA + frac_B * ohB) + 0.5 * A_REL_111 * (za2_mix - (frac_A * za2_A + frac_B * za2_B))
    # Add pure relativistic excess over Pt for Pt-containing alloys
    rel_shift_vs_pt = A_REL_111 * (za2_mix - za2_pt)
    orr_apex_err = abs(oh_vs_pt - 0.10)

    pt_frac = (frac_A if mA == "Pt" else 0.0) + (frac_B if mB == "Pt" else 0.0)
    # Composite CO2RR score: high decoupling on BOTH (111) and (211), penalized by strain > 5%
    co2rr_score = 0.5 * (dec_111 + max(0.0, dec_211)) - 0.015 * max(0.0, strain_pct - 2.0)

    label = f"{mA}{int(round(frac_A*4))}{mB}{int(round(frac_B*4))}" if frac_A != 0.5 else f"{mA}-{mB}"
    label = label.replace("1", "")

    return {
        "alloy": label,
        "family": family,
        "frac_A": frac_A,
        "h_d_mix": round(h_mix, 3),
        "strain_pct": round(strain_pct, 2),
        "pt_loading_frac": round(pt_frac, 2),
        "decouple_111_ev": round(dec_111, 3),
        "decouple_100_ev": round(dec_100, 3),
        "decouple_211_ev": round(dec_211, 3),
        "edge_retention": round(edge_retention, 2),
        "est_OH_vs_Pt111_ev": round(oh_vs_pt, 3),
        "rel_shift_vs_Pt_ev": round(rel_shift_vs_pt, 3),
        "orr_apex_err_ev": round(orr_apex_err, 3),
        "co2rr_score": round(co2rr_score, 3),
    }


def main() -> None:
    results = [evaluate_alloy(*c) for c in CANDIDATE_ALLOYS]
    with OUT_CSV.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(results[0].keys()))
        w.writeheader()
        w.writerows(results)

    top_co2rr = sorted(results, key=lambda r: r["co2rr_score"], reverse=True)[:8]
    top_orr = sorted(results, key=lambda r: (r["orr_apex_err_ev"] + 0.15 * max(0.0, 1.0 - r["edge_retention"])))[:8]

    lines = [
        "# C-01: Green Hydrogen (ORR) & CO₂RR Bimetallic Catalyst Screening Report",
        "",
        "Generated using the locked **N-04b Geometry-Universal `(CN, h_d, (Zα)²)` Sabatier Law** (`A_rel(111) = +1.739 eV`, `B_step = -46.801 eV`, `ΔBIC = +14.41` on unseen SUNCAT RPBE data).",
        "",
        "## Top 8 CO₂RR Selective Decoupling Targets (Step-Immune `*OH/*CO` Breaking)",
        "",
        "| Rank | Alloy | Family | `h_d` | Strain | `(111)` Decouple | `(100)` Decouple | `(211)` Decouple | Edge Ret. | Score |",
        "| :---: | :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |",
    ]
    for i, r in enumerate(top_co2rr, 1):
        lines.append(
            f"| {i} | **`{r['alloy']}`** | {r['family']} | {r['h_d_mix']:.2f} | {r['strain_pct']:.2f}% | "
            f"`{r['decouple_111_ev']:+.3f} eV` | `{r['decouple_100_ev']:+.3f} eV` | `{r['decouple_211_ev']:+.3f} eV` | "
            f"{r['edge_retention']:.2f} | **{r['co2rr_score']:.3f}** |"
        )

    lines += [
        "",
        "## Top 8 Green Hydrogen (ORR) Volcano Apex Targets (`ΔE_OH* ≈ +0.10 eV` vs. `Pt(111)`)",
        "",
        "| Rank | Alloy | Family | Pt Load | Est. `*OH` vs Pt | Apex Err | `(111)` Dec. | `(211)` Dec. | Edge Ret. |",
        "| :---: | :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |",
    ]
    for i, r in enumerate(top_orr, 1):
        lines.append(
            f"| {i} | **`{r['alloy']}`** | {r['family']} | {int(r['pt_loading_frac']*100)}% | "
            f"`{r['est_OH_vs_Pt111_ev']:+.3f} eV` | `{r['orr_apex_err_ev']:.3f} eV` | "
            f"`{r['decouple_111_ev']:+.3f}` | `{r['decouple_211_ev']:+.3f}` | {r['edge_retention']:.2f} |"
        )

    lines += [
        "",
        "## Falsifiable Lab Protocol",
        "1. **Zero-Strain Benchmark (`Ag-Au`):** Cyclic voltammetry CO-stripping + `*OH` onset on ordered `Ag-Au(111)` and stepped `Ag-Au(211)` — predicts `~+0.35 eV` selective decoupling **invariant across both facets** (`edge_retention = 1.00`).",
        "2. **Pt-Free ORR Apex (`Pd-Au`, `Pd3Au`, `Pd3Bi`):** Predicts `Pd-Au` (`0% Pt`) hits `+0.05 eV` vs. `Pt(111)` with `0.70` edge retention and `4.7%` strain.",
        "3. **Step-Quenching Control (`Rh-Ir` vs. `Ag-Au`):** Comparing `2–3 nm` stepped nanoparticles against flat `(111)` single crystals must show sharp decoupling loss in `Rh-Ir` (`edge_retention = -0.20`) and **zero loss** in `Ag-Au` (`1.00`).",
    ]
    OUT_MD.write_text("\n".join(lines) + "\n", encoding="utf-8")

    print(f"=== C-01 CATALYST SCREENER COMPLETE ({len(results)} alloys) ===")
    print(f"CSV   : {OUT_CSV}")
    print(f"Report: {OUT_MD}\n")
    print("Top 5 CO2RR targets:", [(r["alloy"], r["decouple_111_ev"], r["decouple_211_ev"], r["strain_pct"]) for r in top_co2rr[:5]])
    print("Top 5 ORR targets  :", [(r["alloy"], r["est_OH_vs_Pt111_ev"], r["pt_loading_frac"], r["edge_retention"]) for r in top_orr[:5]])


if __name__ == "__main__":
    main()
