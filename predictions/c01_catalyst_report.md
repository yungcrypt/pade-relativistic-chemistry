# C-01: Green Hydrogen (ORR) & CO₂RR Bimetallic Catalyst Screening Report

Generated using the locked **N-04b Geometry-Universal `(CN, h_d, (Zα)²)` Sabatier Law** (`A_rel(111) = +1.739 eV`, `B_step = -46.801 eV`, `ΔBIC = +14.41` on unseen SUNCAT RPBE data).

## Top 8 CO₂RR Selective Decoupling Targets (Step-Immune `*OH/*CO` Breaking)

| Rank | Alloy | Family | `h_d` | Strain | `(111)` Decouple | `(100)` Decouple | `(211)` Decouple | Edge Ret. | Score |
| :---: | :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 1 | **`Pt3Au`** | 5d-5d Pt3Au | 0.07 | 3.85% | `+0.494 eV` | `+0.384 eV` | `+0.273 eV` | 0.55 | **0.356** |
| 2 | **`Ag-Au`** | 4d-5d iso-geometric | 0.00 | 0.17% | `+0.319 eV` | `+0.319 eV` | `+0.319 eV` | 1.00 | **0.319** |
| 3 | **`Ir-Au`** | 5d-5d IrAu | 0.10 | 6.04% | `+0.491 eV` | `+0.344 eV` | `+0.197 eV` | 0.40 | **0.284** |
| 4 | **`Pt-Bi`** | 5d-6p PtBi intermetallic | 0.05 | 14.69% | `+0.528 eV` | `+0.449 eV` | `+0.370 eV` | 0.70 | **0.259** |
| 5 | **`Pd-Au`** | 4d-5d Pt-free PdAu | 0.05 | 4.69% | `+0.314 eV` | `+0.267 eV` | `+0.220 eV` | 0.70 | **0.227** |
| 6 | **`Ag-Bi`** | 4d-6p Pt-free AgBi | 0.00 | 10.68% | `+0.349 eV` | `+0.349 eV` | `+0.349 eV` | 1.00 | **0.218** |
| 7 | **`Pd-Pt`** | 4d-5d iso-geometric | 0.10 | 0.84% | `+0.307 eV` | `+0.215 eV` | `+0.123 eV` | 0.40 | **0.215** |
| 8 | **`Pt3Bi`** | 5d-6p Pt3Bi intermetallic | 0.07 | 14.69% | `+0.509 eV` | `+0.395 eV` | `+0.281 eV` | 0.55 | **0.205** |

## Top 8 Green Hydrogen (ORR) Volcano Apex Targets (`ΔE_OH* ≈ +0.10 eV` vs. `Pt(111)`)

| Rank | Alloy | Family | Pt Load | Est. `*OH` vs Pt | Apex Err | `(111)` Dec. | `(211)` Dec. | Edge Ret. |
| :---: | :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| 1 | **`Ag3Bi`** | 4d-6p Pt-free Ag3Bi | 0% | `+0.050 eV` | `0.050 eV` | `+0.240` | `+0.240` | 1.00 |
| 2 | **`Ag-Bi`** | 4d-6p Pt-free AgBi | 0% | `+0.150 eV` | `0.050 eV` | `+0.349` | `+0.349` | 1.00 |
| 3 | **`Pt3Au`** | 5d-5d Pt3Au | 75% | `+0.100 eV` | `0.000 eV` | `+0.494` | `+0.273` | 0.55 |
| 4 | **`Ag-Au`** | 4d-5d iso-geometric | 0% | `+0.175 eV` | `0.075 eV` | `+0.319` | `+0.319` | 1.00 |
| 5 | **`Pt3Bi`** | 5d-6p Pt3Bi intermetallic | 75% | `+0.087 eV` | `0.013 eV` | `+0.509` | `+0.281` | 0.55 |
| 6 | **`Pd-Au`** | 4d-5d Pt-free PdAu | 0% | `+0.050 eV` | `0.050 eV` | `+0.314` | `+0.220` | 0.70 |
| 7 | **`Pt-Bi`** | 5d-6p PtBi intermetallic | 50% | `+0.175 eV` | `0.075 eV` | `+0.528` | `+0.370` | 0.70 |
| 8 | **`Pd-Bi`** | 4d-6p Pt-free PdBi | 0% | `+0.025 eV` | `0.075 eV` | `+0.344` | `+0.241` | 0.70 |

## Falsifiable Lab Protocol
1. **Zero-Strain Benchmark (`Ag-Au`):** Cyclic voltammetry CO-stripping + `*OH` onset on ordered `Ag-Au(111)` and stepped `Ag-Au(211)` — predicts `~+0.35 eV` selective decoupling **invariant across both facets** (`edge_retention = 1.00`).
2. **Pt-Free ORR Apex (`Pd-Au`, `Pd3Au`, `Pd3Bi`):** Predicts `Pd-Au` (`0% Pt`) hits `+0.05 eV` vs. `Pt(111)` with `0.70` edge retention and `4.7%` strain.
3. **Step-Quenching Control (`Rh-Ir` vs. `Ag-Au`):** Comparing `2–3 nm` stepped nanoparticles against flat `(111)` single crystals must show sharp decoupling loss in `Rh-Ir` (`edge_retention = -0.20`) and **zero loss** in `Ag-Au` (`1.00`).
