# C-03: Nuclear Waste (`5f` Actinide vs. `4f` Lanthanide) Soft-Donor Selectivity Report

Uses locked **Law 3 Polarizability (`Z_0(3) = 109.18`)** + **Actinide Funnel / `j_-` Closure (`Z_crit = 94.55`)**.
- **Physical mechanism:** `4f` lanthanides are *primogenic* (`n - l - 1 = 0`, core-like), whereas `5f` actinides are *non-primogenic* (`n - l - 1 = 1`) and cross `Z_crit = 94.55` right at **`Pu (94) / Am (95)`**, maximizing soft S/N-donor covalency contrast.

## Predicted `5f / 4f` Soft-Donor Selectivity Table

| Pair | `Z_An / Z_Ln` | `f^n` (`M³⁺`) | `An` Law-3 | `Ln` Law-3 | Soft-Donor Ratio | Selectivity Idx | Physical Regime |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **`Ac/La`** | 89 / 57 | `f^0` | `1.665` | `1.273` | **`1.714`** | 0.952 | f^0 closed-shell reference |
| **`Th/Ce`** | 90 / 58 | `f^1` | `1.680` | `1.282` | **`1.725`** | 0.959 | f^1 early actinide |
| **`Pa/Pr`** | 91 / 59 | `f^2` | `1.695` | `1.292` | **`1.741`** | 0.967 | f^2 itinerant 5f |
| **`U/Nd`** | 92 / 60 | `f^3` | `1.710` | `1.302` | **`1.779`** | 0.988 | f^3 PUREX target |
| **`Np/Pm`** | 93 / 61 | `f^4` | `1.726` | `1.312` | **`1.881`** | 1.045 | f^4 minor actinide |
| **`Pu/Sm`** | 94 / 62 | `f^5` | `1.741` | `1.323` | **`2.016`** | 1.120 | f^5/f^6 right at Z_crit=94.55 (5f_{5/2}^6 closure) |
| **`Am/Eu`** | 95 / 63 | `f^6` | `1.757` | `1.333` | **`2.029`** | 1.127 | f^6 critical minor-actinide/lanthanide separation |
| **`Cm/Gd`** | 96 / 64 | `f^7` | `1.773` | `1.344` | **`1.919`** | 1.066 | f^7 half-filled shell (hardest An/Ln separation) |
| **`Bk/Tb`** | 97 / 65 | `f^8` | `1.789` | `1.355` | **`1.839`** | 1.022 | f^8 post-half-filled |
| **`Cf/Dy`** | 98 / 66 | `f^9` | `1.806` | `1.365` | **`1.824`** | 1.013 | f^9 heavy actinide |

## Falsifiable Predictions for Spent-Fuel Separation
1. **Maximum `5f/4f` soft-donor selectivity ridge peaks at `Pu/Sm` (`2.016×`) and `Am/Eu` (`2.029×`)**, driven by the `5f_{5/2}^6` closure crossing `Z_crit = 94.55`.
2. **`Cm/Gd` (`f^7`) drops off the ridge** relative to `Am/Eu`, matching the well-known experimental difficulty of `Cm(III)/Am(III)` and `Cm(III)/Gd(III)` separation in SANEX/TALSPEAK workflows.
3. **Ligand Design Rule:** Soft S/N-donor extractants (CyMe4-BTBP, dithiophosphinates) exploit the non-primogenic `5f` radial node + `(Z/94.55)²` expansion, whereas hard O-donors suppress this channel.
