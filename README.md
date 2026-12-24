# Padé [0/2] Relativistic Chemistry & Geometry-Universal Electrocatalysis (Paper II)

**Paper:** [*A Zero-Parameter Padé [0/2] Relativistic Scaling Hierarchy Across Z = 1–172 and a Geometry-Universal Coordination–d-Hole Sabatier Law for Bimetallic Electrocatalysis*](paper/Paper2_Pade_Relativistic_Chemistry_and_Catalysis.md)

Pure Python 3 standard-library reproducibility archive (zero external pip dependencies required) covering Laws 1–4b, 6-target blind superheavy ionization, generalized `j_-` subshell closure, the 20-surface SUNCAT RPBE geometry-universal Sabatier law, and applied materials screeners (`C-01`–`C-03`).

## Headline Results
- **Zero-Parameter Dirac Padé [0/2] Hierarchy:** Matching `gamma^m = (1 - x^2)^(m/2)` to `[1 + (x/x_0)^2]^-1` derives `Z_0(m) = 193.80 / sqrt(m)` (within `2.4%` of empirical `Z_1 = 189.1` and hitting Gold's `m = 6` aurophilicity peak at `Z_0 = 79.1`, `+0.1%`).
- **6-Target Blind Superheavy Ionization (`N-05b`, 0 free rel. params):** Locked `m = 2` (`Z_0 = 133.71`) achieves **`3.69%` blind OOS RMS** vs. `15.34%` classical (`4.2x` win), nailing Period-8 `E119 I_1` to **`+0.14%`** and `Cn I_1` to **`+1.85%`**.
- **Geometry-Universal `(CN, d-Hole)` Sabatier Law (`N-04b`):** Across 20 unseen SUNCAT-Center RPBE `(111) + (211)` surfaces, coupling `(1 - CN/9) * h_d * (Z*alpha)^2` cuts stepped `(211)` RMS in half (`0.3983 -> 0.1888 eV`, **`dBIC = +14.41`** vs. classical) and proves closed-`d^10` **`Ag–Au`** (`0.17%` strain) is **100% facet-universal** (`+0.373 eV` on `(111)`, `(100)`, `(211)`).
- **Applied Materials Screeners (`predictions/`):** Quantitative rankings for **27 ORR/CO2RR bimetallics (`C-01`)**, **14 lead-free Bi^3+ solar perovskites (`C-02`)**, and **10 `5f/4f` nuclear separation pairs (`C-03`)**.

## Quick Verification
```bash
# Run all atomic, Padé [0/2], and benchmark unit tests
./scripts/run.sh --test

# Reproduce key Paper II audits & materials screeners
./scripts/run.sh experiments/21_n05b_channel_counting_e119_e120_rg_cn.py
./scripts/run.sh experiments/22_n04b_cn_dfilling_catalysis.py
./scripts/run.sh predictions/c01_catalyst_screener.py
./scripts/run.sh predictions/c02_leadfree_perovskite_screener.py
./scripts/run.sh predictions/c03_actinide_separation_screener.py
```
