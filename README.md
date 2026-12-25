# Padé [0/2] Relativistic Chemistry & Geometry-Universal Electrocatalysis (Paper II)

**Author:** Peyton Randolph Barrett (`p@eftc.us`)  
**Paper:** [*A Zero-Parameter Padé [0/2] Relativistic Scaling Hierarchy Across Z = 1–172 and a Geometry-Universal Coordination–d-Hole Sabatier Law for Bimetallic Electrocatalysis*](paper/Paper2_Pade_Relativistic_Chemistry_and_Catalysis.pdf)

Pure Python 3 standard-library reproducibility archive (zero external pip dependencies required) covering the strict zero-parameter Dirac Padé $[0/2]$ hierarchy ($Z_0(m) = 193.80/\sqrt{m}$), Laws 1–4b, Parr–Pearson chemical hardness ($m=1$), 12-target full-periodic-table blind superheavy ionization, the continuous staircase vs. $Z=86.5$ mirror-equator head-to-head audit, generalized $j_-$ subshell closure, the 20-surface SUNCAT RPBE geometry-universal Sabatier law with LOSO/LOMO CV and bootstrap, the 10-alloy Miedema mixing-enthalpy boundary audit, and applied materials screeners (`C-01`–`C-03`).

## Headline Results
- **Zero-Parameter Dirac Padé [0/2] Hierarchy:** Matching $\gamma^m = (1 - x^2)^{m/2}$ to $[1 + (x/x_0)^2]^{-1}$ derives $Z_0(m) = 193.80 / \sqrt{m}$ with zero free relativistic parameters. Locking strict $p = 2.0$ and pure Dirac $Z_0(m)$ *improves* blind Period-7 generalization across Laws 1–4b (Law 1 hydride OOS RMS drops to **`1.96%`**, LOGO CV **`2.06%`** vs. `16.58%` classical), hits Gold's $m = 6$ aurophilicity peak at $Z_0 = 79.1$ (`+0.1%`), and cuts blind **Parr–Pearson chemical hardness ($2\eta = I_1 - \mathrm{EA}$, $m = 1$)** error more than twofold (`12.99% -> 5.38%` RMS) while halving Gold's blind EA error (`-40.9% -> -18.4%`).
- **12-Target Full-Periodic-Table Blind Superheavy Ionization (`N-05c`, 0 Free Rel. Params):** Pure Dirac $Z_0(2) = 1/\alpha = 137.04$ paired with Dirac $j$-branch polarity ($s_g = +1$ for $ns_{1/2}, np_{1/2}$; $s_g = -1$ for $np_{3/2}$) achieves **`3.48%` blind OOS RMS** across all 10 groups (`E119, E120, Rg, Cn, Nh, Fl, Mc, Lv, Ts, Og`) vs. `15.29%` classical (`4.4x` win; unsigned `+1` fails at `18.95%`). Head-to-head BIC testing beats a discrete $Z = 86.5$ mirror step by **$\Delta\mathrm{BIC} = +25.62$**.
- **Geometry-Universal `(CN, h_d)` Sabatier Law (`N-04b` + Exp 24 CV):** Across 20 unseen SUNCAT-Center RPBE `(111) + (211)` surfaces, coupling $(1 - \mathrm{CN}/9)\,h_d\,(Z\alpha)^2$ achieves **`dBIC = +14.41`**, **LOSO CV `0.2586 eV`** (vs. `0.3889`), **LOMO CV `0.2761 eV`** (vs. `0.4097`, 12 unseen metals), bootstrap $P(B_{\rm step}<0)=96.65\%$, and all VIFs $\le 2.16$ — proving closed-$d^{10}$ **`Ag–Au`** (`0.17%` strain) is **100% facet-universal** (`+0.373 eV` pure contrast; `+0.319 eV` equiatomic alloy).
- **Bulk Alloy Boundary Audit (`Exp 25`):** Across 10 experimental equiatomic FCC alloys (Hultgren), gas-phase Pauling $\chi$ fails (`dBIC = -1.51`, `LOSO = 7.86 kJ/mol`), whereas Miedema's solid-state conjugate interface pair $(\phi^*, n_{\rm ws}^{1/3})$ wins decisively (`RMS = 3.23`, `LOSO = 3.41 kJ/mol`, **`dBIC = +11.20`**), cleanly pruning ad-hoc gas-phase alloy operators.
- **Applied Materials Screeners (`predictions/`):** Quantitative rankings for **27 ORR/CO2RR bimetallics (`C-01`)**, **14 lead-free $\mathrm{Bi^{3+}}$ solar perovskites (`C-02`)**, and **10 $5f/4f$ nuclear separation pairs (`C-03`)**.

## Quick Verification
```bash
# Run all 12 unit & regression tests
./scripts/run.sh --test

# Reproduce key Paper II audits, CV stress-tests, and materials screeners
./scripts/run.sh experiments/23_zero_param_pade_and_mirror_audit.py
./scripts/run.sh experiments/24_alloy_and_catalysis_referee_audit.py
./scripts/run.sh experiments/25_hardness_and_miedema_alloy_audit.py
python3 scripts/generate_paper2_figures.py
./scripts/run.sh predictions/c01_catalyst_screener.py
./scripts/run.sh predictions/c02_leadfree_perovskite_screener.py
./scripts/run.sh predictions/c03_actinide_separation_screener.py
```
