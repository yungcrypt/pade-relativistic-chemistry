# Buddha's Void — Applied Chemistry & Materials Predictions (`predictions/`)

This directory translates the **locked, verified laws of _Emptiness: Buddha’s Void_ (v6.1 / `N-01`–`N-05b`)** into quantitative, falsifiable **materials screening engines** targeting modern-day chemistry challenges.

> **Discipline Rule:** Every script in `predictions/` uses **ONLY locked parameters** already verified in `experiments/` and `tests/` — zero ad-hoc fitting to target materials.

## Predictive Engines

| ID | Challenge | Locked Buddha's Void Law Used | Script | Output Table & Report |
| :--- | :--- | :--- | :--- | :--- |
| **`C-01`** | **Green Hydrogen (ORR) & `CO₂RR` Catalysts** (cutting Pt use & breaking Sabatier scaling across nanoparticles) | Geometry-Universal `(CN, h_d, (Zα)²)` Sabatier Law (`N-04b`, `ΔBIC = +14.41`) | [`c01_catalyst_screener.py`](c01_catalyst_screener.py) | [`c01_orr_co2rr_catalyst_rankings.csv`](c01_orr_co2rr_catalyst_rankings.csv), [`c01_catalyst_report.md`](c01_catalyst_report.md) |
| **`C-02`** | **Lead-Free Solar Perovskites** (`6s²` inert-pair stability & defect tolerance without Pb toxicity) | Universal `m = 2` Potential Funnel (`Z_0 = 133.71`, `N-05b` `3.69%` OOS RMS) | [`c02_leadfree_perovskite_screener.py`](c02_leadfree_perovskite_screener.py) | [`c02_perovskite_6s2_rankings.csv`](c02_perovskite_6s2_rankings.csv), [`c02_perovskite_report.md`](c02_perovskite_report.md) |
| **`C-03`** | **Nuclear Waste (`5f`/`4f`) Separation & Heavy-Metal Capture** (`Pu/Nd`, `Am/Eu`, `Hg/Pb` selectivity) | Law 3 Polarizability (`Z_0 = 109.2`) + Actinide Funnel (`Z_crit = 94.5`) | [`c03_actinide_separation_screener.py`](c03_actinide_separation_screener.py) | [`c03_actinide_lanthanide_rankings.csv`](c03_actinide_lanthanide_rankings.csv), [`c03_actinide_report.md`](c03_actinide_report.md) |

## Reproducing All Predictions
```bash
cd /storage/emulated/10/Documents/code/research
./scripts/run.sh predictions/c01_catalyst_screener.py
./scripts/run.sh predictions/c02_leadfree_perovskite_screener.py
./scripts/run.sh predictions/c03_actinide_separation_screener.py
```
