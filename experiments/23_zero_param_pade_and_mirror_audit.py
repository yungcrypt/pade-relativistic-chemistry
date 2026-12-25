"""Experiment 23: Strict Zero-Parameter Pade [0/2] Audit, 12-Target Full-Table
Superheavy Ionization Test (N-05c), and Quantitative Audit of the Z=86.5
Relativistic Mirror Equator Hypothesis.

Audits three major referee & frontier questions with zero external dependencies:
  1. Strict canonical p=2.0 and pure Dirac zero-parameter Z_0(m) = 193.80/sqrt(m)
     across Laws 1-4b + Leave-One-Group-Out (LOGO) cross-validation.
  2. Expanded 12-target blind superheavy ionization test (N-05c) spanning BOTH
     contracting s/p_{1/2} orbitals (s_g=+1: E119, E120, Rg, Cn, Nh, Fl) AND
     spin-orbit expanding p_{3/2} orbitals (s_g=-1: Mc, Lv, Ts, Og) using ZERO
     free relativistic parameters (Z_0(2) = 1/alpha = 137.036 vs. emp 133.71).
  3. Head-to-head BIC & Mirror-Gallery comparison:
     Continuous Pade [0/2] Dimensional Staircase Z_0(m) = 193.80/sqrt(m)
     vs. Discrete Relativistic Equator Step at Z = 86.5 (Theta(Z - 86.5)).
"""

from __future__ import annotations

import csv
import json
import math
from datetime import datetime, timezone
from pathlib import Path

from pade_relativistic_chem.atomic import coulomb_depth, law4b_spin_orbit_weight
from pade_relativistic_chem.constants import ALPHA_INV, Z1_UNIVERSAL

WORKSPACE_ROOT = Path(__file__).resolve().parents[1]
REPRO_DIR = WORKSPACE_ROOT / "data" / "reproducibility"
BENCH_DIR = WORKSPACE_ROOT / "data" / "benchmarks"
RESULTS_DIR = WORKSPACE_ROOT / "results"
RUN_INDEX_PATH = RESULTS_DIR / "RUN_INDEX.md"

Z1_DIRAC = math.sqrt(2.0) * ALPHA_INV  # 193.79816... (strict zero-parameter Dirac Pade [0/2])
X1_DIRAC = math.sqrt(2.0)              # 1.41421356...


def solve_linear(a: list[list[float]], b: list[float]) -> list[float]:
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


def ols(X: list[list[float]], y: list[float]) -> list[float]:
    p = len(X[0])
    xtx = [[0.0] * p for _ in range(p)]
    xty = [0.0] * p
    for row, yi in zip(X, y):
        for i in range(p):
            xty[i] += row[i] * yi
            for j in range(p):
                xtx[i][j] += row[i] * row[j]
    return solve_linear(xtx, xty)


def predict(X: list[list[float]], beta: list[float]) -> list[float]:
    return [sum(b * x for b, x in zip(beta, row)) for row in X]


def rms_bic(y: list[float], yhat: list[float], k: int) -> tuple[float, float]:
    n = len(y)
    mse = max(sum((a - b) ** 2 for a, b in zip(y, yhat)) / n, 1e-18)
    return math.sqrt(mse), n * math.log(mse) + k * math.log(n)


def fit_power(ns: list[float], ys: list[float]) -> tuple[float, float]:
    xs = [math.log(n) for n in ns]
    lys = [math.log(y) for y in ys]
    mx, my = sum(xs) / len(xs), sum(lys) / len(lys)
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, lys))
    slope = sxy / sxx
    return math.exp(my - slope * mx), -slope


# ==============================================================================
# PART 1: STRICT ZERO-PARAMETER PADE [0/2] (p=2, Z0 = 193.80/sqrt(m)) + LOGO CV
# ==============================================================================
def audit_laws_strict_zero_param() -> dict:
    out = {}

    # --- Law 1: Hydrides (m = 1, s = -1) ---
    with (REPRO_DIR / "atomic_law1_hydrides.csv").open("r", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    groups = ["G1", "G2", "G11", "G12"]
    g_map = {g: i for i, g in enumerate(groups)}
    tr = [r for r in rows if r["split"] == "train"]
    te = [r for r in rows if r["split"] != "train"]

    def X_l1(sub):
        res = []
        for r in sub:
            v = [0.0] * 4
            v[g_map[r["group"]]] = 1.0
            v.append(math.log(float(r["period"]) / 4.0))
            res.append(v)
        return res

    y_tr = [math.log(float(r["r_e_angstrom"])) for r in tr]
    y_te = [math.log(float(r["r_e_angstrom"])) for r in te]
    x_tr = [coulomb_depth(float(r["Z"])) for r in tr]
    x_te = [coulomb_depth(float(r["Z"])) for r in te]
    Xtr, Xte = X_l1(tr), X_l1(te)

    # Classical (k=5)
    c0 = ols(Xtr, y_tr)
    rms0, bic0 = rms_bic(y_tr, predict(Xtr, c0), k=5)
    oos0, _ = rms_bic(y_te, predict(Xte, c0), k=5)

    # Pure Dirac zero-parameter Pade [0/2] (m=1 -> x0=sqrt(2), p=2.0, k=5 -> ZERO extra params!)
    def eval_l1_fixed(x0_val: float, k_params: int):
        y_adj = [y + math.log(1.0 + (x / x0_val) ** 2) for y, x in zip(y_tr, x_tr)]
        cs = ols(Xtr, y_adj)
        p_tr = [p - math.log(1.0 + (x / x0_val) ** 2) for p, x in zip(predict(Xtr, cs), x_tr)]
        p_te = [p - math.log(1.0 + (x / x0_val) ** 2) for p, x in zip(predict(Xte, cs), x_te)]
        r_tr, b_tr = rms_bic(y_tr, p_tr, k=k_params)
        r_te, _ = rms_bic(y_te, p_te, k=k_params)
        preds = {r["molecule"]: round(math.exp(yp), 3) for r, yp in zip(te, p_te)}
        return {"train_rms_pct": round(r_tr * 100, 2), "oos_rms_pct": round(r_te * 100, 2), "bic": round(b_tr, 2), "dBIC_vs_cl": round(bic0 - b_tr, 2), "beta": round(cs[4], 3), "p7": preds}

    # Discrete Z=86.5 step (cannot even trigger in train since max Z_train = 80! Evaluate on P7 via fit on Z>86.5? Train has NO Z>86.5!)
    # Even generously giving a step at Z=86.5 means 0 correction in Periods 2-6, leaving train identical to classical!
    l1_dirac = eval_l1_fixed(X1_DIRAC, k_params=5)
    l1_emp = eval_l1_fixed(Z1_UNIVERSAL / ALPHA_INV, k_params=5)

    # Fit best x0 with p=2.0 strictly locked (k=6)
    best_l, best_x0 = 1e99, 1.4
    for i in range(400):
        x0c = 0.6 + i * 2.0 / 399
        y_adj = [y + math.log(1.0 + (x / x0c) ** 2) for y, x in zip(y_tr, x_tr)]
        cs = ols(Xtr, y_adj)
        p_tr = [p - math.log(1.0 + (x / x0c) ** 2) for p, x in zip(predict(Xtr, cs), x_tr)]
        sse = sum((a - b) ** 2 for a, b in zip(y_tr, p_tr))
        if sse < best_l:
            best_l, best_x0 = sse, x0c
    l1_fit_p2 = eval_l1_fixed(best_x0, k_params=6)
    l1_fit_p2["x0_fit_p2"] = round(best_x0, 3)
    l1_fit_p2["Z0_fit_p2"] = round(best_x0 * ALPHA_INV, 1)

    # LOGO CV for Law 1 (hold out each group's Period-6/7 heavy anchor, train beta on remaining 3 groups, predict held-out group relative to its Period-4 anchor)
    logo_errs_cl, logo_errs_dirac = [], []
    for hold_g in groups:
        sub_tr = [r for r in tr if r["group"] != hold_g]
        g_sub = [g for g in groups if g != hold_g]
        gm = {g: i for i, g in enumerate(g_sub)}
        X_s = []
        for r in sub_tr:
            v = [0.0] * len(g_sub)
            v[gm[r["group"]]] = 1.0
            v.append(math.log(float(r["period"]) / 4.0))
            X_s.append(v)
        ys = [math.log(float(r["r_e_angstrom"])) for r in sub_tr]
        xs = [coulomb_depth(float(r["Z"])) for r in sub_tr]
        b_cl = ols(X_s, ys)[-1]
        ys_adj = [y + math.log(1.0 + (x / X1_DIRAC) ** 2) for y, x in zip(ys, xs)]
        b_di = ols(X_s, ys_adj)[-1]
        # Anchor held-out group at period 4 (K, Ca, Cu, Zn) and predict Period 7
        g_rows = [r for r in rows if r["group"] == hold_g]
        p4 = next(r for r in g_rows if int(r["period"]) == 4)
        p7 = next(r for r in g_rows if int(r["period"]) == 7)
        y4, x4 = math.log(float(p4["r_e_angstrom"])), coulomb_depth(float(p4["Z"]))
        y7, x7 = math.log(float(p7["r_e_angstrom"])), coulomb_depth(float(p7["Z"]))
        pred_cl = y4 + b_cl * math.log(7.0 / 4.0)
        pred_di = y4 + math.log(1.0 + (x4 / X1_DIRAC) ** 2) + b_di * math.log(7.0 / 4.0) - math.log(1.0 + (x7 / X1_DIRAC) ** 2)
        logo_errs_cl.append((pred_cl - y7) * 100.0)
        logo_errs_dirac.append((pred_di - y7) * 100.0)

    out["law1_hydrides_m1"] = {
        "classical": {"train_rms_pct": round(rms0 * 100, 2), "oos_rms_pct": round(oos0 * 100, 2), "bic": round(bic0, 2)},
        "dirac_zero_param_Z193_8": l1_dirac,
        "emp_Z189_1_p2": l1_emp,
        "fitted_p2_locked": l1_fit_p2,
        "logo_p7_rms_pct": {
            "classical": round(math.sqrt(sum(e * e for e in logo_errs_cl) / len(logo_errs_cl)), 2),
            "dirac_zero_param": round(math.sqrt(sum(e * e for e in logo_errs_dirac) / len(logo_errs_dirac)), 2),
        },
    }

    # --- Law 2: Inert-Pair Removal (m = 2, s = +1) ---
    with (REPRO_DIR / "atomic_law2_inert_pair.csv").open("r", encoding="utf-8") as f:
        rows2 = list(csv.DictReader(f))
    g2 = ["G13", "G14", "G15"]
    gm2 = {g: i for i, g in enumerate(g2)}
    tr2 = [r for r in rows2 if r["split"] == "train"]
    te2 = [r for r in rows2 if r["split"] != "train"]

    def X_l2(sub):
        res = []
        for r in sub:
            v = [0.0] * 3
            v[gm2[r["group"]]] = 1.0
            v.append(-math.log(float(r["period"]) / 4.0))
            res.append(v)
        return res

    X2tr, X2te = X_l2(tr2), X_l2(te2)
    y2tr = [math.log(float(r["e_pair_ev"])) for r in tr2]
    y2te = [math.log(float(r["e_pair_ev"])) for r in te2]
    x2tr = [coulomb_depth(float(r["Z"])) for r in tr2]
    x2te = [coulomb_depth(float(r["Z"])) for r in te2]

    c2_0 = ols(X2tr, y2tr)
    r2_0, b2_0 = rms_bic(y2tr, predict(X2tr, c2_0), k=4)
    o2_0, _ = rms_bic(y2te, predict(X2te, c2_0), k=4)

    def eval_l2_fixed(x0_val: float, k_params: int):
        y_adj = [y - math.log(1.0 + (x / x0_val) ** 2) for y, x in zip(y2tr, x2tr)]
        cs = ols(X2tr, y_adj)
        p_tr = [p + math.log(1.0 + (x / x0_val) ** 2) for p, x in zip(predict(X2tr, cs), x2tr)]
        p_te = [p + math.log(1.0 + (x / x0_val) ** 2) for p, x in zip(predict(X2te, cs), x2te)]
        rt, bt = rms_bic(y2tr, p_tr, k=k_params)
        ro, _ = rms_bic(y2te, p_te, k=k_params)
        preds = {r["element"]: round(math.exp(yp), 1) for r, yp in zip(te2, p_te)}
        return {"train_rms_pct": round(rt * 100, 2), "oos_rms_pct": round(ro * 100, 2), "bic": round(bt, 2), "dBIC_vs_cl": round(b2_0 - bt, 2), "p7": preds}

    out["law2_inert_pair_m2"] = {
        "classical": {"train_rms_pct": round(r2_0 * 100, 2), "oos_rms_pct": round(o2_0 * 100, 2), "bic": round(b2_0, 2)},
        "dirac_zero_param_Z137_0": eval_l2_fixed(1.0, k_params=4),
        "emp_Z133_7": eval_l2_fixed((Z1_UNIVERSAL / math.sqrt(2.0)) / ALPHA_INV, k_params=4),
    }

    # --- Law 3: Signed Polarizability (m = 3 vs m = 3.5) ---
    with (REPRO_DIR / "atomic_law3_polarizability.csv").open("r", encoding="utf-8") as f:
        rows3 = list(csv.DictReader(f))
    g3 = ["G11", "G12", "G14", "G17", "G18"]
    gm3 = {g: i for i, g in enumerate(g3)}
    tr3 = [r for r in rows3 if r["split"] == "train"]
    te3 = [r for r in rows3 if r["split"] != "train"]

    def X_l3(sub):
        res = []
        for r in sub:
            v = [0.0] * 5
            v[gm3[r["group"]]] = 1.0
            v.append(math.log(float(r["period"]) / 4.0))
            res.append(v)
        return res

    X3tr, X3te = X_l3(tr3), X_l3(te3)
    y3tr = [math.log(float(r["alpha_d_au"])) for r in tr3]
    y3te = [math.log(float(r["alpha_d_au"])) for r in te3]
    x3tr = [coulomb_depth(float(r["Z"])) for r in tr3]
    x3te = [coulomb_depth(float(r["Z"])) for r in te3]
    s3tr = [float(r["s_g"]) for r in tr3]
    s3te = [float(r["s_g"]) for r in te3]

    c3_0 = ols(X3tr, y3tr)
    r3_0, b3_0 = rms_bic(y3tr, predict(X3tr, c3_0), k=6)
    o3_0, _ = rms_bic(y3te, predict(X3te, c3_0), k=6)

    def eval_l3_fixed(x0_val: float, k_params: int):
        y_adj = [y + s * math.log(1.0 + (x / x0_val) ** 2) for y, s, x in zip(y3tr, s3tr, x3tr)]
        cs = ols(X3tr, y_adj)
        p_tr = [p - s * math.log(1.0 + (x / x0_val) ** 2) for p, s, x in zip(predict(X3tr, cs), s3tr, x3tr)]
        p_te = [p - s * math.log(1.0 + (x / x0_val) ** 2) for p, s, x in zip(predict(X3te, cs), s3te, x3te)]
        rt, bt = rms_bic(y3tr, p_tr, k=k_params)
        ro, _ = rms_bic(y3te, p_te, k=k_params)
        preds = {r["element"]: round(math.exp(yp), 1) for r, yp in zip(te3, p_te)}
        return {"train_rms_pct": round(rt * 100, 2), "oos_rms_pct": round(ro * 100, 2), "bic": round(bt, 2), "dBIC_vs_cl": round(b3_0 - bt, 2), "p7": preds}

    out["law3_polarizability_m3_m35"] = {
        "classical": {"train_rms_pct": round(r3_0 * 100, 2), "oos_rms_pct": round(o3_0 * 100, 2), "bic": round(b3_0, 2)},
        "dirac_zero_param_m3_Z111_9": eval_l3_fixed(math.sqrt(2.0 / 3.0), k_params=6),
        "dirac_zero_param_m35_Z103_6": eval_l3_fixed(math.sqrt(2.0 / 3.5), k_params=6),
    }

    # --- Law 4b: Bulk Cohesive Energy (m = 4) ---
    with (BENCH_DIR / "cohesive_energy_law4b.csv").open("r", encoding="utf-8") as f:
        rows4 = list(csv.DictReader(f))
    g4 = ["12", "13", "14", "15", "18"]
    gm4 = {g: i for i, g in enumerate(g4)}
    tr4 = [r for r in rows4 if r["split"] == "train"]
    te4 = [r for r in rows4 if r["split"] == "oos_p7"]
    mc4 = [r for r in rows4 if r["split"] == "predict_p7"][0]

    def X_l4(sub):
        res = []
        for r in sub:
            v = [0.0] * 5
            v[gm4[r["group"]]] = 1.0
            v.append(-float(r["s_g"]) * math.log(float(r["period"]) / 4.0))
            res.append(v)
        return res

    X4tr, X4te, X4mc = X_l4(tr4), X_l4(te4), X_l4([mc4])
    y4tr = [math.log(float(r["e_coh_ev"])) for r in tr4]
    y4te = [math.log(float(r["e_coh_ev"])) for r in te4]

    c4_0 = ols(X4tr, y4tr)
    r4_0, b4_0 = rms_bic(y4tr, predict(X4tr, c4_0), k=6)
    o4_0, _ = rms_bic(y4te, predict(X4te, c4_0), k=6)

    def eval_l4_fixed(x0_val: float, x_crit_val: float, x_so_val: float, k_params: int):
        def corr(r):
            x = coulomb_depth(float(r["Z"]))
            sg = float(r["s_g"])
            term1 = -sg * math.log(1.0 + (x / x0_val) ** 2)
            w = law4b_spin_orbit_weight(int(r["group"]))
            term2 = -math.log(1.0 + w * (x / x_so_val) ** 4) if (x >= x_crit_val and w > 0) else 0.0
            return term1 + term2

        y_adj = [y - corr(r) for y, r in zip(y4tr, tr4)]
        cs = ols(X4tr, y_adj)
        p_tr = [p + corr(r) for p, r in zip(predict(X4tr, cs), tr4)]
        p_te = [p + corr(r) for p, r in zip(predict(X4te, cs), te4)]
        p_mc = predict(X4mc, cs)[0] + corr(mc4)
        rt, bt = rms_bic(y4tr, p_tr, k=k_params)
        ro, _ = rms_bic(y4te, p_te, k=k_params)
        preds = {r["element"]: round(math.exp(yp), 2) for r, yp in zip(te4, p_te)}
        preds["Mc_pred"] = round(math.exp(p_mc), 2)
        return {"train_rms_pct": round(rt * 100, 2), "oos_rms_pct": round(ro * 100, 2), "bic": round(bt, 2), "dBIC_vs_cl": round(b4_0 - bt, 2), "p7": preds}

    out["law4b_cohesion_m4"] = {
        "classical": {"train_rms_pct": round(r4_0 * 100, 2), "oos_rms_pct": round(o4_0 * 100, 2), "bic": round(b4_0, 2)},
        "dirac_zero_param_Z96_9": eval_l4_fixed(math.sqrt(2.0 / 4.0), math.sqrt(2.0 / 4.0), math.sqrt(2.0 / 3.5), k_params=6),
        "emp_Z94_6": eval_l4_fixed(0.690, 0.690, 0.754, k_params=6),
    }

    return out


# ==============================================================================
# PART 2: EXPANDED 12-TARGET FULL-TABLE BLIND SUPERHEAVY IONIZATION TEST (N-05c)
# ==============================================================================
# All Period 4-6 training values from NIST ASD (experimental).
# All Period 7/8 blind targets from 4-component DCB FS-CCSD(T)/FS-CCSDT+QED:
#   E119 (Saetgaraev+25 / Borschevsky+13), E120 (Borschevsky+13),
#   Rg, Cn, Nh, Fl (Eliav+95, Kaygorodov+22),
#   Mc, Lv, Ts (Borschevsky+15), Og (Nash 05 / Eliav / Kaygorodov).
# Dirac j-branch polarity s_g:
#   +1 for ns_{1/2} and np_{1/2} (Groups 1, 2, 11, 12, 13, 14) -> contraction stabilizes I_1
#   -1 for np_{3/2} (Groups 15, 16, 17, 18)                    -> SO expansion destabilizes I_1
FULL_IONIZATION_12 = [
    # Original 6 s / d10-s targets (s_g = +1)
    {"id": "G1_I1_E119", "block": "s/p12", "s_g": +1, "train": [("K", 19, 4, 4.34066), ("Rb", 37, 5, 4.17713), ("Cs", 55, 6, 3.89390), ("Fr", 87, 7, 4.07274)], "blind": ("E119", 119, 8, 4.783)},
    {"id": "G2_I1_E120", "block": "s/p12", "s_g": +1, "train": [("Ca", 20, 4, 6.11316), ("Sr", 38, 5, 5.69487), ("Ba", 56, 6, 5.21170), ("Ra", 88, 7, 5.27842)], "blind": ("E120", 120, 8, 5.851)},
    {"id": "G2_I2_E120", "block": "s/p12", "s_g": +1, "train": [("Ca", 20, 4, 11.87172), ("Sr", 38, 5, 11.03010), ("Ba", 56, 6, 10.00383), ("Ra", 88, 7, 10.14715)], "blind": ("E120", 120, 8, 11.137)},
    {"id": "G11_I1_Rg",  "block": "s/p12", "s_g": +1, "train": [("Cu", 29, 4, 7.72638), ("Ag", 47, 5, 7.57623), ("Au", 79, 6, 9.22555)], "blind": ("Rg", 111, 7, 10.600)},
    {"id": "G12_I1_Cn",  "block": "s/p12", "s_g": +1, "train": [("Zn", 30, 4, 9.39420), ("Cd", 48, 5, 8.99382), ("Hg", 80, 6, 10.43750)], "blind": ("Cn", 112, 7, 11.970)},
    {"id": "G12_I2_Cn",  "block": "s/p12", "s_g": +1, "train": [("Zn", 30, 4, 17.96440), ("Cd", 48, 5, 16.90830), ("Hg", 80, 6, 18.75600)], "blind": ("Cn", 112, 7, 22.490)},
    # NEW 6 p-block targets (7p_{1/2}: s_g = +1; 7p_{3/2}: s_g = -1)
    {"id": "G13_I1_Nh",  "block": "7p12",  "s_g": +1, "train": [("Ga", 31, 4, 5.99930), ("In", 49, 5, 5.78636), ("Tl", 81, 6, 6.10829)], "blind": ("Nh", 113, 7, 7.306)},
    {"id": "G14_I1_Fl",  "block": "7p12",  "s_g": +1, "train": [("Ge", 32, 4, 7.89944), ("Sn", 50, 5, 7.34392), ("Pb", 82, 6, 7.41668)], "blind": ("Fl", 114, 7, 8.539)},
    {"id": "G15_I1_Mc",  "block": "7p32",  "s_g": -1, "train": [("As", 33, 4, 9.78860), ("Sb", 51, 5, 8.60839), ("Bi", 83, 6, 7.28552)], "blind": ("Mc", 115, 7, 5.580)},
    {"id": "G16_I1_Lv",  "block": "7p32",  "s_g": -1, "train": [("Se", 34, 4, 9.75239), ("Te", 52, 5, 9.00960), ("Po", 84, 6, 8.41400)], "blind": ("Lv", 116, 7, 6.850)},
    {"id": "G17_I1_Ts",  "block": "7p32",  "s_g": -1, "train": [("Br", 35, 4, 11.81381), ("I", 53, 5, 10.45126), ("At", 85, 6, 9.31751)], "blind": ("Ts", 117, 7, 7.634)},
    {"id": "G18_I1_Og",  "block": "7p32",  "s_g": -1, "train": [("Kr", 36, 4, 13.99961), ("Xe", 54, 5, 12.12984), ("Rn", 86, 6, 10.74850)], "blind": ("Og", 118, 7, 8.914)},
]


def audit_12_target_superheavy_ionization() -> dict:
    z0_dirac_m2 = ALPHA_INV                    # 137.036 (exact zero-parameter Dirac Pade m=2)
    z0_emp_m2 = Z1_UNIVERSAL / math.sqrt(2.0)  # 133.714 (empirical Z_1/sqrt(2))

    def eval_series(s: dict, z0: float | None, use_sign: bool = True) -> tuple[float, float]:
        tr, bl = s["train"], s["blind"]
        ns = [float(t[2]) for t in tr]
        zs = [float(t[1]) for t in tr]
        ys = [float(t[3]) for t in tr]
        sg = s["s_g"] if use_sign else +1
        if z0 is None:
            e0, beta = fit_power(ns, ys)
            pred = e0 * (bl[2] ** (-beta))
        else:
            y_de = [y / ((1.0 + (z / z0) ** 2) ** sg) for y, z in zip(ys, zs)]
            e0, beta = fit_power(ns, y_de)
            pred = e0 * (bl[2] ** (-beta)) * ((1.0 + (bl[1] / z0) ** 2) ** sg)
        return pred, 100.0 * (pred - bl[3]) / bl[3]

    rows = []
    for s in FULL_IONIZATION_12:
        p_cl, e_cl = eval_series(s, None)
        p_un, e_un = eval_series(s, z0_dirac_m2, use_sign=False)
        p_di, e_di = eval_series(s, z0_dirac_m2, use_sign=True)
        p_em, e_em = eval_series(s, z0_emp_m2, use_sign=True)
        rows.append({
            "id": s["id"],
            "block": s["block"],
            "s_g": s["s_g"],
            "Z": s["blind"][1],
            "qed_ev": s["blind"][3],
            "classical_ev": round(p_cl, 3),
            "classical_err_pct": round(e_cl, 2),
            "unsigned_dirac_err_pct": round(e_un, 2),
            "signed_dirac_137_ev": round(p_di, 3),
            "signed_dirac_137_err_pct": round(e_di, 2),
            "signed_emp_133_ev": round(p_em, 3),
            "signed_emp_133_err_pct": round(e_em, 2),
        })

    def rms(vals):
        return round(math.sqrt(sum(v * v for v in vals) / len(vals)), 2)

    p_block = [r for r in rows if r["block"] in ("7p12", "7p32")]
    s_block = [r for r in rows if r["block"] == "s/p12"]

    return {
        "Z0_dirac_m2": round(z0_dirac_m2, 3),
        "Z0_emp_m2": round(z0_emp_m2, 3),
        "summary": {
            "all12_classical_rms_pct": rms([r["classical_err_pct"] for r in rows]),
            "all12_unsigned_dirac_rms_pct": rms([r["unsigned_dirac_err_pct"] for r in rows]),
            "all12_signed_dirac_137_rms_pct": rms([r["signed_dirac_137_err_pct"] for r in rows]),
            "all12_signed_emp_133_rms_pct": rms([r["signed_emp_133_err_pct"] for r in rows]),
            "orig6_signed_dirac_137_rms_pct": rms([r["signed_dirac_137_err_pct"] for r in s_block]),
            "orig6_signed_emp_133_rms_pct": rms([r["signed_emp_133_err_pct"] for r in s_block]),
            "new6_7p_classical_rms_pct": rms([r["classical_err_pct"] for r in p_block]),
            "new6_7p_signed_dirac_137_rms_pct": rms([r["signed_dirac_137_err_pct"] for r in p_block]),
            "new6_7p_signed_emp_133_rms_pct": rms([r["signed_emp_133_err_pct"] for r in p_block]),
        },
        "series": rows,
    }


# ==============================================================================
# PART 3: Z = 86.5 RELATIVISTIC EQUATOR STEP-MIRROR vs. PADE [0/2] STAIRCASE
# ==============================================================================
def audit_z86_5_mirror_hypothesis() -> dict:
    """Test whether relativistic inversion turns on as a single step at Z = 86.5
    (Logvinovich IT3 Relativistic Equator) OR continuously across the Dirac Pade [0/2]
    dimensional staircase Z_0(m) = 193.80 / sqrt(m) WITH Period-6 onset below Z=86.5.
    """
    # Test 1: Pre-equator Period-6 anomalies (Z <= 86) where Theta(Z - 86.5) == 0 identically!
    # Measure exact Period-6 deviation from classical Period 4->5 power law on experimental NIST data:
    pre_equator_checks = []
    # (a) Au I1 (Z=79): Cu(4)=7.726, Ag(5)=7.576 -> classical Au(6)=7.456 vs NIST 9.226 (+23.7% ABOVE classical BELOW Z=86.5!)
    # (b) Hg I1 (Z=80): Zn(4)=9.394, Cd(5)=8.994 -> classical Hg(6)=8.680 vs NIST 10.438 (+20.3% ABOVE classical BELOW Z=86.5!)
    # (c) Au alpha_D (Z=79): Cu=46.5, Ag=55.0 -> classical Au=63.1 vs exp 36.0 (-43.0% BELOW classical BELOW Z=86.5!)
    # (d) Hg E_coh (Z=80): Zn=1.35, Cd=1.16 -> classical Hg=1.02 vs exp 0.67 (-34.5% BELOW classical -> LIQUID BELOW Z=86.5!)
    # (e) AuH r_e (Z=79): CuH=1.4626, AgH=1.6179 -> classical AuH=1.757 vs exp 1.5239 (-13.3% BELOW classical BELOW Z=86.5!)
    cases = [
        ("Au I1 (Z=79, m=2, s=+1)", 79, 2, +1, (4, 29, 7.72638), (5, 47, 7.57623), 9.22555),
        ("Hg I1 (Z=80, m=2, s=+1)", 80, 2, +1, (4, 30, 9.39420), (5, 48, 8.99382), 10.43750),
        ("Tl I1 (Z=81, m=2, s=+1)", 81, 2, +1, (4, 31, 5.99930), (5, 49, 5.78636), 6.10829),
        ("Pb I1 (Z=82, m=2, s=+1)", 82, 2, +1, (4, 32, 7.89944), (5, 50, 7.34392), 7.41668),
        ("Au alpha_D (Z=79, m=3.5, s=-1)", 79, 3.5, -1, (4, 29, 46.50), (5, 47, 55.00), 36.00),
        ("Hg alpha_D (Z=80, m=3.5, s=-1)", 80, 3.5, -1, (4, 30, 38.67), (5, 48, 46.00), 33.91),
        ("Hg E_coh (Z=80, m=4, s=-1)", 80, 4.0, -1, (4, 30, 1.35), (5, 48, 1.16), 0.67),
        ("AuH r_e (Z=79, m=1, s=-1)", 79, 1.0, -1, (4, 29, 1.4626), (5, 47, 1.6179), 1.5239),
    ]

    cl_errs, pade_errs = [], []
    for label, z6, m, sg, p4, p5, obs6 in cases:
        # Classical P4->P5 power-law extrapolation to P6 (also identical to Z=86.5 step model since Z <= 86.5!)
        slope_cl = math.log(p5[2] / p4[2]) / math.log(5.0 / 4.0)
        pred_cl = p4[2] * ((6.0 / 4.0) ** slope_cl)
        err_cl = 100.0 * (pred_cl - obs6) / obs6

        # Zero-parameter Dirac Pade [0/2] extrapolation from P4, P5 to P6
        z0 = Z1_DIRAC / math.sqrt(m)
        f4 = (1.0 + (p4[1] / z0) ** 2) ** sg
        f5 = (1.0 + (p5[1] / z0) ** 2) ** sg
        f6 = (1.0 + (z6 / z0) ** 2) ** sg
        slope_pa = math.log((p5[2] / f5) / (p4[2] / f4)) / math.log(5.0 / 4.0)
        pred_pa = (p4[2] / f4) * ((6.0 / 4.0) ** slope_pa) * f6
        err_pa = 100.0 * (pred_pa - obs6) / obs6

        cl_errs.append(err_cl)
        pade_errs.append(err_pa)
        pre_equator_checks.append({
            "observable": label,
            "Z": z6,
            "Z0_dirac": round(z0, 1),
            "obs_P6": obs6,
            "step_Z86_5_pred": round(pred_cl, 3),
            "step_Z86_5_err_pct": round(err_cl, 2),
            "pade_zero_param_pred": round(pred_pa, 3),
            "pade_zero_param_err_pct": round(err_pa, 2),
        })

    # Test 2: Joint BIC across ALL 20 Law-3 polarizability points (Periods 4-7, train+OOS)
    # comparing: (A) Classical (k=6), (B) Discrete signed Z=86.5 Equator Step (k=7), (C) Zero-param Dirac Pade m=3.5 (k=6)
    with (REPRO_DIR / "atomic_law3_polarizability.csv").open("r", encoding="utf-8") as f:
        all3 = list(csv.DictReader(f))
    g3 = ["G11", "G12", "G14", "G17", "G18"]
    gm3 = {g: i for i, g in enumerate(g3)}
    X_all = []
    for r in all3:
        v = [0.0] * 5
        v[gm3[r["group"]]] = 1.0
        v.append(math.log(float(r["period"]) / 4.0))
        X_all.append(v)
    y_all = [math.log(float(r["alpha_d_au"])) for r in all3]
    s_all = [float(r["s_g"]) for r in all3]
    z_all = [float(r["Z"]) for r in all3]

    # (A) Classical
    cA = ols(X_all, y_all)
    rmsA, bicA = rms_bic(y_all, predict(X_all, cA), k=6)
    # (B) Discrete signed Z=86.5 step (1 extra free amplitude parameter!)
    X_step = [row + [-sg * (1.0 if z > 86.5 else 0.0)] for row, sg, z in zip(X_all, s_all, z_all)]
    cB = ols(X_step, y_all)
    rmsB, bicB = rms_bic(y_all, predict(X_step, cB), k=7)
    # (C) Zero-parameter Dirac Pade [0/2] (m=3.5, x0 = sqrt(2/3.5), k=6 -> 0 extra parameters!)
    x0_35 = math.sqrt(2.0 / 3.5)
    y_adjC = [y + sg * math.log(1.0 + (coulomb_depth(z) / x0_35) ** 2) for y, sg, z in zip(y_all, s_all, z_all)]
    cC = ols(X_all, y_adjC)
    pC = [p - sg * math.log(1.0 + (coulomb_depth(z) / x0_35) ** 2) for p, sg, z in zip(predict(X_all, cC), s_all, z_all)]
    rmsC, bicC = rms_bic(y_all, pC, k=6)

    return {
        "pre_equator_Z_le_86_rms_pct": {
            "Z86_5_step_or_classical": round(math.sqrt(sum(e * e for e in cl_errs) / len(cl_errs)), 2),
            "dirac_pade_zero_param": round(math.sqrt(sum(e * e for e in pade_errs) / len(pade_errs)), 2),
        },
        "pre_equator_checks": pre_equator_checks,
        "joint_law3_all20_head_to_head": {
            "classical_k6": {"rms_pct": round(rmsA * 100, 2), "bic": round(bicA, 2)},
            "discrete_Z86_5_step_k7": {"rms_pct": round(rmsB * 100, 2), "bic": round(bicB, 2), "dBIC_vs_classical": round(bicA - bicB, 2)},
            "dirac_pade_zero_param_k6": {"rms_pct": round(rmsC * 100, 2), "bic": round(bicC, 2), "dBIC_vs_classical": round(bicA - bicC, 2), "dBIC_vs_Z86_5_step": round(bicB - bicC, 2)},
        },
    }


def main() -> None:
    part1 = audit_laws_strict_zero_param()
    part2 = audit_12_target_superheavy_ionization()
    part3 = audit_z86_5_mirror_hypothesis()

    ts_id = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    run_id = f"23_zero_param_pade_mirror_{ts_id}"
    payload = {
        "run_id": run_id,
        "Z1_dirac_zero_param": round(Z1_DIRAC, 3),
        "part1_strict_zero_param_laws": part1,
        "part2_12target_full_table_ionization": part2,
        "part3_z86_5_mirror_vs_pade": part3,
    }
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    out_file = RESULTS_DIR / "23_zero_param_pade_and_mirror_audit.json"
    out_file.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")

    s2 = part2["summary"]
    s3 = part3["joint_law3_all20_head_to_head"]
    print("=== EXPERIMENT 23: STRICT ZERO-PARAM PADE [0/2], 12-TARGET IONIZATION & Z=86.5 MIRROR AUDIT ===")
    print(f"Saved: {out_file}\n")

    print("--- PART 1: STRICT ZERO-PARAM DIRAC PADE (p=2.0, Z0=193.80/sqrt(m)) ---")
    l1 = part1["law1_hydrides_m1"]
    print(f"Law 1 (m=1): Classical OOS={l1['classical']['oos_rms_pct']}% | Dirac Z0=193.8 p=2 (0 extra params): Train={l1['dirac_zero_param_Z193_8']['train_rms_pct']}%, OOS={l1['dirac_zero_param_Z193_8']['oos_rms_pct']}%, dBIC={l1['dirac_zero_param_Z193_8']['dBIC_vs_cl']:+.2f} | LOGO P7: {l1['logo_p7_rms_pct']}")
    print(f"             Fitted p=2 locked: Z0={l1['fitted_p2_locked']['Z0_fit_p2']}, Train={l1['fitted_p2_locked']['train_rms_pct']}%, OOS={l1['fitted_p2_locked']['oos_rms_pct']}%, p7={l1['fitted_p2_locked']['p7']}")
    l2 = part1["law2_inert_pair_m2"]
    print(f"Law 2 (m=2): Classical OOS={l2['classical']['oos_rms_pct']}% | Dirac Z0=137.0 (0 extra params): Train={l2['dirac_zero_param_Z137_0']['train_rms_pct']}%, OOS={l2['dirac_zero_param_Z137_0']['oos_rms_pct']}%, dBIC={l2['dirac_zero_param_Z137_0']['dBIC_vs_cl']:+.2f}, p7={l2['dirac_zero_param_Z137_0']['p7']}")
    l3 = part1["law3_polarizability_m3_m35"]
    print(f"Law 3 (m=3.5): Classical OOS={l3['classical']['oos_rms_pct']}% | Dirac Z0=103.6 (0 extra params): Train={l3['dirac_zero_param_m35_Z103_6']['train_rms_pct']}%, OOS={l3['dirac_zero_param_m35_Z103_6']['oos_rms_pct']}%, dBIC={l3['dirac_zero_param_m35_Z103_6']['dBIC_vs_cl']:+.2f}, p7={l3['dirac_zero_param_m35_Z103_6']['p7']}")
    l4 = part1["law4b_cohesion_m4"]
    print(f"Law 4b (m=4): Classical OOS={l4['classical']['oos_rms_pct']}% | Dirac Z0=96.9 (0 extra params): Train={l4['dirac_zero_param_Z96_9']['train_rms_pct']}%, OOS={l4['dirac_zero_param_Z96_9']['oos_rms_pct']}%, dBIC={l4['dirac_zero_param_Z96_9']['dBIC_vs_cl']:+.2f}, p7={l4['dirac_zero_param_Z96_9']['p7']}")

    print("\n--- PART 2: 12-TARGET FULL-PERIODIC-TABLE BLIND SUPERHEAVY IONIZATION (N-05c, 0 FREE REL. PARAMS) ---")
    print(f"{'Series':12s} {'Blk':6s} {'s_g':>3s} | {'QED':>6s} | {'Class%':>7s} | {'Dirac137':>8s} {'Err%':>7s} | {'Emp133':>7s} {'Err%':>7s}")
    for r in part2["series"]:
        print(
            f"{r['id']:12s} {r['block']:6s} {r['s_g']:+3d} | {r['qed_ev']:6.3f} | "
            f"{r['classical_err_pct']:+6.2f}% | {r['signed_dirac_137_ev']:8.3f} {r['signed_dirac_137_err_pct']:+6.2f}% | "
            f"{r['signed_emp_133_ev']:7.3f} {r['signed_emp_133_err_pct']:+6.2f}%"
        )
    print(f"\nALL-12 Blind RMS: Classical={s2['all12_classical_rms_pct']}% | Unsigned-Dirac={s2['all12_unsigned_dirac_rms_pct']}% | Signed Dirac Z0=137.04={s2['all12_signed_dirac_137_rms_pct']}% | Signed Emp Z0=133.71={s2['all12_signed_emp_133_rms_pct']}%")
    print(f"NEW 6 (7p-block) Blind RMS: Classical={s2['new6_7p_classical_rms_pct']}% | Signed Dirac Z0=137.04={s2['new6_7p_signed_dirac_137_rms_pct']}% | Signed Emp Z0=133.71={s2['new6_7p_signed_emp_133_rms_pct']}%")

    print("\n--- PART 3: Z=86.5 RELATIVISTIC EQUATOR STEP vs. CONTINUOUS PADE [0/2] STAIRCASE ---")
    print(f"Pre-Equator (Z <= 86) Period-6 Prediction RMS: Step(Z=86.5)/Classical={part3['pre_equator_Z_le_86_rms_pct']['Z86_5_step_or_classical']}% vs. Zero-Param Dirac Pade={part3['pre_equator_Z_le_86_rms_pct']['dirac_pade_zero_param']}%")
    for c in part3["pre_equator_checks"]:
        print(f"  {c['observable']:32s} | Obs={c['obs_P6']:7.3f} | Step86.5={c['step_Z86_5_pred']:7.3f} ({c['step_Z86_5_err_pct']:+6.2f}%) | DiracPade={c['pade_zero_param_pred']:7.3f} ({c['pade_zero_param_err_pct']:+6.2f}%)")
    print(f"\nJoint Law-3 All-20 (P4-P7) Head-to-Head:")
    print(f"  Classical (k=6)              : RMS={s3['classical_k6']['rms_pct']}%, BIC={s3['classical_k6']['bic']}")
    print(f"  Discrete Z=86.5 Step (k=7)   : RMS={s3['discrete_Z86_5_step_k7']['rms_pct']}%, BIC={s3['discrete_Z86_5_step_k7']['bic']} (dBIC vs Cl = {s3['discrete_Z86_5_step_k7']['dBIC_vs_classical']:+.2f})")
    print(f"  Dirac Pade [0/2] m=3.5 (k=6) : RMS={s3['dirac_pade_zero_param_k6']['rms_pct']}%, BIC={s3['dirac_pade_zero_param_k6']['bic']} (dBIC vs Cl = {s3['dirac_pade_zero_param_k6']['dBIC_vs_classical']:+.2f}, dBIC vs Z=86.5 Step = {s3['dirac_pade_zero_param_k6']['dBIC_vs_Z86_5_step']:+.2f})")


if __name__ == "__main__":
    main()
