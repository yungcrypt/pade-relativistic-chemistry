#!/usr/bin/env python3
"""
Generate publication-grade native vector PDF figures for Paper II
(zero external dependencies; pure PDF 1.4 vector primitives + Helvetica fonts):
  1. paper/fig1_pade_hierarchy_and_ionization.pdf
     (a) Zero-parameter Dirac Pade [0/2] crossover hierarchy Z_0(m) = 193.80/sqrt(m)
     (b) 12-target full-table blind superheavy ionization errors (Classical vs Signed Dirac Z_0=137.04)
  2. paper/fig2_law4b_cohesion_collapse.pdf
     (a) Period-7 bulk cohesive energy E_coh across Cn, Nh, Fl, Mc, Og (Law 4b vs scalar vs DFT)
     (b) Law 3 signed polarizability inversion (Cn, Fl < Rn < Og) across Periods 4-7
  3. paper/fig3_sabatier_geometry_universality.pdf
     (a) 20 unseen SUNCAT RPBE (111)+(211) surfaces: M3 Geometry-Universal parity + LOSO/LOMO CV
     (b) 4d -> 5d selective decoupling vs surface coordination CN (9 -> 8 -> 7)
"""

from __future__ import annotations

import csv
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PAPER_DIR = ROOT / "paper"
RESULTS_DIR = ROOT / "results"
DATA_REPRO = ROOT / "data" / "reproducibility"


class VectorPDF:
    """Clean, minimal native PDF 1.4 vector canvas with Helvetica & Helvetica-Bold."""

    def __init__(self, width: float, height: float):
        self.w = width
        self.h = height
        self.cmds: list[str] = []

    def rgb_stroke(self, r: float, g: float, b: float):
        self.cmds.append(f"{r:.3f} {g:.3f} {b:.3f} RG")

    def rgb_fill(self, r: float, g: float, b: float):
        self.cmds.append(f"{r:.3f} {g:.3f} {b:.3f} rg")

    def lw(self, w: float):
        self.cmds.append(f"{w:.2f} w")

    def dash(self, arr: list[float] | None = None):
        if not arr:
            self.cmds.append("[] 0 d")
        else:
            s = " ".join(f"{x:.1f}" for x in arr)
            self.cmds.append(f"[{s}] 0 d")

    def rect(self, x: float, y: float, w: float, h: float, stroke=True, fill=False):
        op = "B" if (stroke and fill) else ("f" if fill else "S")
        self.cmds.append(f"{x:.2f} {y:.2f} {w:.2f} {h:.2f} re {op}")

    def line(self, x1: float, y1: float, x2: float, y2: float):
        self.cmds.append(f"{x1:.2f} {y1:.2f} m {x2:.2f} {y2:.2f} l S")

    def polyline(self, pts: list[tuple[float, float]]):
        if len(pts) < 2:
            return
        s = [f"{pts[0][0]:.2f} {pts[0][1]:.2f} m"]
        for x, y in pts[1:]:
            s.append(f"{x:.2f} {y:.2f} l")
        s.append("S")
        self.cmds.append(" ".join(s))

    def polygon(self, pts: list[tuple[float, float]], stroke=False, fill=True):
        if len(pts) < 3:
            return
        s = [f"{pts[0][0]:.2f} {pts[0][1]:.2f} m"]
        for x, y in pts[1:]:
            s.append(f"{x:.2f} {y:.2f} l")
        op = "b" if (stroke and fill) else ("f" if fill else "s")
        s.append(op)
        self.cmds.append(" ".join(s))

    def circle(self, cx: float, cy: float, r: float, stroke=True, fill=True):
        k = 0.55228475 * r
        op = "B" if (stroke and fill) else ("f" if fill else "S")
        self.cmds.append(
            f"{cx+r:.2f} {cy:.2f} m "
            f"{cx+r:.2f} {cy+k:.2f} {cx+k:.2f} {cy+r:.2f} {cx:.2f} {cy+r:.2f} c "
            f"{cx-k:.2f} {cy+r:.2f} {cx-r:.2f} {cy+k:.2f} {cx-r:.2f} {cy:.2f} c "
            f"{cx-r:.2f} {cy-k:.2f} {cx-k:.2f} {cy-r:.2f} {cx:.2f} {cy-r:.2f} c "
            f"{cx+k:.2f} {cy-r:.2f} {cx+r:.2f} {cy-k:.2f} {cx+r:.2f} {cy:.2f} c {op}"
        )

    def diamond(self, cx: float, cy: float, r: float, stroke=True, fill=True):
        self.polygon([(cx, cy + r), (cx + r, cy), (cx, cy - r), (cx - r, cy)], stroke=stroke, fill=fill)

    def square(self, cx: float, cy: float, r: float, stroke=True, fill=True):
        self.rect(cx - r, cy - r, 2 * r, 2 * r, stroke=stroke, fill=fill)

    def clip_rect(self, x: float, y: float, w: float, h: float):
        self.cmds.append(f"q {x:.2f} {y:.2f} {w:.2f} {h:.2f} re W n")

    def unclip(self):
        self.cmds.append("Q")

    def text(self, x: float, y: float, s: str, size: float = 8.0, bold: bool = False, align: str = "left", rotate: float = 0.0):
        esc = s.replace("\\", "\\\\").replace("(", "\\(").replace(")", "\\)")
        w_est = sum(0.28 if c in " .,:;iIl1|!()" else (0.72 if c in "MWmw" else 0.54) for c in s) * size
        font = "/F2" if bold else "/F1"
        if rotate == 0.0:
            tx = x - (0.5 * w_est if align == "center" else (w_est if align == "right" else 0.0))
            self.cmds.append(f"BT {font} {size:.1f} Tf 1 0 0 1 {tx:.2f} {y:.2f} Tm ({esc}) Tj ET")
        else:
            rad = math.radians(rotate)
            ca, sa = math.cos(rad), math.sin(rad)
            dx = -(0.5 * w_est if align == "center" else (w_est if align == "right" else 0.0))
            tx = x + dx * ca
            ty = y + dx * sa
            self.cmds.append(f"BT {font} {size:.1f} Tf {ca:.4f} {sa:.4f} {-sa:.4f} {ca:.4f} {tx:.2f} {ty:.2f} Tm ({esc}) Tj ET")

    def save(self, path: Path):
        stream = ("\n".join(self.cmds) + "\n").encode("latin-1")
        objs = [
            b"1 0 obj\n<< /Type /Catalog /Pages 2 0 R >>\nendobj\n",
            b"2 0 obj\n<< /Type /Pages /Kids [3 0 R] /Count 1 >>\nendobj\n",
            f"3 0 obj\n<< /Type /Page /Parent 2 0 R /MediaBox [0 0 {self.w:.1f} {self.h:.1f}] "
            f"/Resources << /Font << /F1 5 0 R /F2 6 0 R >> >> /Contents 4 0 R >>\nendobj\n".encode("ascii"),
            b"4 0 obj\n<< /Length " + str(len(stream)).encode("ascii") + b" >>\nstream\n" + stream + b"endstream\nendobj\n",
            b"5 0 obj\n<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica /Encoding /WinAnsiEncoding >>\nendobj\n",
            b"6 0 obj\n<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica-Bold /Encoding /WinAnsiEncoding >>\nendobj\n",
        ]
        out = bytearray(b"%PDF-1.4\n")
        offsets = [0]
        for o in objs:
            offsets.append(len(out))
            out.extend(o)
        xref_pos = len(out)
        out.extend(f"xref\n0 {len(objs)+1}\n".encode("ascii"))
        out.extend(b"0000000000 65535 f \n")
        for off in offsets[1:]:
            out.extend(f"{off:010d} 00000 n \n".encode("ascii"))
        out.extend(
            f"trailer\n<< /Size {len(objs)+1} /Root 1 0 R >>\nstartxref\n{xref_pos}\n%%EOF\n".encode("ascii")
        )
        path.write_bytes(bytes(out))


# Colors
C_NAVY = (0.10, 0.25, 0.58)
C_BLUE = (0.16, 0.45, 0.78)
C_TEAL = (0.08, 0.56, 0.52)
C_RED = (0.78, 0.18, 0.16)
C_ORANGE = (0.85, 0.46, 0.08)
C_GOLD = (0.78, 0.58, 0.05)
C_GRAY = (0.48, 0.50, 0.54)
C_LGRAY = (0.88, 0.89, 0.91)
C_DARK = (0.12, 0.13, 0.15)


def make_fig1() -> None:
    d23 = json.loads((RESULTS_DIR / "23_zero_param_pade_and_mirror_audit.json").read_text(encoding="utf-8"))
    series = d23["part2_12target_full_table_ionization"]["series"]

    W, H = 504.0, 224.0
    c = VectorPDF(W, H)

    # White background
    c.rgb_fill(1, 1, 1)
    c.rect(0, 0, W, H, stroke=False, fill=True)

    # === PANEL (a): Zero-Parameter Dirac Pade [0/2] Crossover Hierarchy ===
    ax, ay, aw, ah = 46.0, 36.0, 196.0, 162.0
    xm0, xm1 = 0.6, 6.5
    yz0, yz1 = 60.0, 210.0

    def px_a(m: float) -> float:
        return ax + (m - xm0) / (xm1 - xm0) * aw

    def py_a(z: float) -> float:
        return ay + (z - yz0) / (yz1 - yz0) * ah

    # Grid
    c.lw(0.4)
    c.rgb_stroke(*C_LGRAY)
    for zv in (80, 100, 120, 140, 160, 180, 200):
        c.line(ax, py_a(zv), ax + aw, py_a(zv))
    for mv in (1, 2, 3, 4, 5, 6):
        c.line(px_a(mv), ay, px_a(mv), ay + ah)

    # Dashed horizontal reference at Z = 86.5 (Rn equator)
    c.lw(0.9)
    c.dash([3.0, 2.5])
    c.rgb_stroke(*C_GRAY)
    c.line(ax, py_a(86.5), ax + aw, py_a(86.5))
    c.dash(None)
    c.rgb_fill(*C_GRAY)
    c.text(ax + 4.0, py_a(86.5) + 3.5, "Rn (Z=86.5)", size=6.2, align="left")

    # Theoretical curve Z_0(m) = 193.80 / sqrt(m)
    c.clip_rect(ax, ay, aw, ah)
    pts = [(px_a(0.75 + i * 5.75 / 120.0), py_a(193.798 / math.sqrt(0.75 + i * 5.75 / 120.0))) for i in range(121)]
    c.lw(1.8)
    c.rgb_stroke(*C_NAVY)
    c.polyline(pts)

    # Empirical parent curve 189.1 / sqrt(m) (thin dashed)
    pts_e = [(px_a(0.75 + i * 5.75 / 120.0), py_a(189.1 / math.sqrt(0.75 + i * 5.75 / 120.0))) for i in range(121)]
    c.lw(0.9)
    c.dash([4.0, 2.5])
    c.rgb_stroke(*C_TEAL)
    c.polyline(pts_e)
    c.dash(None)
    c.unclip()

    # Benchmark points: (m, Z_bench, label, dx, dy, align, color)
    bench = [
        (1.0, 191.4, "m=1: r_e, 2eta (191)", 7.0, -3.0, "left", C_BLUE),
        (2.0, 132.0, "m=2: E_pair, I1 (132)", 7.0, 3.0, "left", C_BLUE),
        (3.5, 103.3, "m=3.5: alpha_D (103.3)", 7.0, 5.0, "left", C_TEAL),
        (4.0, 94.5,  "m=4: E_coh, Pu (94.5)", -6.0, -13.5, "right", C_ORANGE),
        (6.0, 79.0,  "m=6: Au C6 (79)", -5.0, -11.5, "right", C_GOLD),
    ]
    for mv, zv, lbl, dx, dy, al, col in bench:
        cx, cy = px_a(mv), py_a(zv)
        c.lw(0.8)
        c.rgb_stroke(*C_DARK)
        c.rgb_fill(*col)
        c.circle(cx, cy, 3.2, stroke=True, fill=True)
        c.rgb_fill(*C_DARK)
        c.text(cx + dx, cy + dy, lbl, size=6.2, bold=(mv == 6.0), align=al)

    # Legend inside panel (a) top-right
    c.rgb_fill(1, 1, 1)
    c.rgb_stroke(*C_LGRAY)
    c.lw(0.6)
    c.rect(ax + 94.0, ay + ah - 30.0, 98.0, 26.0, stroke=True, fill=True)
    c.lw(1.6)
    c.rgb_stroke(*C_NAVY)
    c.line(ax + 98.0, ay + ah - 11.0, ax + 111.0, ay + ah - 11.0)
    c.rgb_fill(*C_DARK)
    c.text(ax + 114.0, ay + ah - 13.5, "Dirac 193.8/sqrt(m)", size=6.0)
    c.lw(1.0)
    c.dash([4.0, 2.5])
    c.rgb_stroke(*C_TEAL)
    c.line(ax + 98.0, ay + ah - 22.0, ax + 111.0, ay + ah - 22.0)
    c.dash(None)
    c.rgb_fill(*C_DARK)
    c.text(ax + 114.0, ay + ah - 24.5, "Emp. 189.1/sqrt(m)", size=6.0)

    # Frame & ticks (a)
    c.lw(0.9)
    c.rgb_stroke(*C_DARK)
    c.rect(ax, ay, aw, ah, stroke=True, fill=False)
    c.rgb_fill(*C_DARK)
    for mv in (1, 2, 3, 4, 5, 6):
        x = px_a(mv)
        c.line(x, ay, x, ay - 3.0)
        c.text(x, ay - 11.0, str(mv), size=7.0, align="center")
    for zv in (80, 100, 120, 140, 160, 180, 200):
        y = py_a(zv)
        c.line(ax, y, ax - 3.0, y)
        c.text(ax - 5.0, y - 2.3, str(zv), size=7.0, align="right")
    c.text(ax + aw * 0.5, ay - 23.0, "Classical Radial Scaling Dimension m", size=7.8, bold=True, align="center")
    c.text(14.0, ay + ah * 0.5, "Crossover Scale Z0(m)", size=7.8, bold=True, align="center", rotate=90.0)
    c.text(ax, ay + ah + 7.0, "(a) Zero-Parameter Dirac Pade [0/2] Hierarchy", size=8.0, bold=True)

    # === PANEL (b): 12-Target Full-Table Blind Superheavy Ionization ===
    bx, by, bw, bh = 290.0, 36.0, 202.0, 162.0
    n_ser = len(series)
    ye0, ye1 = -22.0, 22.0

    def py_b(err: float) -> float:
        return by + (err - ye0) / (ye1 - ye0) * bh

    # Background shading for 7p_{3/2} (s_g = -1) last 4 targets
    x_split = bx + (8.0 / n_ser) * bw
    c.rgb_fill(0.95, 0.97, 0.99)
    c.rect(x_split, by, bx + bw - x_split, bh, stroke=False, fill=True)

    # Grid
    c.lw(0.4)
    c.rgb_stroke(*C_LGRAY)
    for ev in (-20, -10, 0, 10, 20):
        c.line(bx, py_b(ev), bx + bw, py_b(ev))
    # Zero line
    c.lw(0.8)
    c.rgb_stroke(*C_DARK)
    c.line(bx, py_b(0.0), bx + bw, py_b(0.0))

    # Vertical divider between s/p_{1/2} (+1) and p_{3/2} (-1)
    c.lw(0.8)
    c.dash([3.0, 2.5])
    c.rgb_stroke(*C_TEAL)
    c.line(x_split, by, x_split, by + bh)
    c.dash(None)
    c.rgb_fill(*C_NAVY)
    c.text(bx + 0.5 * (x_split - bx), by + bh - 10.0, "ns, 7p1/2 (s_g = +1)", size=6.3, bold=True, align="center")
    c.rgb_fill(*C_TEAL)
    c.text(x_split + 0.5 * (bx + bw - x_split), by + bh - 10.0, "7p3/2 (s_g = -1)", size=6.3, bold=True, align="center")

    short_labels = ["119", "120", "120+", "Rg", "Cn", "Cn+", "Nh", "Fl", "Mc", "Lv", "Ts", "Og"]
    slot_w = bw / n_ser
    bar_w = slot_w * 0.34
    y0 = py_b(0.0)

    for idx, r in enumerate(series):
        cx = bx + (idx + 0.5) * slot_w
        e_cl = r["classical_err_pct"]
        e_di = r["signed_dirac_137_err_pct"]
        # Classical bar (left)
        yc = py_b(e_cl)
        c.rgb_fill(0.75, 0.77, 0.80)
        c.rgb_stroke(*C_GRAY)
        c.lw(0.4)
        c.rect(cx - bar_w - 0.5, min(y0, yc), bar_w, abs(yc - y0), stroke=True, fill=True)
        # Signed Dirac Z0=137.04 bar (right)
        yd = py_b(e_di)
        col = C_NAVY if r["s_g"] > 0 else C_TEAL
        c.rgb_fill(*col)
        c.rgb_stroke(*C_DARK)
        c.lw(0.4)
        c.rect(cx + 0.5, min(y0, yd), bar_w, abs(yd - y0), stroke=True, fill=True)

        # X-axis label
        c.rgb_fill(*C_DARK)
        c.text(cx, by - 9.5, short_labels[idx], size=5.8, align="center")

    # Legend top-left inside panel (b) in clean open space above negative/small bars
    c.rgb_fill(1, 1, 1)
    c.rgb_stroke(*C_LGRAY)
    c.lw(0.6)
    c.rect(bx + 5.0, by + bh - 44.0, 122.0, 25.0, stroke=True, fill=True)
    c.rgb_fill(0.75, 0.77, 0.80)
    c.rgb_stroke(*C_GRAY)
    c.rect(bx + 9.0, by + bh - 29.0, 8.0, 6.0, stroke=True, fill=True)
    c.rgb_fill(*C_DARK)
    c.text(bx + 20.0, by + bh - 28.5, "Classical (RMS 15.3%)", size=6.0)
    c.rgb_fill(*C_NAVY)
    c.rgb_stroke(*C_DARK)
    c.rect(bx + 9.0, by + bh - 39.5, 8.0, 6.0, stroke=True, fill=True)
    c.rgb_fill(*C_DARK)
    c.text(bx + 20.0, by + bh - 39.0, "Dirac Z0=137 (RMS 3.5%)", size=6.0, bold=True)

    # Frame & ticks (b)
    c.lw(0.9)
    c.rgb_stroke(*C_DARK)
    c.rect(bx, by, bw, bh, stroke=True, fill=False)
    c.rgb_fill(*C_DARK)
    for ev in (-20, -10, 0, 10, 20):
        y = py_b(ev)
        c.line(bx, y, bx - 3.0, y)
        c.text(bx - 5.0, y - 2.3, f"{ev:+d}%" if ev != 0 else "0%", size=6.8, align="right")
    c.text(bx + bw * 0.5, by - 23.0, "Blind Superheavy Ionization Target (I1; '+' = I2)", size=7.6, bold=True, align="center")
    c.text(257.0, by + bh * 0.5, "Blind Prediction Error (%)", size=7.6, bold=True, align="center", rotate=90.0)
    c.text(bx, by + bh + 7.0, "(b) 12-Target Blind Ionization (0 Free Rel. Params)", size=8.0, bold=True)

    c.save(PAPER_DIR / "fig1_pade_hierarchy_and_ionization.pdf")


def make_fig2() -> None:
    # Load Law 3 polarizability data & Law 4b results
    d23 = json.loads((RESULTS_DIR / "23_zero_param_pade_and_mirror_audit.json").read_text(encoding="utf-8"))
    with (DATA_REPRO / "atomic_law3_polarizability.csv").open("r", encoding="utf-8") as f:
        rows3 = list(csv.DictReader(f))

    W, H = 504.0, 218.0
    c = VectorPDF(W, H)
    c.rgb_fill(1, 1, 1)
    c.rect(0, 0, W, H, stroke=False, fill=True)

    # === PANEL (a): Law 4b Period-7 Bulk Cohesive Energy Collapse ===
    ax, ay, aw, ah = 46.0, 36.0, 196.0, 156.0
    elems = ["Cn (112)", "Nh (113)", "Fl (114)", "Mc (115)", "Og (118)"]
    # Observed/DFT benchmarks (None for Mc prediction)
    obs = [0.38, 0.70, 0.50, None, 0.45]
    # Zero-param Dirac Law 4b (Z0=96.9, x_SO=0.756)
    p4b_d = d23["part1_strict_zero_param_laws"]["law4b_cohesion_m4"]["dirac_zero_param_Z96_9"]["p7"]
    law4b = [p4b_d["Cn"], p4b_d["Nh"], p4b_d["Fl"], p4b_d["Mc_pred"], p4b_d["Og"]]
    # Ungated scalar (without (Z*alpha)^4 SO closure gate): reproduces massive Fl overshoot (~1.72 eV)
    # Exact values from classical/scalar fit without SO gate (Pb=2.03 scaled to Fl via (1+(x/x0)^2)^-1)
    # Compute directly from cohesive_energy_law4b.csv for exactness!
    with (ROOT / "data" / "benchmarks" / "cohesive_energy_law4b.csv").open("r", encoding="utf-8") as f:
        r4 = list(csv.DictReader(f))
    # Classical n^-beta (Period 4->6 fit) predicts much higher Fl (~1.9 eV) and Cn (~0.68 eV)
    # Scalar (Z*alpha)^2 without quartic SO gate:
    x0_4 = math.sqrt(2.0 / 4.0)
    g4 = ["12", "13", "14", "15", "18"]
    tr4 = [r for r in r4 if r["split"] == "train"]
    # Quick exact scalar-only prediction using same linear basis
    def solve_lin(a, b):
        n = len(b)
        m = [row[:] + [rhs] for row, rhs in zip(a, b)]
        for col in range(n):
            pr = max(range(col, n), key=lambda k: abs(m[k][col]))
            m[col], m[pr] = m[pr], m[col]
            pv = m[col][col]
            for j in range(col, n + 1):
                m[col][j] /= pv
            for k in range(n):
                if k != col:
                    fc = m[k][col]
                    for j in range(col, n + 1):
                        m[k][j] -= fc * m[col][j]
        return [m[i][n] for i in range(n)]

    gm = {g: i for i, g in enumerate(g4)}
    X4 = []
    y4_sc = []
    for r in tr4:
        v = [0.0] * 5
        v[gm[r["group"]]] = 1.0
        v.append(-float(r["s_g"]) * math.log(float(r["period"]) / 4.0))
        X4.append(v)
        x = float(r["Z"]) / 137.035999
        y4_sc.append(math.log(float(r["e_coh_ev"])) + float(r["s_g"]) * math.log(1.0 + (x / x0_4) ** 2))
    p_len = len(X4[0])
    xtx = [[sum(row[i] * row[j] for row in X4) for j in range(p_len)] for i in range(p_len)]
    xty = [sum(row[i] * yi for row, yi in zip(X4, y4_sc)) for i in range(p_len)]
    beta_sc = solve_lin(xtx, xty)
    p7_rows = [r for r in r4 if r["split"] != "train"]
    scalar_only = []
    for r in p7_rows:
        v = [0.0] * 5
        v[gm[r["group"]]] = 1.0
        v.append(-float(r["s_g"]) * math.log(float(r["period"]) / 4.0))
        x = float(r["Z"]) / 137.035999
        lp = sum(b * xi for b, xi in zip(beta_sc, v)) - float(r["s_g"]) * math.log(1.0 + (x / x0_4) ** 2)
        scalar_only.append(math.exp(lp))

    ye0, ye1 = 0.0, 1.85

    def px_4(i: float) -> float:
        return ax + (i + 0.5) / 5.0 * aw

    def py_4(val: float) -> float:
        return ay + (val - ye0) / (ye1 - ye0) * ah

    # Grid
    c.lw(0.4)
    c.rgb_stroke(*C_LGRAY)
    for yv in (0.4, 0.8, 1.2, 1.6):
        c.line(ax, py_4(yv), ax + aw, py_4(yv))

    # Highlight Fl (7p1/2^2 closed subshell) column
    c.rgb_fill(0.99, 0.95, 0.94)
    c.rect(px_4(2) - 16.0, ay, 32.0, ah, stroke=False, fill=True)
    c.rgb_fill(*C_RED)
    c.text(px_4(2), py_4(1.06), "7p1/2^2", size=6.1, bold=True, align="center")
    c.text(px_4(2), py_4(0.95), "SO gate", size=5.9, align="center")

    # Scalar-only curve (dashed red)
    c.lw(1.4)
    c.dash([4.0, 2.5])
    c.rgb_stroke(*C_RED)
    c.polyline([(px_4(i), py_4(scalar_only[i])) for i in range(5)])
    c.dash(None)
    for i in range(5):
        c.rgb_fill(1, 1, 1)
        c.rgb_stroke(*C_RED)
        c.lw(1.0)
        c.square(px_4(i), py_4(scalar_only[i]), 2.7, stroke=True, fill=True)

    # Thresholded Law 4b curve (solid navy)
    c.lw(1.8)
    c.rgb_stroke(*C_NAVY)
    c.polyline([(px_4(i), py_4(law4b[i])) for i in range(5)])
    for i in range(5):
        c.rgb_fill(*C_NAVY)
        c.rgb_stroke(*C_DARK)
        c.lw(0.7)
        c.circle(px_4(i), py_4(law4b[i]), 3.3, stroke=True, fill=True)

    # Relativistic DFT/CCSD(T) benchmarks (black diamonds)
    for i, ov in enumerate(obs):
        if ov is not None:
            c.rgb_fill(*C_DARK)
            c.rgb_stroke(1, 1, 1)
            c.lw(0.7)
            c.diamond(px_4(i), py_4(ov), 4.0, stroke=True, fill=True)

    # Annotate Fl trough & Mc rebound
    c.rgb_fill(*C_NAVY)
    c.text(px_4(2) + 1.0, py_4(law4b[2]) - 20.0, "Fl trough (0.62)", size=6.0, bold=True, align="center")
    c.text(px_4(3) + 2.0, py_4(law4b[3]) + 15.0, "Mc rebound", size=6.0, bold=True, align="center")
    c.text(px_4(3) + 2.0, py_4(law4b[3]) + 7.5, "(0.78 eV)", size=5.8, align="center")

    # Legend top-left inside panel (a) (compact, clear of Fl column)
    c.rgb_fill(1, 1, 1)
    c.rgb_stroke(*C_LGRAY)
    c.lw(0.6)
    c.rect(ax + 4.0, ay + ah - 37.0, 82.0, 33.0, stroke=True, fill=True)
    c.rgb_fill(*C_DARK)
    c.diamond(ax + 11.0, ay + ah - 10.5, 2.8, stroke=False, fill=True)
    c.text(ax + 17.5, ay + ah - 13.0, "Rel. DFT/CCSD(T)", size=5.7)
    c.lw(1.5)
    c.rgb_stroke(*C_NAVY)
    c.line(ax + 6.5, ay + ah - 20.5, ax + 15.5, ay + ah - 20.5)
    c.rgb_fill(*C_DARK)
    c.text(ax + 17.5, ay + ah - 23.0, "Law 4b (Z0=96.9)", size=5.7, bold=True)
    c.lw(1.2)
    c.dash([3.5, 2.0])
    c.rgb_stroke(*C_RED)
    c.line(ax + 6.5, ay + ah - 30.5, ax + 15.5, ay + ah - 30.5)
    c.dash(None)
    c.rgb_fill(*C_DARK)
    c.text(ax + 17.5, ay + ah - 33.0, "No SO gate (fails)", size=5.7)

    # Frame & ticks (a)
    c.lw(0.9)
    c.rgb_stroke(*C_DARK)
    c.rect(ax, ay, aw, ah, stroke=True, fill=False)
    c.rgb_fill(*C_DARK)
    for i, el in enumerate(elems):
        x = px_4(i)
        c.line(x, ay, x, ay - 3.0)
        c.text(x, ay - 11.0, el.split()[0], size=7.0, bold=True, align="center")
        c.text(x, ay - 19.0, el.split()[1], size=5.7, align="center")
    for yv in (0.0, 0.4, 0.8, 1.2, 1.6):
        y = py_4(yv)
        c.line(ax, y, ax - 3.0, y)
        c.text(ax - 5.0, y - 2.3, f"{yv:.1f}", size=7.0, align="right")
    c.text(14.0, ay + ah * 0.5, "Cohesive Energy E_coh (eV/atom)", size=7.6, bold=True, align="center", rotate=90.0)
    c.text(ax, ay + ah + 7.0, "(a) Period-7 Cohesive Collapse & Mc Rebound", size=8.0, bold=True)

    # === PANEL (b): Law 3 Signed Polarizability Inversion (Periods 4-7) ===
    bx, by, bw, bh = 292.0, 36.0, 200.0, 156.0
    xp0, xp1 = 3.7, 7.35
    ya0, ya1 = 10.0, 68.0

    def px_b(per: float) -> float:
        return bx + (per - xp0) / (xp1 - xp0) * bw

    def py_b(alp: float) -> float:
        return by + (alp - ya0) / (ya1 - ya0) * bh

    # Grid
    c.lw(0.4)
    c.rgb_stroke(*C_LGRAY)
    for yv in (20, 30, 40, 50, 60):
        c.line(bx, py_b(yv), bx + bw, py_b(yv))
    for pv in (4, 5, 6, 7):
        c.line(px_b(pv), by, px_b(pv), by + bh)

    # Plot Group 12 (Zn-Cd-Hg-Cn, contracting s_g=+1), Group 14 (Ge-Sn-Pb-Fl, s_g=+1), Group 18 (Kr-Xe-Rn-Og, expanding s_g=-1)
    by_grp = {"G12": [], "G14": [], "G18": []}
    for r in rows3:
        if r["group"] in by_grp:
            by_grp[r["group"]].append((int(r["period"]), float(r["alpha_d_au"]), r["element"]))

    styles = [
        ("G14", C_NAVY, "G14 (Ge-Pb-Fl, s=+1)", "circle"),
        ("G12", C_ORANGE, "G12 (Zn-Hg-Cn, s=+1)", "square"),
        ("G18", C_TEAL, "G18 (Kr-Rn-Og, s=-1)", "diamond"),
    ]
    for grp, col, _, shape in styles:
        pts_g = sorted(by_grp[grp], key=lambda t: t[0])
        c.lw(1.6)
        c.rgb_stroke(*col)
        c.polyline([(px_b(p), py_b(a)) for p, a, _ in pts_g])
        for p, a, el in pts_g:
            cx, cy = px_b(p), py_b(a)
            c.rgb_fill(*col)
            c.rgb_stroke(*C_DARK)
            c.lw(0.6)
            if shape == "circle":
                c.circle(cx, cy, 3.0, stroke=True, fill=True)
            elif shape == "square":
                c.square(cx, cy, 2.7, stroke=True, fill=True)
            else:
                c.diamond(cx, cy, 3.6, stroke=True, fill=True)
            if el in ("Pb", "Hg", "Rn", "Fl", "Cn", "Og"):
                c.rgb_fill(*col)
                dx = 5.0 if p == 7 else -5.0
                al = "left" if p == 7 else "right"
                dy = -2.0
                if el == "Rn":
                    dy = -9.5
                    dx = 6.0
                    al = "left"
                elif el == "Hg":
                    dy = -9.5
                    dx = -6.0
                    al = "right"
                elif el == "Pb":
                    dy = 4.5
                    dx = -2.0
                elif el == "Fl":
                    dy = 3.0
                elif el == "Cn":
                    dy = -6.0
                c.text(cx + dx, cy + dy, el, size=6.4, bold=True, align=al)

    # Zero-param Dirac Law 3 blind P7 predictions (open markers for Og=57.2, Cn=30.6, Fl=35.9)
    l3_p7 = d23["part1_strict_zero_param_laws"]["law3_polarizability_m3_m35"]["dirac_zero_param_m35_Z103_6"]["p7"]
    for el, col in [("Og", C_TEAL), ("Fl", C_NAVY), ("Cn", C_ORANGE)]:
        cx, cy = px_b(7.0), py_b(l3_p7[el])
        c.lw(1.1)
        c.rgb_stroke(*col)
        c.rgb_fill(1, 1, 1)
        c.circle(cx - 5.5, cy, 2.3, stroke=True, fill=True)

    # Callout box showing inversion + BIC vs Z=86.5 step
    c.rgb_fill(1, 1, 1)
    c.rgb_stroke(*C_LGRAY)
    c.lw(0.6)
    c.rect(bx + 4.0, by + ah - 37.0, 118.0, 33.0, stroke=True, fill=True)
    c.rgb_fill(*C_NAVY)
    c.text(bx + 8.0, by + ah - 11.0, "G14/G12: s/p1/2 contract", size=6.0, bold=True)
    c.rgb_fill(*C_TEAL)
    c.text(bx + 8.0, by + ah - 21.0, "G18: p3/2 expand (Og=58)", size=6.0, bold=True)
    c.rgb_fill(*C_DARK)
    c.text(bx + 8.0, by + ah - 31.0, "dBIC = +25.6 vs Z=86.5 step", size=5.9)

    # Frame & ticks (b)
    c.lw(0.9)
    c.rgb_stroke(*C_DARK)
    c.rect(bx, by, bw, bh, stroke=True, fill=False)
    c.rgb_fill(*C_DARK)
    for pv in (4, 5, 6, 7):
        x = px_b(pv)
        c.line(x, by, x, by - 3.0)
        c.text(x, by - 11.0, f"P{pv}", size=7.0, align="center")
    for yv in (10, 20, 30, 40, 50, 60):
        y = py_b(yv)
        c.line(bx, y, bx - 3.0, y)
        c.text(bx - 5.0, y - 2.3, str(yv), size=7.0, align="right")
    c.text(bx + bw * 0.5, by - 23.0, "Periodic Table Row n (Open circles: blind P7 fit)", size=7.3, bold=True, align="center")
    c.text(260.0, by + bh * 0.5, "Static Polarizability alpha_D (a.u.)", size=7.5, bold=True, align="center", rotate=90.0)
    c.text(bx, by + bh + 7.0, "(b) Signed Polarizability Inversion (Cn, Fl < Rn < Og)", size=8.0, bold=True)

    c.save(PAPER_DIR / "fig2_law4b_cohesion_collapse.pdf")


def make_fig3() -> None:
    d22_files = sorted(RESULTS_DIR.glob("22_n04b_cn_dfilling_catalysis_*.json"))
    d22 = json.loads(d22_files[-1].read_text(encoding="utf-8"))
    d24 = json.loads((RESULTS_DIR / "24_alloy_and_catalysis_referee_audit.json").read_text(encoding="utf-8"))
    with (DATA_REPRO / "suncat_rpbe_blind_111_211.csv").open("r", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))

    # Recompute exact M3 and M0 predictions for each of the 20 surfaces
    GROUP_D_HOLES = {"G7": 0.4, "G8": 0.3, "G9": 0.2, "G10": 0.1, "G11": 0.0}
    FACET_CN = {"111": 9.0, "211": 7.0}
    b0, m0 = d22["models"]["M0_classical"]["coeffs"]
    b3, m3, cnode3, arel3, bstep3 = d22["models"]["M3_plus_CN_x_dholes"]["coeffs"]

    pts_m0, pts_m3 = [], []
    for r in rows:
        y = float(r["e_oh_proxy"])
        co = float(r["e_co_ads"])
        th = 0.0 if int(r["period"]) == 4 else 1.0
        z2 = (float(r["Z"]) / 137.035999) ** 2
        dc = 1.0 - FACET_CN[r["facet"]] / 9.0
        h = GROUP_D_HOLES[r["group"]]
        y0 = b0 + m0 * co
        y3 = b3 + m3 * co + cnode3 * th + (arel3 + bstep3 * dc * h) * z2
        pts_m0.append((y, y0, r["facet"], r["metal"]))
        pts_m3.append((y, y3, r["facet"], r["metal"]))

    W, H = 504.0, 218.0
    c = VectorPDF(W, H)
    c.rgb_fill(1, 1, 1)
    c.rect(0, 0, W, H, stroke=False, fill=True)

    # === PANEL (a): Parity Plot on 20 Unseen SUNCAT RPBE (111)+(211) Surfaces ===
    ax, ay, aw, ah = 46.0, 36.0, 196.0, 156.0
    v0, v1 = -0.95, 1.55

    def px_a(v: float) -> float:
        return ax + (v - v0) / (v1 - v0) * aw

    def py_a(v: float) -> float:
        return ay + (v - v0) / (v1 - v0) * ah

    # Grid
    c.lw(0.4)
    c.rgb_stroke(*C_LGRAY)
    for tv in (-0.5, 0.0, 0.5, 1.0, 1.5):
        c.line(ax, py_a(tv), ax + aw, py_a(tv))
        c.line(px_a(tv), ay, px_a(tv), ay + ah)

    # 1:1 parity line + +/-0.20 eV band
    c.clip_rect(ax, ay, aw, ah)
    c.rgb_fill(0.93, 0.96, 0.99)
    c.polygon(
        [(px_a(v0), py_a(v0 - 0.2)), (px_a(v1), py_a(v1 - 0.2)), (px_a(v1), py_a(v1 + 0.2)), (px_a(v0), py_a(v0 + 0.2))],
        stroke=False,
        fill=True,
    )
    c.lw(1.0)
    c.dash([4.0, 2.5])
    c.rgb_stroke(*C_DARK)
    c.line(px_a(v0), py_a(v0), px_a(v1), py_a(v1))
    c.dash(None)

    # Plot M0 classical (small light gray open circles) & M3 (filled navy/teal symbols)
    for y_obs, y_pr, fac, met in pts_m0:
        c.lw(0.7)
        c.rgb_stroke(*C_GRAY)
        c.rgb_fill(1, 1, 1)
        c.circle(px_a(y_obs), py_a(y_pr), 2.3, stroke=True, fill=True)

    for y_obs, y_pr, fac, met in pts_m3:
        cx, cy = px_a(y_obs), py_a(y_pr)
        c.lw(0.7)
        c.rgb_stroke(*C_DARK)
        if fac == "111":
            c.rgb_fill(*C_NAVY)
            c.circle(cx, cy, 3.2, stroke=True, fill=True)
        else:
            c.rgb_fill(*C_TEAL)
            c.square(cx, cy, 2.8, stroke=True, fill=True)
        if met in ("Au", "Re", "Ir") and fac == "211":
            c.rgb_fill(*C_DARK)
            if met == "Au":
                dx, dy, al = 3.0, -14.0, "center"
            elif met == "Ir":
                dx, dy, al = 6.0, -11.5, "left"
            else:
                dx, dy, al = 5.0, -3.0, "left"
            c.text(cx + dx, cy + dy, f"{met}(211)", size=5.8, bold=True, align=al)
    c.unclip()

    # Stats box top-left
    cv = d24["part1_catalysis_cv_bootstrap"]["cv_models"]
    c.rgb_fill(1, 1, 1)
    c.rgb_stroke(*C_LGRAY)
    c.lw(0.6)
    c.rect(ax + 4.0, ay + ah - 46.0, 110.0, 42.0, stroke=True, fill=True)
    c.rgb_fill(*C_NAVY)
    c.circle(ax + 11.0, ay + ah - 11.0, 2.7, stroke=False, fill=True)
    c.rgb_fill(*C_DARK)
    c.text(ax + 17.0, ay + ah - 13.5, "M3 (111) flat (CN=9)", size=5.9)
    c.rgb_fill(*C_TEAL)
    c.square(ax + 11.0, ay + ah - 21.0, 2.4, stroke=False, fill=True)
    c.rgb_fill(*C_DARK)
    c.text(ax + 17.0, ay + ah - 23.5, "M3 (211) step (CN=7)", size=5.9)
    c.rgb_fill(*C_NAVY)
    c.text(ax + 8.0, ay + ah - 33.5, f"LOSO: {cv['M3_CN_x_hd']['loso_cv_rms_ev']:.3f} vs {cv['M0_classical']['loso_cv_rms_ev']:.3f} eV", size=5.8, bold=True)
    c.text(ax + 8.0, ay + ah - 42.0, f"LOMO: {cv['M3_CN_x_hd']['lomo_cv_rms_ev']:.3f} eV (dBIC=+14.4)", size=5.8, bold=True)

    # Frame & ticks (a)
    c.lw(0.9)
    c.rgb_stroke(*C_DARK)
    c.rect(ax, ay, aw, ah, stroke=True, fill=False)
    c.rgb_fill(*C_DARK)
    for tv in (-0.5, 0.0, 0.5, 1.0, 1.5):
        x = px_a(tv)
        c.line(x, ay, x, ay - 3.0)
        c.text(x, ay - 11.0, f"{tv:.1f}", size=6.8, align="center")
        y = py_a(tv)
        c.line(ax, y, ax - 3.0, y)
        c.text(ax - 5.0, y - 2.3, f"{tv:.1f}", size=6.8, align="right")
    c.text(ax + aw * 0.5, ay - 23.0, "DFT 0.50 E_O* Proxy (eV)", size=7.6, bold=True, align="center")
    c.text(14.0, ay + ah * 0.5, "Predicted 0.50 E_O* (eV)", size=7.6, bold=True, align="center", rotate=90.0)
    c.text(ax, ay + ah + 7.0, "(a) Unseen SUNCAT RPBE Parity (N = 20 Surfaces)", size=8.0, bold=True)

    # === PANEL (b): 4d -> 5d Decoupling Across Facets CN = 9 -> 8 -> 7 ===
    bx, by, bw, bh = 292.0, 36.0, 200.0, 156.0
    # X-axis runs CN = 9 (flat 111) -> 8 (100) -> 7 (stepped 211) left-to-right
    yd0, yd1 = -0.38, 0.48

    def px_b(cn: float) -> float:
        return bx + (9.25 - cn) / 2.5 * bw

    def py_b(val: float) -> float:
        return by + (val - yd0) / (yd1 - yd0) * bh

    # Grid & zero line
    c.lw(0.4)
    c.rgb_stroke(*C_LGRAY)
    for yv in (-0.3, -0.2, -0.1, 0.0, 0.1, 0.2, 0.3, 0.4):
        c.line(bx, py_b(yv), bx + bw, py_b(yv))
    c.lw(0.9)
    c.dash([3.0, 2.5])
    c.rgb_stroke(*C_DARK)
    c.line(bx, py_b(0.0), bx + bw, py_b(0.0))
    c.dash(None)

    pair_styles = {
        "Ag->Au": (C_GOLD,   "Ag->Au (hd=0.0, 100% immune)", +0.025),
        "Pd->Pt": (C_BLUE,   "Pd->Pt (hd=0.1)", +0.015),
        "Rh->Ir": (C_ORANGE, "Rh->Ir (hd=0.2)", -0.045),
        "Ru->Os": (C_RED,    "Ru->Os (hd=0.3, sign flip)", -0.055),
    }
    for p in d22["blind_facet_predictions"]:
        name = p["pair"]
        col, lbl, yoff = pair_styles[name]
        d = p["pred_decouple_ev"]
        pts = [(px_b(9.0), py_b(d["111"])), (px_b(8.0), py_b(d["100"])), (px_b(7.0), py_b(d["211"]))]
        c.lw(1.9 if name == "Ag->Au" else 1.5)
        c.rgb_stroke(*col)
        c.polyline(pts)
        for x, y in pts:
            c.rgb_fill(*col)
            c.rgb_stroke(*C_DARK)
            c.lw(0.6)
            c.circle(x, y, 3.2, stroke=True, fill=True)
        # End label neatly placed near CN=7 or middle
        if name == "Ag->Au":
            c.rgb_fill(*C_GOLD)
            c.text(px_b(8.0), py_b(d["100"]) + 8.0, "Ag->Au (hd=0): +0.373 eV invariant", size=6.3, bold=True, align="center")
        elif name == "Pd->Pt":
            c.rgb_fill(*C_BLUE)
            c.text(px_b(7.0) + 4.0, py_b(d["211"]) + 12.5, "Pd->Pt (hd=0.1)", size=6.1, bold=True, align="right")
        elif name == "Rh->Ir":
            c.rgb_fill(*C_ORANGE)
            c.text(px_b(7.0) + 4.0, py_b(d["211"]) - 12.5, "Rh->Ir (hd=0.2)", size=6.1, bold=True, align="right")
        elif name == "Ru->Os":
            c.rgb_fill(*C_RED)
            c.text(px_b(7.35), py_b(d["211"]) - 11.0, "Ru->Os (hd=0.3): sign flip!", size=6.1, bold=True, align="center")

    # Frame & ticks (b)
    c.lw(0.9)
    c.rgb_stroke(*C_DARK)
    c.rect(bx, by, bw, bh, stroke=True, fill=False)
    c.rgb_fill(*C_DARK)
    for cn, lbl in [(9.0, "(111) CN=9"), (8.0, "(100) CN=8"), (7.0, "(211) CN=7")]:
        x = px_b(cn)
        c.line(x, by, x, by - 3.0)
        c.text(x, by - 11.5, lbl, size=6.7, bold=True, align="center")
    for yv in (-0.3, -0.2, -0.1, 0.0, 0.1, 0.2, 0.3, 0.4):
        y = py_b(yv)
        c.line(bx, y, bx - 3.0, y)
        c.text(bx - 5.0, y - 2.3, f"{yv:+.1f}" if abs(yv) > 1e-6 else "0.0", size=6.7, align="right")
    c.text(bx + bw * 0.5, by - 23.0, "Surface Facet & Coordination Number CN", size=7.6, bold=True, align="center")
    c.text(260.0, by + bh * 0.5, "4d -> 5d Decoupling Shift (eV)", size=7.6, bold=True, align="center", rotate=90.0)
    c.text(bx, by + bh + 7.0, "(b) Step-Edge Quenching vs. Closed-d10 Immunity", size=8.0, bold=True)

    c.save(PAPER_DIR / "fig3_sabatier_geometry_universality.pdf")


def main() -> None:
    PAPER_DIR.mkdir(parents=True, exist_ok=True)
    make_fig1()
    make_fig2()
    make_fig3()
    for fn in (
        "fig1_pade_hierarchy_and_ionization.pdf",
        "fig2_law4b_cohesion_collapse.pdf",
        "fig3_sabatier_geometry_universality.pdf",
    ):
        p = PAPER_DIR / fn
        print(f"Generated {p} ({p.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
