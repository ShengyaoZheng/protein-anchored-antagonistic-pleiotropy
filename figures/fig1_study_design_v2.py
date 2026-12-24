import numpy as np
import pandas as pd
from pathlib import Path
from matplotlib.patches import Circle, Polygon, PathPatch, Ellipse
from matplotlib.path import Path as MPath
from fig_common import (mm_figure, save_figure, DATA_DIR, BASE,
                        BLUE, MBLUE, LBLUE, RED, GREY, LGREY, INK, MIDGREY, BG_GREY)

OUTD = BASE / "out"
s0 = pd.read_csv(OUTD / "stage0_scan_summary.tsv", sep="\t").iloc[0]
n_prot = int(s0.n_proteins)
n_phen = int(s0.n_phenotypes)
n_tests = int(s0.n_tests)

disc = pd.read_csv(OUTD / "stage1_discordant_by_protein.tsv", sep="\t")
pc, nc = disc.n_pos.to_numpy(int), disc.n_neg.to_numpy(int)
n_disc = len(disc)
n_33 = int(((pc >= 3) & (nc >= 3)).sum())
n_55 = int(((pc >= 5) & (nc >= 5)).sum())
n_strong = len(pd.read_csv(OUTD / "stage1_coloc_pair_table.tsv", sep="\t"))

main = pd.read_csv(OUTD / "stage5_main_table.tsv", sep="\t")
sec = pd.read_csv(OUTD / "stage5_secondary_table.tsv", sep="\t")
exc = pd.read_csv(OUTD / "stage5_exclusions.tsv", sep="\t")
m_anch = sorted(main[main.tier == "anchor"].symbol.unique().tolist())
m_ctrl = sorted(main[main.tier == "control"].symbol.unique().tolist())
n_cand = main.symbol.nunique()
n_edge = len(main)
s3_df = pd.read_csv(OUTD / "stage3_summary.tsv", sep="\t")
n_deep_prot = int(s3_df.symbol.nunique())
n_deep_edge = len(s3_df)
prim_line2 = f"{len(m_anch)} anchors + {len(m_ctrl)} ref. controls" if len(m_ctrl) else f"{len(m_anch)} anchors"

sec_names = sorted(sec.symbol.unique().tolist())
sec_lab = ", ".join(sec_names) if len(", ".join(sec_names)) < 16 else f"{len(sec_names)} proteins"
exc_np = int(exc.symbol.nunique()) if "symbol" in exc else 0

n1s = []
for f in sorted((DATA_DIR / "coloc_input_24").glob("*.tsv.gz"))[:6]:
    try:
        n1s.append(pd.read_csv(f, sep="\t", usecols=["n1"]).n1.mean())
    except Exception:
        pass
n_exp_str = f"n ≈ {int(np.median(n1s) // 100) * 100:,}" if n1s else "UKB-PPP sample"

W_MM, H_MM = 119.0, 188.0
KY = W_MM / H_MM
fig = mm_figure(W_MM, H_MM)
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, 1)
ax.set_ylim(0, 1)
ax.axis("off")


def circ(cx, cy, r, **kw):
    return Ellipse((cx, cy), width=2 * r, height=2 * r * KY, **kw)


def person(cx, cy, s, color):
    ax.add_patch(circ(cx, cy + 0.62 * s * KY, 0.21 * s, facecolor=color, edgecolor="none", zorder=4))
    body = [(-0.38, -0.36), (0.38, -0.36), (0.38, 0.06), (0.31, 0.22), (0.16, 0.30),
            (-0.16, 0.30), (-0.31, 0.22), (-0.38, 0.06)]
    ax.add_patch(Polygon([(cx + a * s, cy + b * s * KY) for a, b in body], closed=True, facecolor=color, edgecolor="none", zorder=4))


def ribbon(p0, p1, c1, c2, w_pt, color, z=1):
    t = np.linspace(0, 1, 140)
    mt = 1 - t
    x = mt**3 * p0[0] + 3 * mt**2 * t * c1[0] + 3 * mt * t**2 * c2[0] + t**3 * p1[0]
    y = mt**3 * p0[1] + 3 * mt**2 * t * c1[1] + 3 * mt * t**2 * c2[1] + t**3 * p1[1]
    ax.add_patch(PathPatch(MPath(list(zip(x, y))), facecolor="none", edgecolor=color,
                           linewidth=w_pt, capstyle="round", joinstyle="round", zorder=z))


def badge(cx, cy, r, fc, ec, lw=1.4):
    ax.add_patch(circ(cx, cy, r, facecolor=fc, edgecolor="white", linewidth=2.4, zorder=6))
    ax.add_patch(circ(cx, cy, r, facecolor=fc, edgecolor=ec, linewidth=lw, zorder=7))


def icon_funnel(cx, cy, s, col=BLUE):
    pts = [(-0.40, 0.32), (0.40, 0.32), (0.11, -0.04), (0.11, -0.34), (-0.11, -0.24), (-0.11, -0.04)]
    ax.add_patch(Polygon([(cx + a * s, cy + b * s * KY) for a, b in pts], closed=True, facecolor="none", edgecolor=col, linewidth=1.3, joinstyle="round", zorder=8))


def icon_split(cx, cy, s):
    ax.plot([cx, cx], [cy - 0.36 * s * KY, cy + 0.04 * s * KY], color=BLUE, lw=1.3, zorder=8)
    for sgn, col in [(-1, BLUE), (1, RED)]:
        ax.annotate("", xy=(cx + sgn * 0.32 * s, cy + 0.34 * s * KY), xytext=(cx, cy + 0.04 * s * KY),
                    arrowprops=dict(arrowstyle="-|>", color=col, lw=1.3, mutation_scale=7), zorder=8)


def icon_coloc(cx, cy, s):
    ax.add_patch(circ(cx - 0.15 * s, cy, 0.27 * s, facecolor="none", edgecolor=BLUE, lw=1.3, zorder=8))
    ax.add_patch(circ(cx + 0.15 * s, cy, 0.27 * s, facecolor="none", edgecolor=GREY, lw=1.3, zorder=8))
    ax.add_patch(circ(cx, cy, 0.075 * s, facecolor=RED, edgecolor="none", zorder=9))


def icon_anchor(cx, cy, s):
    ax.add_patch(circ(cx, cy + 0.29 * s * KY, 0.10 * s, facecolor="none", edgecolor="white", lw=1.2, zorder=8))
    ax.plot([cx, cx], [cy - 0.26 * s * KY, cy + 0.19 * s * KY], color="white", lw=1.3, zorder=8)
    ax.plot([cx - 0.20 * s, cx + 0.20 * s], [cy + 0.06 * s * KY, cy + 0.06 * s * KY], color="white", lw=1.2, zorder=8)
    th = np.linspace(np.pi, 2 * np.pi, 40)
    ax.plot(cx + 0.31 * s * np.cos(th), cy + (-0.10 + 0.26 * np.sin(th)) * s * KY, color="white", lw=1.3, zorder=8)


def icon_ivw(cx, cy, s):
    ax.plot([cx - 0.30 * s, cx + 0.30 * s], [cy - 0.26 * s * KY, cy + 0.28 * s * KY], color=BLUE, lw=1.2, zorder=8)
    for dx, dy in [(-0.22, 0.05), (-0.04, -0.12), (0.15, 0.14)]:
        ax.add_patch(circ(cx + dx * s, cy + dy * s * KY, 0.068 * s, facecolor="white", edgecolor=BLUE, lw=0.9, zorder=8))


def icon_slider(cx, cy, s):
    for dy, px in [(0.22, -0.15), (0.0, 0.20), (-0.22, -0.05)]:
        ax.plot([cx - 0.34 * s, cx + 0.34 * s], [cy + dy * s * KY, cy + dy * s * KY], color=GREY, lw=1.0, zorder=8)
        ax.add_patch(circ(cx + px * s, cy + dy * s * KY, 0.078 * s, facecolor="white", edgecolor=BLUE, lw=1.1, zorder=9))


def icon_mvmr(cx, cy, s):
    for dy in [-0.26, 0.0, 0.26]:
        ax.annotate("", xy=(cx + 0.34 * s, cy), xytext=(cx - 0.34 * s, cy + dy * s * KY),
                    arrowprops=dict(arrowstyle="->", color=BLUE, lw=1.1, mutation_scale=6), zorder=8)


def icon_rep(cx, cy, s):
    ax.annotate("", xy=(cx + 0.34 * s, cy), xytext=(cx - 0.34 * s, cy),
                arrowprops=dict(arrowstyle="<->", color=MIDGREY, lw=1.1, mutation_scale=6), zorder=8)
    for dx, col in [(-0.14, BLUE), (0.14, RED)]:
        ax.add_patch(circ(cx + dx * s, cy, 0.085 * s, facecolor=col, edgecolor="white", lw=0.5, zorder=9))


def icon_pill(cx, cy, s):
    ax.plot([cx - 0.22 * s, cx + 0.22 * s], [cy - 0.18 * s * KY, cy + 0.18 * s * KY], color=BLUE, lw=7.5, solid_capstyle="round", zorder=8)
    ax.plot([cx - 0.22 * s, cx + 0.22 * s], [cy - 0.18 * s * KY, cy + 0.18 * s * KY], color="white", lw=5.2, solid_capstyle="round", zorder=9)
    ax.plot([cx - 0.22 * s, cx - 0.01 * s], [cy - 0.18 * s * KY, cy - 0.01 * s * KY], color=BLUE, lw=5.2, solid_capstyle="round", zorder=10)


ax.text(0.22, 0.974, "EXPOSURE COHORT", fontsize=7.6, fontweight="bold", color=INK, ha="center", va="center")
ax.text(0.22, 0.946, "UKB-PPP proteomics", fontsize=9.5, fontweight="bold", color=INK, ha="center", va="center")
ax.text(0.22, 0.920, f"{n_prot:,} proteins · {n_exp_str}", fontsize=8, color=INK, ha="center", va="center")
ax.text(0.78, 0.974, "OUTCOME COHORT", fontsize=7.6, fontweight="bold", color=INK, ha="center", va="center")
ax.text(0.78, 0.946, "FinnGen R12", fontsize=9.5, fontweight="bold", color=INK, ha="center", va="center")
ax.text(0.78, 0.920, f"{n_phen:,} phenotypic endpoints", fontsize=8, color=INK, ha="center", va="center")

for r in range(3):
    for c in range(7):
        person(0.12 + c * 0.0335, 0.874 - r * 0.0225, 0.021, BLUE if (r + c) % 3 else MBLUE)
        person(0.68 + c * 0.0335, 0.874 - r * 0.0225, 0.021, GREY if (r + c) % 3 else LGREY)

N1 = (0.40, 0.742)
N2 = (0.57, 0.612)
N3 = (0.43, 0.482)
N4 = (0.33, 0.346)
ribbon((0.22, 0.810), N1, (0.24, 0.792), (0.33, 0.758), 9, "#EEF1F5")
ribbon((0.78, 0.810), N1, (0.76, 0.790), (0.53, 0.758), 9, "#ECEEF1")
ax.plot([0.22, N1[0]], [0.808, N1[1]], color=BLUE, lw=1.0, zorder=2)
ax.plot([0.78, N1[0]], [0.808, N1[1]], color=GREY, lw=1.0, zorder=2)

segs = [
    (N1, N2, (0.32, 0.685), (0.63, 0.670)),
    (N2, N3, (0.64, 0.560), (0.34, 0.540)),
    (N3, N4, (0.39, 0.435), (0.33, 0.395)),
]
for p0, p1, c1, c2 in segs:
    ribbon(p0, p1, c1, c2, 10, "#EEF2F6", z=1)
    ribbon(p0, p1, c1, c2, 1.4, MBLUE, z=2)
    t = 0.5
    mt = 1 - t
    x = mt**3 * p0[0] + 3 * mt**2 * t * c1[0] + 3 * mt * t**2 * c2[0] + t**3 * p1[0]
    y = mt**3 * p0[1] + 3 * mt**2 * t * c1[1] + 3 * mt * t**2 * c2[1] + t**3 * p1[1]
    ax.add_patch(circ(x, y, 0.0055, facecolor="white", edgecolor=BLUE, lw=1.0, zorder=4))

badge(*N1, 0.034, "white", BLUE)
icon_funnel(*N1, 0.052)
ax.text(N1[0] - 0.056, N1[1] + 0.012, f"{n_tests:,} cis-MR tests", fontsize=9.3, fontweight="bold", color=INK, ha="right", va="center")
ax.text(N1[0] - 0.056, N1[1] - 0.015, f"{n_prot:,} proteins × {n_phen:,}", fontsize=7.8, color=INK, ha="right", va="center")

badge(*N2, 0.034, "white", BLUE)
icon_split(*N2, 0.052)
ax.text(N2[0] + 0.054, N2[1] + 0.021, f"{n_disc} discordant proteins", fontsize=9.3, fontweight="bold", color=INK, ha="left", va="center")
ax.text(N2[0] + 0.054, N2[1] - 0.004, "opposite signs, q < 0.05", fontsize=7.8, color=INK, ha="left", va="center")
ax.text(N2[0] + 0.054, N2[1] - 0.027, f"{n_33} ≥3/≥3 · {n_55} ≥5/≥5", fontsize=7.8, color=INK, ha="left", va="center")

badge(*N3, 0.034, "white", BLUE)
icon_coloc(*N3, 0.052)
ax.text(N3[0] - 0.056, N3[1] + 0.012, f"{n_strong} colocalized proteins", fontsize=9.3, fontweight="bold", color=INK, ha="right", va="center")
ax.text(N3[0] - 0.056, N3[1] - 0.015, "H4 ≥ 0.80 in both directions", fontsize=7.8, color=INK, ha="right", va="center")

badge(*N4, 0.036, BLUE, BLUE)
icon_anchor(*N4, 0.055)
ax.text(N4[0] + 0.052, N4[1] + 0.011, f"{n_deep_prot} proteins · {n_deep_edge} edges", fontsize=9.4, fontweight="bold", color=INK, ha="left", va="center")
ax.text(N4[0] + 0.052, N4[1] - 0.016, "deeply tested panel", fontsize=7.9, color=INK, ha="left", va="center")

sec_nedges = len(sec)
sec_eline = f"{sec_nedges} edge" + ("s" if sec_nedges != 1 else "")
endpoints = [
    (0.19, 0.224, BLUE, "white", "Primary panel", prim_line2, f"{n_edge} edges"),
    (0.50, 0.224, MBLUE, "white", "Secondary", sec_lab, sec_eline),
    (0.81, 0.224, GREY, "white", "Excluded", f"{exc_np} proteins", f"{len(exc)} edges"),
]
for idx_b, (tx, ty, col, fc, h1, h2, h3) in enumerate(endpoints):
    dx0 = (idx_b - 1) * 0.013
    sx, sy = N4[0] + dx0, N4[1] - 0.034
    ex, ey = tx, ty + 0.032
    ribbon((sx, sy), (ex, ey), (sx + (ex - sx) * 0.22, sy - 0.040), (ex - (ex - sx) * 0.12, ey + 0.038), 5, "#EEF1F5", z=1)
    badge(tx, ty, 0.028, fc, col, lw=1.4)
    if h1 == "Primary panel":
        ax.add_patch(circ(tx - 0.007, ty + 0.007 * KY, 0.0048, facecolor=RED, edgecolor="none", zorder=8))
        ax.add_patch(circ(tx + 0.007, ty - 0.007 * KY, 0.0048, facecolor=BLUE, edgecolor="none", zorder=8))
        ax.annotate("", xy=(tx + 0.012, ty + 0.012 * KY), xytext=(tx - 0.012, ty - 0.012 * KY),
                    arrowprops=dict(arrowstyle="<->", color=col, lw=1.1, mutation_scale=6), zorder=7)
    elif h1 == "Secondary":
        ax.plot([tx], [ty], marker="D", markersize=5.5, markerfacecolor=col, markeredgecolor="none", zorder=8)
    else:
        ax.plot([tx - 0.007, tx + 0.007], [ty - 0.007 * KY, ty + 0.007 * KY], color=col, lw=1.3, zorder=8)
        ax.plot([tx - 0.007, tx + 0.007], [ty + 0.007 * KY, ty - 0.007 * KY], color=col, lw=1.3, zorder=8)
    ax.text(tx, ty - 0.042, h1, fontsize=8.8, fontweight="bold", color=INK, ha="center", va="center")
    ax.text(tx, ty - 0.065, h2, fontsize=8, color=INK, ha="center", va="center")
    ax.text(tx, ty - 0.087, h3, fontsize=7.8, color=INK, ha="center", va="center")

ax.text(0.02, 0.100, "DEEP-PANEL LAYERS", fontsize=7.4, fontweight="bold", color=INK, ha="left", va="center")
ax.plot([0.21, 0.95], [0.100, 0.100], color=LGREY, lw=0.7, zorder=1)

xs = [0.105, 0.263, 0.421, 0.579, 0.737, 0.895]
labels = [("cis-MR &", "Steiger"), ("ABF &", "SuSiE"), ("p12 prior", "range"), ("MVMR", "adjustment"), ("Pan-UKB &", "R13"), ("Drug", "targets")]
icons = [icon_ivw, lambda x, y, s: icon_coloc(x, y, s), icon_slider, icon_mvmr, icon_rep, icon_pill]
for x, lab, ic in zip(xs, labels, icons):
    ax.add_patch(circ(x, 0.068, 0.024, facecolor="white", edgecolor=BLUE, linewidth=1.1, zorder=6))
    ic(x, 0.068, 0.040)
    ax.text(x, 0.030, lab[0], fontsize=7.8, color=INK, ha="center", va="center")
    ax.text(x, 0.012, lab[1], fontsize=7.8, color=INK, ha="center", va="center")

save_figure(fig, "Fig1_StudyDesign_v2")
