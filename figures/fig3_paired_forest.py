import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle
from matplotlib.transforms import blended_transform_factory
from fig_common import (mm_figure, save_figure, BASE, BLUE, RED, GREY, INK, MIDGREY, ZERO,
                        fmt_p, trait_label, main_table_ordered, effect_axis_name)

M = main_table_ordered()
xlab_long, _, _ = effect_axis_name()
syms = list(dict.fromkeys(M.symbol.tolist()))
anchor_set = set(M[M.tier == "anchor"].symbol)
anchors = [s for s in syms if s in anchor_set]
controls = [s for s in syms if s not in anchor_set]
h4_col = "abf_h4" if "abf_h4" in M.columns else ("h4_abf" if "h4_abf" in M.columns else None)

all_lo = float((M.beta_r12 - 1.96 * M.se_r12).min())
all_hi = float((M.beta_r12 + 1.96 * M.se_r12).max())
XMIN = min(-3.6, np.floor(all_lo * 2) / 2 - 0.1)
XMAX = max(3.5, np.ceil(all_hi * 2) / 2 + 0.1)

fig = mm_figure(119, 128)
YBOT, H = 0.10, 0.79
AXL_X = 0.41
axl = fig.add_axes([0.0, YBOT, AXL_X, H])
ax = fig.add_axes([AXL_X + 0.01, YBOT, 0.25, H])
axt = fig.add_axes([0.695, YBOT, 0.30, H])

y_cursor = 0.0
Y = []
headers = []
bands = []
pair_mid = []
row_ptr = 0
for grp, gname in [(anchors, "Anchors (primary panel)"), (controls, "Biological reference controls")]:
    if not grp:
        continue
    headers.append((y_cursor - 0.32, gname))
    y_cursor -= 1.14
    for s in grp:
        sub = M[M.symbol == s]
        idxs = sub.index.tolist()
        y0s = []
        for _ in range(len(sub)):
            Y.append(y_cursor)
            y0s.append(y_cursor)
            y_cursor -= 0.94
        yc = float(np.mean(y0s))
        half = (y0s[0] - y0s[-1]) / 2 + 0.47
        bands.append((yc - half, yc + half))
        pair_mid.append(yc)
        y_cursor -= 0.48
    row_ptr += len(grp)

ymin = y_cursor + 0.40
ymax = 0.45
for a in (axl, ax, axt):
    a.set_ylim(ymin, ymax)

for k, (y0b, y1b) in enumerate(bands):
    fc = "#F4F5F7" if k % 2 == 0 else "white"
    ax.add_patch(Rectangle((XMIN, y0b), XMAX - XMIN, y1b - y0b, facecolor=fc, edgecolor="none", zorder=0))
    axt.add_patch(Rectangle((0, y0b), 1, y1b - y0b, facecolor=fc, edgecolor="none", zorder=0))

if len(headers) > 1:
    for a in (ax, axt):
        a.axhline(headers[1][0] + 0.42, color=GREY, lw=0.5, ls=(0, (2, 2)), zorder=1)

for i, r in M.iterrows():
    yv = Y[i]
    b, se = float(r.beta_r12), float(r.se_r12)
    lo, hi = b - 1.96 * se, b + 1.96 * se
    col = BLUE if b < 0 else RED
    ax.plot([max(lo, XMIN), min(hi, XMAX)], [yv, yv], color=col, lw=1.2, zorder=3, solid_capstyle="round")
    if lo >= XMIN:
        ax.plot([lo, lo], [yv - 0.17, yv + 0.17], color=col, lw=0.85, zorder=3)
    if hi <= XMAX:
        ax.plot([hi, hi], [yv - 0.17, yv + 0.17], color=col, lw=0.85, zorder=3)
    ax.scatter(b, yv, s=23, marker="o", facecolor=col, edgecolor="white", linewidth=0.45, zorder=4)
    axl.text(0.985, yv, f"{r.symbol} · {trait_label(r.pheno_r12)}",
             transform=blended_transform_factory(axl.transAxes, axl.transData), fontsize=7.2, fontweight="bold" if r.symbol in anchor_set else "normal",
             color=INK, ha="right", va="center")
    axt.text(0.12, yv, f"{int(r.k)}", fontsize=7.8, color=INK, ha="center", va="center")
    hv = float(r[h4_col]) if h4_col and pd.notna(r[h4_col]) else float("nan")
    axt.text(0.44, yv, f"{hv:.3f}" if pd.notna(hv) else "—", fontsize=7.8, color=INK, ha="center", va="center")
    axt.text(0.98, yv, fmt_p(float(r.p_r12)), fontsize=7.8, color=INK, ha="right", va="center")

for hy, htxt in headers:
    axl.text(0.03, hy, htxt, transform=blended_transform_factory(axl.transAxes, axl.transData), fontsize=8.1, fontweight="bold", color=INK, va="center")

hpos = headers[0][0] if headers else ymax - 0.5
axt.text(0.12, hpos, "k", fontsize=8, fontweight="bold", color=INK, ha="center", va="center")
axt.text(0.44, hpos, "H4", fontsize=8, fontweight="bold", color=INK, ha="center", va="center")
axt.text(0.98, hpos, "P", fontsize=8, fontweight="bold", color=INK, ha="right", va="center")

ax.axvline(0, color=ZERO, lw=0.75, ls=(0, (3, 2)), zorder=2)
ax.set_xlim(XMIN, XMAX)
ax.set_yticks([])
xt = [v for v in range(int(np.ceil(XMIN)), int(np.floor(XMAX)) + 1) if -3 <= v <= 3]
ax.set_xticks(xt)
ax.spines[["top", "right", "left"]].set_visible(False)
ax.tick_params(axis="x", labelsize=7.8, length=2.4, colors=INK)
ax.set_xlabel(xlab_long, fontsize=7.9, labelpad=3, color=INK)
axl.axis("off")
axt.axis("off")

ax.text(XMIN + 0.03 * (XMAX - XMIN), hpos, "← Protective", fontsize=7.5, fontweight="bold", color=INK, ha="left", va="center", bbox=dict(boxstyle="square,pad=0.18", facecolor="white", edgecolor="none"), zorder=20)
ax.text(XMAX - 0.03 * (XMAX - XMIN), hpos, "Risk →", fontsize=7.5, fontweight="bold", color=INK, ha="right", va="center", bbox=dict(boxstyle="square,pad=0.18", facecolor="white", edgecolor="none"), zorder=20)

save_figure(fig, "Fig3_PairedForest")
