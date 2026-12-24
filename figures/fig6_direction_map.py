import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle
from matplotlib.transforms import blended_transform_factory
from fig_common import mm_figure, save_figure, BASE, BLUE, RED, GREY, LGREY, INK, ZERO, trait_label, main_table_ordered

M = main_table_ordered()
T = pd.read_csv(BASE / "out/stage5_tractability65.tsv", sep="\t")
nt = dict(zip(T.symbol, T.n_drugs))
ms = dict(zip(T.symbol, T.max_stage.astype(str))) if "max_stage" in T.columns else {}

STAGE_RANK = [("APPROVAL", "Approved"), ("PHASE_4", "Ph4"), ("PHASE_3_4", "Ph3–4"), ("PHASE_3", "Ph3"),
              ("PHASE_2_3", "Ph2–3"), ("PHASE_2", "Ph2"), ("PHASE_1_2", "Ph1–2"), ("PHASE_1", "Ph1"),
              ("PRECLINICAL", "preclin.")]


def top_stage(s):
    toks = {t.strip() for t in str(s).split(",")}
    for key, lab in STAGE_RANK:
        if key in toks:
            return lab
    return "—" if not s or s == "nan" else str(s)[:8]


xlab_short = "log odds ratio (95% CI)"
if M.pheno_r12.isin(["BMI_IRN", "HEIGHT_IRN", "WEIGHT_IRN"]).any():
    xlab_short = "effect estimate β (95% CI)"

syms = list(dict.fromkeys(M.symbol.tolist()))
n_pairs = len(syms)

fig = mm_figure(119, max(128, 18 * n_pairs + 34))
YBOT, H = 0.10, 0.79
axl = fig.add_axes([0.0, YBOT, 0.43, H])
ax = fig.add_axes([0.43, YBOT, 0.215, H])
axa = fig.add_axes([0.652, YBOT, 0.16, H])
axd = fig.add_axes([0.815, YBOT, 0.17, H])

y = 0.0
Y = []
ycur = 0.0
ymids = []
for g in range(n_pairs):
    ys = []
    for j in range(2):
        Y.append(ycur)
        ys.append(ycur)
        ycur -= 1.0
    ymids.append((ys[0] + ys[1]) / 2)
    ycur -= 0.55
ymin, ymax = ycur + 0.70, 2.2
for a in (axl, ax, axa, axd):
    a.set_ylim(ymin, ymax)

XMIN, XMAX = -3.4, 3.4
for g, yc in enumerate(ymids):
    fc = "#F4F5F7" if g % 2 == 0 else "white"
    for a in (ax, axa, axd):
        x0r = XMIN if a is ax else 0.0
        wr = (XMAX - XMIN) if a is ax else 1.0
        a.add_patch(Rectangle((x0r, yc - 1.22), wr, 2.44, facecolor=fc, edgecolor="none", zorder=0))

for g, sym in enumerate(syms):
    sub = M[M.symbol == sym].reset_index(drop=True)
    n = int(nt.get(sym, 0))
    stg = top_stage(ms.get(sym, ""))
    for j in range(min(2, len(sub))):
        r = sub.iloc[j]
        yv = Y[g * 2 + j]
        b, se = float(r.beta_r12), float(r.se_r12)
        lo, hi = b - 1.96 * se, b + 1.96 * se
        neg = b < 0
        col = BLUE if neg else RED
        ax.plot([max(lo, XMIN), min(hi, XMAX)], [yv, yv], color=col, lw=1.2, zorder=3, solid_capstyle="round")
        if lo >= XMIN:
            ax.plot([lo, lo], [yv - 0.17, yv + 0.17], color=col, lw=0.85, zorder=3)
        if hi <= XMAX:
            ax.plot([hi, hi], [yv - 0.17, yv + 0.17], color=col, lw=0.85, zorder=3)
        ax.scatter(b, yv, s=24, marker="o", facecolor=col, edgecolor="white", linewidth=0.45, zorder=4)
        axa.text(0.5, yv, "Activate ↑" if neg else "Inhibit ↓", fontsize=7.8, fontweight="bold", color=INK, ha="center", va="center")
        axl.text(0.98, yv, f"{r.symbol} · {trait_label(r.pheno_r12)}", transform=blended_transform_factory(axl.transAxes, axl.transData), fontsize=6.9,
                 color=INK, fontweight="bold" if r.tier == "anchor" else "normal", ha="right", va="center")

    yc = ymids[g]
    axd.plot([0.08, 0.58], [yc + 0.20, yc + 0.20], color=LGREY, lw=2.4, solid_capstyle="round", zorder=2)
    if n > 0:
        frac = min(n, 10) / 10.0
        axd.plot([0.08, 0.08 + 0.50 * frac], [yc + 0.20, yc + 0.20], color=BLUE, lw=2.4, solid_capstyle="round", zorder=3)
    lab = f"{n} · {stg}" if n > 0 else "0"
    axd.text(0.33, yc - 0.36, lab, fontsize=7.8, fontweight="bold" if n > 0 else "normal", color=INK, ha="center", va="center")

hy = 1.15
ax.axvline(0, color=ZERO, lw=0.75, ls=(0, (3, 2)), zorder=2)
ax.set_xlim(XMIN, XMAX)
ax.set_yticks([])
ax.set_xticks([-2, -1, 0, 1, 2])
ax.spines[["top", "right", "left"]].set_visible(False)
ax.tick_params(axis="x", labelsize=7.8, length=2.4, colors=INK)
ax.set_xlabel(xlab_short, fontsize=8.0, labelpad=3, color=INK)

ax.text(XMIN + 0.1, hy, "← Protective", fontsize=7.3, fontweight="bold", color=INK, ha="left", va="center", bbox=dict(boxstyle="square,pad=0.18", facecolor="white", edgecolor="none"), zorder=20)
ax.text(XMAX - 0.1, hy, "Risk →", fontsize=7.3, fontweight="bold", color=INK, ha="right", va="center", bbox=dict(boxstyle="square,pad=0.18", facecolor="white", edgecolor="none"), zorder=20)
axa.text(0.5, hy, "Implied\nmodulation", fontsize=7.1, fontweight="bold", color=INK, ha="center", va="center", linespacing=1.15)
axd.text(0.5, hy, "Drug candidates\nand top stage", fontsize=7.0, fontweight="bold", color=INK, ha="center", va="center", linespacing=1.15)

for a in (axl, axa, axd):
    a.axis("off")

save_figure(fig, "Fig6_DirectionIntervention_v2")
