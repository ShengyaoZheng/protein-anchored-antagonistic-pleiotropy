import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle
from matplotlib.transforms import blended_transform_factory
from fig_common import mm_figure, save_figure, BASE, BLUE, RED, GREY, INK, MIDGREY, ZERO, fmt_p

OUTD = BASE / "out"
D = pd.read_csv(OUTD / "stage4b_panukb_replication.tsv", sep="\t")
M = pd.read_csv(OUTD / "stage5_main_table.tsv", sep="\t")
p4c_path = OUTD / "stage4c_efemp1_labour_summary.tsv"
C63 = pd.read_csv(p4c_path, sep="\t") if p4c_path.exists() else pd.DataFrame(columns=D.columns)

pan_labs = dict(zip(zip(D.symbol, D.role), D["endpoint"].astype(str)))
SHORT_PAN = {
    "O63 prolonged labour (long labour proxy)": "prolonged labour (O63)",
    "N80 endometriosis": "endometriosis (N80)",
    "E28 ovarian dysfunction (PCOS proxy)": "ovarian dysfunction (E28)",
    "E10 type 1 diabetes": "type 1 diabetes (E10)",
    "K51 ulcerative colitis (proctitis proxy)": "ulcerative colitis (K51)",
    "K51 ulcerative colitis": "ulcerative colitis (K51)",
    "D25 uterine leiomyoma": "uterine leiomyoma (D25)",
    "K40 inguinal hernia": "inguinal hernia (K40)",
    "H60 otitis externa": "otitis externa (H60)",
    "Z95 cardiac/vascular implant (CABG proxy)": "cardiac implant proxy (Z95)",
    "H35 other retinal disorder (proxy)": "retinal disorder proxy (H35)",
    "Z95 cardiac/vascular implant (revascularization proxy)": "revascularization proxy (Z95)",
    "I20 angina": "angina (I20)",
    "J30 allergic rhinitis": "allergic rhinitis (J30)",
    "I80 phlebitis/thrombophlebitis": "phlebitis (I80)",
    "E05 thyrotoxicosis": "thyrotoxicosis (E05)",
}


def plab(sym, role, source_df):
    v = source_df.loc[(source_df.symbol == sym) & (source_df.role == role), "endpoint"].iloc[0]
    if v in SHORT_PAN:
        return SHORT_PAN[v]
    s = str(v).replace(" (controls excluding all cancers)", "").replace("excluding all cancers", "").strip(" ,")
    return s[:24] if len(s) > 26 else s


M_pairs = list(dict.fromkeys(zip(M.symbol, M.role)))
anchor_pairs = list(dict.fromkeys(zip(M[M.tier == "anchor"].symbol, M[M.tier == "anchor"].role)))
ctrl_pairs = list(dict.fromkeys(zip(M[M.tier == "control"].symbol, M[M.tier == "control"].role)))

d_keys = set(zip(D.symbol, D.role))
g_anch = [k for k in anchor_pairs if k in d_keys]
g_ctrl = [k for k in ctrl_pairs if k in d_keys]
g_other = [k for k in D.itertuples(index=False) if (k.symbol, k.role) in d_keys and (k.symbol, k.role) not in set(g_anch + g_ctrl)]
g_other = [(k.symbol, k.role) for k in g_other]
g_posthoc = list(dict.fromkeys(zip(C63.symbol, C63.role))) if len(C63) else []

GROUPS = []
for title, items in [
    ("Anchors, initial mappings", g_anch),
    ("Reference controls", g_ctrl),
    ("Other initial mappings", g_other),
]:
    if items:
        sub = D.set_index(["symbol", "role"]).loc[items]
        ntest = int(sub.beta_panukb.notna().sum())
        nrep = int(((sub.rep_sig.astype(str).str.lower().isin(["true", "1"])) & (sub.p_panukb < 0.05)).sum())
        GROUPS.append((f"{title} ({nrep}/{ntest})", items, "D"))
if g_posthoc:
    sub = C63.set_index(["symbol", "role"])
    nrep = int((sub.rep_sig.astype(str).str.lower().isin(["true", "1"])).sum())
    GROUPS.append((f"Post hoc O63 ({nrep}/{len(sub)})", g_posthoc, "C"))

fig = mm_figure(119, 178)
YBOT, H = 0.19, 0.75
axl = fig.add_axes([0.0, YBOT, 0.40, H], zorder=20)
axl.patch.set_visible(False)
ax = fig.add_axes([0.41, YBOT, 0.275, H])
axt = fig.add_axes([0.695, YBOT, 0.305, H])

y = 0.0
Y = {}
header_ys = []
band_rects = []
for gi, (gtitle, items, src) in enumerate(GROUPS):
    header_ys.append((y - 0.32, gtitle, gi, src == "C"))
    y -= 1.15
    band_top = y + 0.48
    for key in items:
        Y[(src, key[0], key[1])] = y
        y -= 0.94
    band_rects.append((y + 0.47, band_top, gi, src == "C"))
    y -= 0.45
ymin, ymax = y - 0.02, 0.85
for a in (axl, ax, axt):
    a.set_ylim(ymin, ymax)

XMIN, XMAX = -2.5, 2.75
for y0, y1, gi, is_post in band_rects:
    fc = "#FBF7EC" if is_post else ("#F4F5F7" if gi % 2 == 0 else "white")
    for a in (ax, axt):
        a.add_patch(Rectangle((XMIN if a is ax else 0, y0), (XMAX - XMIN) if a is ax else 1, y1 - y0, facecolor=fc, edgecolor="none", zorder=0))
for hy, htxt, gi, is_post in header_ys:
    axl.text(0.012, hy, htxt, fontsize=7.5, fontweight="bold", color=INK, ha="left", va="center", zorder=25)

D_idx = D.set_index(["symbol", "role"])
C_idx = C63.set_index(["symbol", "role"]) if len(C63) else pd.DataFrame()
anchor_set = set(M[M.tier == "anchor"].symbol)

for (src, sym, role), yv in Y.items():
    r = D_idx.loc[(sym, role)] if src == "D" else C_idx.loc[(sym, role)]
    lbl = plab(sym, role, D if src == "D" else C63)
    axl.text(0.985, yv, f"{sym} · {lbl}", transform=blended_transform_factory(axl.transAxes, axl.transData), fontsize=6.8,
             fontweight="bold" if (sym in anchor_set and src == "D") else "normal",
             color=INK, ha="right", va="center", zorder=25)
    axt.text(0.07, yv, f"{int(r.k)}" if pd.notna(r.k) else "—", fontsize=7.8, color=INK, ha="center", va="center")
    if not np.isfinite(r.beta_panukb):
        ax.text(0, yv, "n/a", ha="center", va="center", fontsize=7.4, color=INK, style="italic")
        axt.text(0.68, yv, "—", fontsize=7.8, color=INK, ha="center", va="center")
        continue
    b, se = float(r.beta_panukb), float(r.se_panukb)
    lo, hi = b - 1.96 * se, b + 1.96 * se
    col = RED if b > 0 else BLUE
    rep = bool(str(r.rep_sig).lower() in ("true", "1")) and float(r.p_panukb) < 0.05
    xlo, xhi = max(lo, XMIN), min(hi, XMAX)
    ax.plot([xlo, xhi], [yv, yv], color=col, lw=1.05 if rep else 0.9, ls=(0, (3, 2)) if src == "C" else "-", zorder=3, solid_capstyle="butt")
    if lo >= XMIN:
        ax.plot([lo, lo], [yv - 0.16, yv + 0.16], color=col, lw=0.85, zorder=3)
    if hi <= XMAX:
        ax.plot([hi, hi], [yv - 0.16, yv + 0.16], color=col, lw=0.85, zorder=3)
    if lo < XMIN:
        ax.annotate("", xy=(XMIN, yv), xytext=(XMIN + 0.14, yv),
                    arrowprops=dict(arrowstyle="-|>", color=col, lw=1.0, mutation_scale=6, shrinkA=0, shrinkB=0), zorder=4)
    if hi > XMAX:
        ax.annotate("", xy=(XMAX, yv), xytext=(XMAX - 0.14, yv),
                    arrowprops=dict(arrowstyle="-|>", color=col, lw=1.0, mutation_scale=6, shrinkA=0, shrinkB=0), zorder=4)
    fc = col if rep else "white"
    ax.scatter(b, yv, s=24, marker="o", facecolor=fc, edgecolor=col, linewidth=1.0, zorder=5)
    axt.text(0.68, yv, fmt_p(float(r.p_panukb)), fontsize=7.6, color=INK, ha="center", va="center")

hy0 = 0.35
axt.text(0.07, hy0, "k", fontsize=8, fontweight="bold", color=INK, ha="center", va="center")
axt.text(0.68, hy0, "P", fontsize=8, fontweight="bold", color=INK, ha="center", va="center")

ax.axvline(0, color=ZERO, lw=0.75, ls=(0, (3, 2)), zorder=2)
ax.set_xlim(XMIN, XMAX)
ax.set_yticks([])
ax.set_xticks([-2, -1, 0, 1, 2])
ax.spines[["top", "right", "left"]].set_visible(False)
ax.tick_params(axis="x", labelsize=7.8, length=2.4, colors=INK)
ax.set_xlabel("Pan-UKB log odds ratio (95% CI)", fontsize=8.0, labelpad=3, color=INK)
axl.axis("off")
axt.axis("off")

ax.text(XMIN + 0.12, hy0, "← Protective", fontsize=7.3, fontweight="bold", color=INK, ha="left", va="center", bbox=dict(boxstyle="square,pad=0.18", facecolor="white", edgecolor="none"), zorder=20)
ax.text(XMAX - 0.12, hy0, "Risk →", fontsize=7.3, fontweight="bold", color=INK, ha="right", va="center", bbox=dict(boxstyle="square,pad=0.18", facecolor="white", edgecolor="none"), zorder=20)

axg = fig.add_axes([0.0, 0.0, 1.0, 0.118])
axg.set_xlim(0, 1); axg.set_ylim(0, 3); axg.axis("off")
axg.scatter(0.024, 2.5, s=26, marker="o", facecolor="white", edgecolor=INK, linewidth=1.0, clip_on=False)
axg.text(0.042, 2.5, "Open circle: not replicated (P \u2265 0.05 or opposite sign)", fontsize=7.0, color=INK, va="center")
axg.scatter(0.024, 1.5, s=26, marker="o", facecolor=BLUE, edgecolor=BLUE, linewidth=1.0, clip_on=False)
axg.text(0.042, 1.5, "Filled circle: replicated (P < 0.05, same sign); blue = negative log OR, red = positive log OR", fontsize=6.6, color=INK, va="center")
axg.plot([0.019, 0.029], [0.5, 0.5], color=INK, lw=1.1, ls=(0, (3, 2)), clip_on=False)
axg.text(0.042, 0.5, "Dashed CI and cream band: post hoc exploratory mapping (not used for gating)", fontsize=6.9, color=INK, va="center")

save_figure(fig, "Fig5_ExternalReplication")
