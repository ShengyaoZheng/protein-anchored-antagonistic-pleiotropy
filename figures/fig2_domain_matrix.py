import numpy as np
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle
import sys
sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parents[1] / "lib"))
from domain_utils import CAT_MAP, NON_DISEASE, domain_of, assign_domains
from fig_common import mm_figure, save_figure, DATA_DIR, BASE, BLUE, RED, GREY, INK, MIDGREY, main_table_ordered

h = pd.read_csv(BASE / "out/coloc_hits.tsv.gz", sep="\t")
h["strong"] = pd.to_numeric(h["H4"], errors="coerce") >= 0.8
man = pd.read_csv(DATA_DIR / "manifest_r12.tsv", sep="\t")[["phenocode", "category"]]
man["domain"] = assign_domains(man, pheno_col="phenocode", cat_col="category")
h = h.merge(man[["phenocode", "domain"]], left_on="pheno", right_on="phenocode", how="left")
h["domain"] = assign_domains(h, pheno_col="pheno", cat_col=None) if False else h["domain"].fillna("Other")

tr65 = pd.read_csv(BASE / "out/stage5_tractability65.tsv", sep="\t")[["oid", "symbol"]].drop_duplicates("oid")
d = h[h.strong & h.oid.isin(set(tr65.oid))].copy()
d["s"] = np.sign(pd.to_numeric(d.beta, errors="coerce"))
d = d[~d.domain.isin(NON_DISEASE)]
dom_order = list(d.groupby("domain").size().sort_values(ascending=False).index)

g = (d.groupby(["oid", "symbol", "domain", "s"]).size().unstack(fill_value=0).reset_index())
g["pos"] = g.get(1.0, 0); g["neg"] = g.get(-1.0, 0)

p = d.groupby(["oid", "symbol", "s"]).size().unstack(fill_value=0)
p["pos"] = p.get(1.0, 0); p["neg"] = p.get(-1.0, 0); p["tot"] = p.pos + p.neg
p["bal"] = (p.pos - p.neg) / p.tot
p = tr65[["oid", "symbol"]].drop_duplicates().merge(
    p.reset_index()[["oid", "symbol", "pos", "neg", "tot", "bal"]], on=["oid", "symbol"], how="left")
p[["pos", "neg", "tot"]] = p[["pos", "neg", "tot"]].fillna(0).astype(int)
p["bal"] = p["bal"].fillna(0.0)
M_ord = main_table_ordered()
anch_syms_ord = list(dict.fromkeys(M_ord.loc[M_ord.tier == "anchor", "symbol"].tolist()))
ctrl_syms_ord = [x for x in dict.fromkeys(M_ord.symbol.tolist()) if x not in set(anch_syms_ord)]
n_anch = len(anch_syms_ord)
n_ctrl = len(ctrl_syms_ord)
featured_syms = anch_syms_ord + ctrl_syms_ord

feat_rows = p[p.symbol.isin(featured_syms)].copy()
feat_rows["fo"] = feat_rows.symbol.map({s: i for i, s in enumerate(featured_syms)})
feat_rows = feat_rows.sort_values("fo")
rest_rows = p[~p.symbol.isin(featured_syms)].sort_values(["bal", "tot"], ascending=[True, False])
ordered = pd.concat([feat_rows.drop(columns="fo"), rest_rows], ignore_index=True).reset_index(drop=True)

mat_bal = np.full((len(ordered), len(dom_order)), np.nan)
mat_tot = np.zeros((len(ordered), len(dom_order)))
for i, (_, r) in enumerate(ordered.iterrows()):
    for j, dom in enumerate(dom_order):
        q = g[(g.oid == r.oid) & (g.domain == dom)]
        if len(q):
            pos, neg = float(q.pos.iloc[0]), float(q.neg.iloc[0])
            mat_tot[i, j] = pos + neg
            mat_bal[i, j] = (pos - neg) / (pos + neg)


def dotsize(t):
    return (2.2 + 2.8 * ((max(t, 1.0) - 1.0) / 18.0) ** 0.75) ** 2


fig = mm_figure(119, 186)
top_frac = 1 - (24.0 / 186.0)
bot_frac = 16.5 / 186.0
ax = fig.add_axes([18.5 / 119.0, bot_frac, 84.5 / 119.0, top_frac - bot_frac])
cmap = LinearSegmentedColormap.from_list("bal", ["#1F4E79", "#6C93B8", "#F5F6F8", "#D96B5F", "#C0392B"])

for i in range(len(ordered)):
    if i < n_anch:
        fc = "#EDF2F7"
    elif i < n_anch + n_ctrl:
        fc = "#F4F5F7"
    else:
        fc = "#FAFBFC" if i % 2 == 0 else "white"
    ax.add_patch(Rectangle((-0.5, i - 0.5), len(dom_order), 1.0, facecolor=fc, edgecolor="none", zorder=0))

for i in range(len(ordered)):
    for j in range(len(dom_order)):
        tot = mat_tot[i, j]
        if tot > 0:
            ax.scatter(j, i, s=dotsize(tot), c=[cmap((mat_bal[i, j] + 1) / 2)], edgecolors="#4B525A",
                       linewidths=0.3, zorder=3)

if n_anch + n_ctrl < len(ordered):
    ax.axhline(n_anch + n_ctrl - 0.5, color=GREY, lw=0.7, zorder=4)
if n_anch < len(ordered):
    ax.axhline(n_anch - 0.5, color="#B8C0C8", lw=0.5, ls=(0, (2, 2)), zorder=4)

ax.set_xlim(-0.5, len(dom_order) - 0.5)
ax.set_ylim(len(ordered) - 0.5, -0.5)
ax.xaxis.tick_top()
ax.set_xticks(range(len(dom_order)))
SHORT = {"Endocrine/metabolic": "Endocrine/metab.", "Musculoskeletal": "Musculoskeletal",
         "Genitourinary": "Genitourinary", "Cardiometabolic": "Cardiometabolic",
         "Blood/immune": "Blood/immune"}
ax.set_xticklabels([SHORT.get(x, x) for x in dom_order], rotation=48, fontsize=7.3,
                   ha="left", va="bottom", rotation_mode="anchor", color=INK)
ax.tick_params(axis="x", length=0, pad=2.5)
ax.tick_params(axis="y", length=0, pad=4)

ylabels = ordered.symbol.tolist()
ax.set_yticks(range(len(ordered)))
ax.set_yticklabels(ylabels, fontsize=5.4, color=INK)
for tick, sym in zip(ax.get_yticklabels(), ylabels):
    if sym in set(featured_syms[:n_anch]) and n_anch > 0:
        tick.set_fontweight("bold")

for sp in ax.spines.values():
    sp.set_visible(False)
ax.grid(False)

lx = fig.add_axes([0.03, 0.010, 0.44, 0.060])
lx.set_xlim(0, 1); lx.set_ylim(0, 1); lx.axis("off")
lx.text(0.0, 0.90, "Strong hits (H4 ≥ 0.80)", fontsize=7.4, color=INK, ha="left", va="center")
for k, n in enumerate([1, 5, 10, 19]):
    x = 0.09 + k * 0.21
    lx.scatter(x, 0.50, s=dotsize(n), c=["white"], edgecolors="#4B525A", linewidths=0.4)
    lx.text(x, 0.14, str(n), fontsize=7.4, color=INK, ha="center", va="center")

cax = fig.add_axes([0.53, 0.028, 0.42, 0.012])
cb = plt.colorbar(plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(-1, 1)), cax=cax,
                  orientation="horizontal", ticks=[-1, 0, 1])
cb.outline.set_edgecolor("#4B525A")
cb.outline.set_linewidth(0.4)
cb.ax.tick_params(labelsize=7.4, length=1.8, pad=1.5, color="#4B525A")
cb.ax.set_xticklabels(["−1", "0", "+1"])
fig.text(0.53, 0.052, "Direction balance = (pos − neg)/(pos + neg)", fontsize=7.4, color=INK, ha="left", va="bottom")

save_figure(fig, "Fig2_DomainMatrix")
