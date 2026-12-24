import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle
from scipy.special import erfc
from fig_common import mm_figure, save_figure, BASE, DATA_DIR, BLUE, RED, INK, MIDGREY, trait_label, main_table_ordered
OUTD = BASE / 'out'
SUSD = BASE / 'susie'
EXONS = {'PDLIM5': dict(exons=[(94451942, 94451995), (94455247, 94455384), (94523724, 94523875), (94573351, 94573393), (94575616, 94576034), (94585565, 94585737), (94586408, 94586444), (94618004, 94618191), (94640276, 94640450), (94654460, 94654640), (94657427, 94657547), (94662422, 94662537), (94663978, 94668223)], strand='+'), 'EFEMP1': dict(exons=[(55923711, 55923782), (55922899, 55922939), (55922360, 55922447), (55918219, 55918267), (55917665, 55918051), (55881612, 55881734), (55877746, 55877865), (55876623, 55876742), (55874946, 55875065), (55871000, 55871123), (55870720, 55870915), (55865967, 55867234)], strand='-'), 'SDCCAG8': dict(exons=[(243256041, 243256240), (243270105, 243270257), (243270978, 243271063), (243274543, 243274656), (243286272, 243286397), (243293091, 243293219), (243304713, 243304777), (243307989, 243308177), (243316755, 243316893), (243330540, 243330692), (243341039, 243341173), (243344215, 243344331), (243378721, 243378863), (243415702, 243415829), (243417968, 243418076), (243426427, 243426558), (243489014, 243489140), (243499756, 243500091)], strand='+'), 'TGFB1': dict(exons=[(41352690, 41353922), (41348295, 41348455), (41344747, 41344864), (41342170, 41342247), (41341883, 41342030), (41332128, 41332281), (41330323, 41331210)], strand='-')}
win = pd.read_csv(DATA_DIR / 'windows.tsv', sep='\t').dropna(subset=['chrom']).set_index('oid')
SYM2OID = win.reset_index().drop_duplicates('symbol').set_index('symbol')['oid'].to_dict()
M = main_table_ordered()
S3 = pd.read_csv(OUTD / 'stage3_summary.tsv', sep='\t')
anch_syms = list(dict.fromkeys(M[M.tier == 'anchor'].symbol.tolist()))
if not anch_syms:
    anch_syms = list(dict.fromkeys(M.symbol.tolist()))
avail_anch = [s for s in anch_syms if s in EXONS]
if not avail_anch:
    avail_anch = [s for s in M.symbol.unique() if s in EXONS]
chosen = []

def push_unique(r):
    if len(chosen) >= 4:
        return
    if all((not (c.symbol == r.symbol and c.role == r.role) for c in chosen)):
        chosen.append(r)
lead_s = avail_anch[0] if avail_anch else None
if lead_s is not None:
    for role in ['pos', 'neg']:
        sub = M[(M.symbol == lead_s) & (M.role == role)].sort_values('p_r12')
        for _, r in sub.iterrows():
            push_unique(r)
            break
for s in avail_anch[1:]:
    if len(chosen) >= 4:
        break
    sub = M[M.symbol == s].copy()
    sub['_nov'] = sub.novel_this_side.astype(str).str.lower().isin(['true', '1', 'yes'])
    sub = sub.sort_values(['_nov', 'p_r12'], ascending=[False, True])
    if len(sub):
        push_unique(sub.iloc[0])
rem = M[M.symbol.isin(avail_anch)].copy()
rem['_nov'] = rem.novel_this_side.astype(str).str.lower().isin(['true', '1', 'yes'])
rem = rem.sort_values(['_nov', 'p_r12'], ascending=[False, True])
for _, r in rem.iterrows():
    push_unique(r)
PANELS = []
for i, r in enumerate(chosen):
    s3sub = S3[(S3.symbol == r.symbol) & (S3.role == r.role)]
    h4 = float(s3sub.iloc[0].abf_h4) if len(s3sub) and pd.notna(s3sub.iloc[0].abf_h4) else float(r.abf_h4)
    susie = float(s3sub.iloc[0].susie_h4) if len(s3sub) and pd.notna(s3sub.iloc[0].susie_h4) else None
    susie_note = str(s3sub.iloc[0].susie_note) if len(s3sub) else ''
    oid = SYM2OID[r.symbol]
    chrom = str(win.loc[oid, 'chrom']) if oid in win.index else 'chr'
    if not chrom.startswith('chr'):
        chrom = 'chr' + chrom
    lo_g, hi_g = (float(min((e[0] for e in EXONS[r.symbol]['exons']))), float(max((e[1] for e in EXONS[r.symbol]['exons']))))
    lo_mb_g = min((e[0] for e in EXONS[r.symbol]['exons'])) / 1000000.0
    hi_mb_g = max((e[1] for e in EXONS[r.symbol]['exons'])) / 1000000.0
    meta_x = pd.read_csv(SUSD / f'{oid}__{r.pheno_r12}.meta.tsv', sep='\t', usecols=['pos', 'z_exp'])
    lead_mb_x = float(meta_x.iloc[int(np.argmax(np.abs(meta_x.z_exp.values)))]['pos']) / 1000000.0
    xlim = (min(lo_mb_g, lead_mb_x) - 0.3, max(hi_mb_g, lead_mb_x) + 0.3)
    PANELS.append(dict(tag=chr(ord('a') + i), oid=oid, pheno=r.pheno_r12, gene=r.symbol, trait=trait_label(r.pheno_r12), chr_label=chrom, xlim=xlim, h4=h4, susie=susie, susie_note=susie_note, exons=EXONS[r.symbol]['exons'], strand=EXONS[r.symbol]['strand'], role=r.role))

def ld_color(r2):
    if r2 >= 0.8:
        return '#1F4E79'
    if r2 >= 0.4:
        return '#6C93B8'
    return '#BEC5CD'

def mlogp(z):
    p = np.clip(erfc(np.abs(z) / np.sqrt(2.0)), 1e-300, 1.0)
    return -np.log10(p)
fig = mm_figure(119, 152)
X0 = [0.135, 0.63]
W = 0.32
LAYOUT = [dict(head=0.972, pq=0.762, poh=0.106, po=0.638, gn=0.592, gnh=0.028), dict(head=0.498, pq=0.288, poh=0.106, po=0.164, gn=0.118, gnh=0.028)]
for i, P in enumerate(PANELS):
    L = LAYOUT[i // 2]
    x0 = X0[i % 2]
    mpath = SUSD / f"{P['oid']}__{P['pheno']}.meta.tsv"
    meta = pd.read_csv(mpath, sep='\t')
    n = len(meta)
    ld = np.fromfile(SUSD / f"{P['oid']}__{P['pheno']}.R.bin", dtype=np.float32).reshape(n, n)
    pos_mb = meta['pos'].to_numpy(float) / 1000000.0
    zexp = meta['z_exp'].to_numpy(float)
    zout = meta['z_out'].to_numpy(float)
    lead_i = int(np.argmax(np.abs(zexp)))
    lead_mb = pos_mb[lead_i]
    r2 = np.clip(ld[lead_i, :] ** 2, 0, 1)
    y_exp, y_out = (mlogp(zexp), mlogp(zout))
    cols = [ld_color(float(v)) for v in r2]
    order = np.argsort(r2)
    fig.text(x0 - 0.095, L['head'], P['tag'], fontsize=9.5, fontweight='bold', color=INK, ha='left', va='bottom')
    fig.text(x0 - 0.07, L['head'], f"{P['gene']} · {P['trait']}", fontsize=8.2, color=INK, ha='left', va='bottom')
    ht = f"H4 = {P['h4']:.3f}"
    ht += f" · SuSiE = {P['susie']:.3f}" if P['susie'] is not None else ' · SuSiE n/a'
    fig.text(x0 - 0.07, L['head'] - 0.021, ht, fontsize=7.4, fontweight='bold', color=INK, ha='left', va='top')
    ax1 = fig.add_axes([x0, L['pq'], W, 0.17])
    ax2 = fig.add_axes([x0, L['po'], W, L['poh']], sharex=ax1)
    ax3 = fig.add_axes([x0, L['gn'], W, L['gnh']], sharex=ax1)
    ax1.axvline(lead_mb, color=MIDGREY, lw=0.6, ls=(0, (2.5, 2)), zorder=1)
    ax1.scatter(pos_mb[order], y_exp[order], c=[cols[k] for k in order], s=7.5, edgecolors='none', zorder=2)
    ax1.scatter(pos_mb[lead_i], y_exp[lead_i], s=30, marker='D', facecolor='white', edgecolor=RED, linewidth=1.1, zorder=5)
    ymax1 = max(y_exp.max() * 1.15, 12)
    ax1.set_ylim(0, ymax1)
    ax1.set_xlim(*P['xlim'])
    ax1.set_yticks([0, round(ymax1 * 0.35), round(ymax1 * 0.72)])
    ax1.spines[['top', 'right']].set_visible(False)
    ax1.tick_params(axis='y', labelsize=7.3, length=2, pad=1.5, colors=INK)
    ax1.tick_params(axis='x', labelbottom=False, length=0)
    ax1.set_ylabel('cis-pQTL\n' + '$-\\log_{10} P$', fontsize=7.4, labelpad=2, linespacing=1.05, color=INK)
    ax2.axvline(lead_mb, color=MIDGREY, lw=0.6, ls=(0, (2.5, 2)), zorder=1)
    ax2.scatter(pos_mb[order], y_out[order], c=[cols[k] for k in order], s=7.5, edgecolors='none', zorder=2)
    ax2.scatter(pos_mb[lead_i], y_out[lead_i], s=30, marker='D', facecolor='white', edgecolor=RED, linewidth=1.1, zorder=5)
    out_max = float(y_out.max())
    ymax2 = max(10.5, out_max * 1.24)
    ax2.set_ylim(0, ymax2)
    ax2.set_yticks([0, round(ymax2 * 0.35), round(ymax2 * 0.72)])
    ax2.spines[['top', 'right']].set_visible(False)
    ax2.tick_params(axis='y', labelsize=7.3, length=2, pad=1.5, colors=INK)
    ax2.tick_params(axis='x', length=0, labelbottom=False)
    ax2.set_ylabel('Outcome\n' + '$-\\log_{10} P$', fontsize=7.4, labelpad=2, linespacing=1.05, color=INK)
    ax3.spines[['top', 'right', 'left']].set_visible(False)
    ax3.spines['bottom'].set_linewidth(0.6)
    ax3.set_ylim(0, 1.0)
    ax3.set_yticks([])
    span = P['xlim'][1] - P['xlim'][0]
    xt = np.linspace(np.ceil((P['xlim'][0] + 0.05 * span) * 10) / 10, np.floor((P['xlim'][1] - 0.05 * span) * 10) / 10, 4).round(2)
    ax3.set_xticks(xt)
    ax3.set_xticklabels([f'{v:.1f}' for v in xt])
    ax3.tick_params(axis='x', labelsize=7.3, length=2.2, pad=1.5, colors=INK)
    exons_mb = [(a / 1000000.0, b / 1000000.0) for a, b in P['exons']]
    vis = [e for e in exons_mb if e[1] >= P['xlim'][0] and e[0] <= P['xlim'][1]]
    gx0, gx1 = (min((e[0] for e in exons_mb)), max((e[1] for e in exons_mb)))
    lx0, lx1 = (max(gx0, P['xlim'][0]), min(gx1, P['xlim'][1]))
    ax3.plot([lx0, lx1], [0.6, 0.6], color=INK, lw=0.7, zorder=2)
    for a, b in vis:
        a2, b2 = (max(a, P['xlim'][0]), min(b, P['xlim'][1]))
        ax3.add_patch(Rectangle((a2 - 0.0025 * span, 0.36), max(b2 - a2, 0.005 * span), 0.48, facecolor=BLUE, edgecolor='none', zorder=3))
    step = span * 0.1
    xm = lx0 + step * 0.6
    while xm < lx1 - step * 0.4:
        sgn = 1 if P['strand'] == '+' else -1
        ax3.plot([xm - sgn * step * 0.09, xm, xm - sgn * step * 0.09], [0.69, 0.6, 0.51], color='white', lw=0.7, zorder=4)
        xm += step
    ax3.text(0.02, 0.6, P['gene'], transform=ax3.transAxes, fontsize=7.5, style='italic', fontweight='bold', color=INK, ha='left', va='bottom', bbox=dict(boxstyle='square,pad=0.05', facecolor='white', edgecolor='none'))
    ax3.text(0.985, 0.6, f"{P['chr_label']} {('→' if P['strand'] == '+' else '←')}", transform=ax3.transAxes, fontsize=6.9, color=INK, ha='right', va='bottom', bbox=dict(boxstyle='square,pad=0.05', facecolor='white', edgecolor='none'))
fig.text(0.5, 0.07, 'Position on GRCh38 (Mb)', fontsize=8.0, color=INK, ha='center', va='center')
fig.text(0.055, 0.025, 'LD r²', fontsize=7.6, fontweight='bold', color=INK, ha='left', va='center')
for k, (lab, col) in enumerate([('≥ 0.8', '#1F4E79'), ('0.4–0.8', '#6C93B8'), ('< 0.4', '#BEC5CD')]):
    fx = 0.118 + k * 0.105
    fig.patches.append(Rectangle((fx, 0.021), 0.016, 0.008, transform=fig.transFigure, facecolor=col, edgecolor='none'))
    fig.text(fx + 0.021, 0.025, lab, fontsize=7.4, color=INK, ha='left', va='center')
axl = fig.add_axes([0.56, 0.016, 0.026, 0.018])
axl.scatter([0.5], [0.5], s=28, marker='D', facecolor='white', edgecolor=RED, linewidth=1.1)
axl.set_xlim(0, 1)
axl.set_ylim(0, 1)
axl.axis('off')
fig.text(0.593, 0.025, 'cis-pQTL lead variant', fontsize=7.4, color=INK, ha='left', va='center')
import json
summary_out = []
for P in PANELS:
    n_var = int(pd.read_csv(SUSD / f"{P['oid']}__{P['pheno']}.meta.tsv", sep="\t").shape[0])
    summary_out.append(dict(tag=P["tag"], symbol=P["gene"], pheno=P["pheno"], trait=P["trait"], role=P["role"],
                            h4=P["h4"], susie=P["susie"], susie_note=P["susie_note"], n_cis_variants=n_var, chrom=P["chr_label"], strand=P["strand"]))
(OUTD / "fig4_selected_panels.json").write_text(json.dumps(summary_out, indent=2), encoding="utf-8")
print("Fig4 panels:", json.dumps(summary_out), flush=True)
save_figure(fig, 'Fig4_LocusPanels')
