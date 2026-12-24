import os, sys, time
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent / "lib"))
from panel_spec import DATA_DIR, OUT_DIR, R13_RELEASE, R13_URL_BASE
from rep_maps import MAP13

MAP_DIR = OUT_DIR / "stage2_instruments"
sm = pd.read_csv(OUT_DIR / "stage2_candidate_summary.tsv", sep="\t")
r12 = pd.read_csv(OUT_DIR / "stage2_mr_results.tsv", sep="\t")
r12 = r12[r12.set == "P5e8_r205"].set_index(["symbol", "role"])

SNAP_ROWS = DATA_DIR / "snapshots/r13_snp_rows.tsv.gz"
SNAP_MAN = DATA_DIR / "snapshots/r13_phenocodes.txt"

if os.environ.get("HG_LIVE_FETCH", "0") != "1" and SNAP_ROWS.exists() and SNAP_MAN.exists():
    r13_set = set(x.strip() for x in SNAP_MAN.read_text().split() if x.strip())
    rdf = pd.read_csv(SNAP_ROWS, sep="\t", dtype={"chrom": str, "pos": int, "ref": str, "alt": str})
    (OUT_DIR / "finngen_R13_manifest.tsv").write_text("\n".join(sorted(r13_set)) + "\n", encoding="utf-8")
    rows = []
    for _, c in sm.iterrows():
        ins = pd.read_csv(MAP_DIR / f"{c.symbol}.tsv", sep="\t")
        ins = ins[ins.set == "P5e8_r205"]
        for role in ["pos", "neg"]:
            ph12 = c[f"{role}_pheno"]
            ph13 = MAP13.get(ph12, ph12)
            b12 = r12.loc[(c.symbol, role), "beta"] if (c.symbol, role) in r12.index else np.nan
            p12 = r12.loc[(c.symbol, role), "p"] if (c.symbol, role) in r12.index else np.nan
            if ph13 not in r13_set:
                rows.append(dict(symbol=c.symbol, role=role, pheno_r12=ph12, pheno_r13=ph13, k=0, beta_r12=b12, p_r12=p12))
                continue
            ch = str(ins.Chrom.iloc[0]).replace("chr", "") if len(ins) else ""
            sub = rdf[rdf.pheno == ph13].drop_duplicates("pos").set_index("pos")
            recs = []
            for r in ins.itertuples(index=False):
                pi = int(r.Pos)
                if pi not in sub.index:
                    continue
                rr = sub.loc[pi]
                ref, alt = str(rr.ref).upper(), str(rr.alt).upper()
                ea, oa = str(r.effectAllele).upper(), str(r.otherAllele).upper()
                if alt == ea and ref == oa:
                    b_use = float(rr.beta)
                elif ref == ea and alt == oa:
                    b_use = -float(rr.beta)
                else:
                    continue
                recs.append((float(r.Beta), b_use, float(rr.se)))
            if len(recs) == 0:
                rows.append(dict(symbol=c.symbol, role=role, pheno_r12=ph12, pheno_r13=ph13, k=0, beta_r12=b12, p_r12=p12))
                continue
            be = np.array([x[0] for x in recs]); bo = np.array([x[1] for x in recs]); seo = np.array([x[2] for x in recs])
            w = 1.0 / seo ** 2
            beta = float(np.sum(w * be * bo) / np.sum(w * be ** 2))
            se = float(np.sqrt(1.0 / np.sum(w * be ** 2)))
            z = beta / se
            p = float(2 * stats.norm.sf(abs(z)))
            Q = float(np.sum(w * (bo - beta * be) ** 2))
            Qp = float(stats.chi2.sf(Q, len(recs) - 1)) if len(recs) > 1 else np.nan
            conc = float(np.mean(np.sign(bo) == np.sign(be)))
            rows.append(dict(symbol=c.symbol, role=role, pheno_r12=ph12, pheno_r13=ph13, k=len(recs),
                             beta_r12=b12, p_r12=p12, beta_r13=beta, se_r13=se, p_r13=p, z_r13=z,
                             Q=Q, Qp=Qp, sign_conc=conc, same_dir=bool(np.sign(beta) == np.sign(b12))))
    r = pd.DataFrame(rows)
    r["rep_sig"] = (r.same_dir == True) & (r.p_r13 < 0.05)
    r.to_csv(OUT_DIR / "stage4d_r13_replication.tsv", sep="\t", index=False)
    print("R13 (offline SNP snapshot) same_dir:", int(r.same_dir.sum()), "/", len(r), "rep_sig:", int(r.rep_sig.sum()), flush=True)
    sys.exit(0)

# live branch
from remote_tabix import TabixReader
R13_MANIFEST_URL = R13_URL_BASE + "finngen_R13_manifest.tsv"
r13_set = None
try:
    local_man = (R13_RELEASE.parent / "finngen_R13_manifest.tsv") if R13_RELEASE is not None else None
    man_src = local_man if (local_man is not None and local_man.exists()) else R13_MANIFEST_URL
    man = pd.read_csv(man_src, sep="\t", usecols=["phenocode"])
    r13_set = set(man.phenocode.astype(str))
    man.to_csv(OUT_DIR / "finngen_R13_manifest.tsv", sep="\t", index=False)
except Exception as e:
    print("R13 manifest not fetched, fallback to per-file fetch:", e, flush=True)

_ct = {}


def tab(pheno):
    if pheno not in _ct:
        fn = f"finngen_R13_{pheno}.gz"
        lp = (R13_RELEASE / fn) if R13_RELEASE is not None else None
        _ct[pheno] = TabixReader(lp, remote_url=R13_URL_BASE + fn, cache_dir=str(OUT_DIR / "cache_tbi"))
    return _ct[pheno]


def fetch_region_map(pheno, chrom, positions):
    positions = sorted(set(int(x) for x in positions))
    if not positions:
        return {}, set()
    lo, hi = min(positions) - 1, max(positions) + 1
    tb = tab(pheno)
    h = tb.header_map
    bcol = "beta" if "beta" in h else "beta_se"
    scol = "sebeta" if "sebeta" in h else "se"
    pcol = "pval" if "pval" in h else "p"
    found = {}
    chunk_step = 600000
    wstart = lo
    while wstart <= hi:
        wend = min(wstart + chunk_step - 1, hi)
        try:
            lines = tb.fetch(str(chrom), wstart, wend + 1)
        except Exception as e:
            print(f"  fetch failed {pheno} chr{chrom}:{wstart}-{wend}: {e}", flush=True)
            lines = []
        for line in lines:
            f = line.rstrip("\n").split("\t")
            try:
                pos_i = int(f[1])
            except (ValueError, IndexError):
                continue
            if pos_i < lo or pos_i > hi or pos_i in found:
                continue
            ref, alt = f[2].upper(), f[3].upper()
            try:
                b, se, pv = float(f[h[bcol]]), float(f[h[scol]]), float(f[h[pcol]])
            except (ValueError, KeyError, IndexError):
                continue
            found[pos_i] = (ref, alt, b, se, pv)
        wstart = wend + 1
    return found, set(positions) - set(found.keys())


rows = []
for _, c in sm.iterrows():
    ins = pd.read_csv(MAP_DIR / f"{c.symbol}.tsv", sep="\t")
    ins = ins[ins.set == "P5e8_r205"]
    for role in ["pos", "neg"]:
        ph12 = c[f"{role}_pheno"]
        ph13 = MAP13.get(ph12, ph12)
        if r13_set is not None and ph13 not in r13_set:
            b12 = r12.loc[(c.symbol, role), "beta"] if (c.symbol, role) in r12.index else np.nan
            p12 = r12.loc[(c.symbol, role), "p"] if (c.symbol, role) in r12.index else np.nan
            rows.append(dict(symbol=c.symbol, role=role, pheno_r12=ph12, pheno_r13=ph13, k=0, beta_r12=b12, p_r12=p12))
            print(f"{c.symbol} {role} {ph13} not in R13 manifest, k=0", flush=True)
            continue
        ch = str(ins.Chrom.iloc[0]).replace("chr", "") if len(ins) and "Chrom" in ins.columns else str(ins.iloc[0].get("Chrom", "1")).replace("chr", "") if len(ins) else "1"
        chrom_col = "Chrom" if "Chrom" in ins.columns else "chrom"
        pos_col = "Pos" if "Pos" in ins.columns else "pos"
        ea_col = "effectAllele" if "effectAllele" in ins.columns else "ea"
        oa_col = "otherAllele" if "otherAllele" in ins.columns else "oa"
        if len(ins):
            ch = str(ins[chrom_col].iloc[0]).replace("chr", "")
        fmap, missing = fetch_region_map(ph13, ch, ins[pos_col].tolist()) if len(ins) else ({}, set())
        recs = []
        for r in ins.itertuples(index=False):
            p_i = int(getattr(r, pos_col))
            if p_i not in fmap:
                continue
            ref, alt, b, se, pv = fmap[p_i]
            ea, oa = str(getattr(r, ea_col)).upper(), str(getattr(r, oa_col)).upper()
            if alt == ea and ref == oa:
                b_use = b
            elif ref == ea and alt == oa:
                b_use = -b
            else:
                continue
            recs.append(dict(rsid=r.rsid, beta_exp=float(r.Beta), se_exp=float(r.SE), beta_out=b_use, se_out=se, p_out=pv))
        d = pd.DataFrame(recs)
        b12 = r12.loc[(c.symbol, role), "beta"] if (c.symbol, role) in r12.index else np.nan
        p12 = r12.loc[(c.symbol, role), "p"] if (c.symbol, role) in r12.index else np.nan
        if len(d) == 0:
            rows.append(dict(symbol=c.symbol, role=role, pheno_r12=ph12, pheno_r13=ph13, k=0, beta_r12=b12, p_r12=p12))
            continue
        be = d.beta_exp.to_numpy()
        bo = d.beta_out.to_numpy()
        seo = d.se_out.to_numpy()
        w = 1.0 / seo ** 2
        beta = float(np.sum(w * be * bo) / np.sum(w * be ** 2))
        se = float(np.sqrt(1.0 / np.sum(w * be ** 2)))
        p = float(2 * stats.norm.sf(abs(z := beta / se)))
        Q = float(np.sum(w * (bo - beta * be) ** 2))
        Qp = float(stats.chi2.sf(Q, len(d) - 1)) if len(d) > 1 else np.nan
        conc = float(np.mean(np.sign(d.beta_out) == np.sign(d.beta_exp)))
        rows.append(dict(symbol=c.symbol, role=role, pheno_r12=ph12, pheno_r13=ph13, k=len(d),
                         beta_r12=b12, p_r12=p12, beta_r13=beta, se_r13=se, p_r13=p, z_r13=z,
                         Q=Q, Qp=Qp, sign_conc=conc, same_dir=bool(np.sign(beta) == np.sign(b12))))
        print(c.symbol, role, ph13, len(d), round(beta, 4), round(p, 4), flush=True)

r = pd.DataFrame(rows)
r["rep_sig"] = (r.same_dir == True) & (r.p_r13 < 0.05)
r.to_csv(OUT_DIR / "stage4d_r13_replication.tsv", sep="\t", index=False)
print("R13 same_dir:", int(r.same_dir.sum()), "/", len(r), "rep_sig:", int(r.rep_sig.sum()), flush=True)
