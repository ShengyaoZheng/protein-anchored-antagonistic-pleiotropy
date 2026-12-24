import sys, time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent / "lib"))
from panel_spec import OUT_DIR, CANDS
from align_utils import is_palindromic
from gwas_lookup import get_r12, fetch_fg_row, align_outcome_row

INS = OUT_DIR / "stage2_instruments"
OUT = OUT_DIR / "stage2_mr_results.tsv"
SETS = ["P5e8_r205", "P5e8_r2_01", "P1e4_r205", "P1e4_r2_01"]


def wmedian(b, se):
    order = np.argsort(b)
    b = b[order]
    w = (1 / se ** 2)[order]
    s = np.cumsum(w) / w.sum()
    p = s - 0.5 * w / w.sum()
    i = np.searchsorted(p, 0.5)
    if i <= 0:
        return float(b[0])
    if i >= len(b):
        return float(b[-1])
    return float(np.interp(0.5, p[i - 1:i + 1], [b[i - 1], b[i]]))


pair = pd.read_csv(OUT_DIR / "stage1_coloc_pair_table.tsv", sep="\t")

jobs = []
for sym in CANDS:
    ins = pd.read_csv(INS / f"{sym}.tsv", sep="\t")
    r = pair[pair.symbol == sym].iloc[0]
    for role, ep in [("pos", r.pos_pheno), ("neg", r.neg_pheno)]:
        for st in SETS:
            s = ins[ins.set == st].drop_duplicates("rsid")
            for rr in s.itertuples(index=False):
                jobs.append((sym, role, ep, st, rr.rsid, str(rr.Chrom).replace("chr", ""), int(rr.Pos), str(rr.effectAllele).upper(), str(rr.otherAllele).upper(), float(rr.Beta), float(rr.SE)))


def run_one(j):
    sym, role, ep, st, rsid, ch, pos, ea, oa, be, se = j
    if is_palindromic(ea, oa) or be == 0:
        return None
    reader = get_r12(ep, ch)
    for att in range(4):
        try:
            raw = fetch_fg_row(reader, ep, ch, pos)
            al = align_outcome_row(raw, ea, oa)
            if al is None:
                return None
            bo, seo = al["beta_out"], al["se_out"]
            ratio = bo / be
            se_ratio = abs(seo / be)
            return dict(symbol=sym, role=role, pheno=ep, set=st, rsid=rsid, chrom=ch, pos=pos, ea=ea, oa=oa,
                        beta_exp=be, se_exp=se, beta_out=bo, se_out=seo, p_out=al["p_out"], eaf_out=al["eaf_out"],
                        ratio=ratio, se_ratio=se_ratio)
        except Exception:
            time.sleep(1.0 + att)
    return None


t0 = time.time()
hres = []
with ThreadPoolExecutor(max_workers=8) as ex:
    for i, r in enumerate(ex.map(run_one, jobs, chunksize=8)):
        if r is not None:
            hres.append(r)
        if (i + 1) % 400 == 0:
            print(f"harmonised {i + 1}/{len(jobs)} elapsed={time.time() - t0:.0f}s", flush=True)

hd = pd.DataFrame(hres)
hd.to_csv(OUT_DIR / "stage2_harmonised.tsv", sep="\t", index=False)

rows = []
for sym in CANDS:
    for role, ep in [("pos", pair[pair.symbol == sym].iloc[0].pos_pheno), ("neg", pair[pair.symbol == sym].iloc[0].neg_pheno)]:
        for st in SETS:
            ro = hd[(hd.symbol == sym) & (hd.role == role) & (hd.set == st)]
            k = len(ro)
            if k == 0:
                continue
            b = ro.ratio.values
            se = ro.se_ratio.values
            w = 1 / se ** 2
            b_fe = float((w * b).sum() / w.sum())
            se_fe = float(np.sqrt(1 / w.sum()))
            Q = float((w * (b - b_fe) ** 2).sum())
            df = k - 1
            Qp = float(stats.chi2.sf(Q, df)) if df > 0 else np.nan
            I2 = float(max(0, (Q - df) / Q) * 100) if (k > 1 and Q > 0) else 0.0
            se_re = float(se_fe * np.sqrt(max(1, Q / df))) if df > 0 else se_fe
            p_fe = float(2 * stats.norm.sf(abs(b_fe / se_fe)))
            p_re = float(2 * stats.norm.sf(abs(b_fe / se_re)))
            row = dict(symbol=sym, role=role, endpoint=ep, set=st, k=k,
                       beta=b_fe, se=se_fe, p=p_fe, se_re=se_re, p_re=p_re,
                       Q=Q, Qdf=df, Qp=Qp, I2=I2, beta_wm=wmedian(b, se), n_pos=int((b > 0).sum()))
            if k >= 2:
                loo = []
                for j in range(k):
                    wj = w.copy()
                    wj[j] = 0
                    wj = wj / wj.sum()
                    loo.append(float((b * wj).sum()))
                row.update(loo_min=min(loo), loo_max=max(loo))
            rows.append(row)

res = pd.DataFrame(rows)
res.to_csv(OUT, sep="\t", index=False)
print(res[res.set == "P5e8_r205"][["symbol", "role", "k", "beta", "se", "p", "p_re", "Qp"]].round(5).to_string(index=False), flush=True)
