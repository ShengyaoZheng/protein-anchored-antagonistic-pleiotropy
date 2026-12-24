import sys
from pathlib import Path
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent / "lib"))
from panel_spec import DATA_DIR, OUT_DIR
from domain_utils import NON_DISEASE, assign_domains

h = pd.read_csv(OUT_DIR / "coloc_hits.tsv.gz", sep="\t")
cnum = h.inst_chrom.astype(str).str.replace("chr", "", regex=False)
h = h[(h.q_glob < 0.05) & ~((cnum == "6") & h.inst_pos.between(25_000_000, 34_000_000))].copy()
h["H4"] = pd.to_numeric(h["H4"], errors="coerce")
strong = h[h.H4 >= 0.8].copy()

man = pd.read_csv(DATA_DIR / "manifest_r12.tsv", sep="\t")[["phenocode", "category", "num_cases", "num_controls"]]
man["domain"] = assign_domains(man, pheno_col="phenocode", cat_col="category")
strong = strong.merge(man.rename(columns={"phenocode": "pheno", "category": "man_category"}), on="pheno", how="left")

cnt = strong.assign(s=np.sign(strong.beta)).groupby(["oid", "symbol", "s"]).size().unstack(fill_value=0)
cand = cnt[(cnt.get(1.0, 0) > 0) & (cnt.get(-1.0, 0) > 0)].reset_index()[["oid", "symbol"]]

q = pd.read_csv(OUT_DIR / "stage1_q_test_65.tsv", sep="\t")
qcols = [
    "oid", "K", "n_domains", "Q", "Qdf", "Qp", "Q_domain", "Qdf_domain", "Qp_domain",
    "n_disease_edges", "n_disease_domains", "n_nondisease_edges",
    "Q_dis_all", "Qdf_dis_all", "Qp_dis_all", "Q_dis_domain", "Qdf_dis_domain", "Qp_dis_domain",
    "n_disease_domains_both_signs", "disease_domains_both_signs", "disease_domain_list", "domain_list",
]

rows = []
for _, c in cand.iterrows():
    d = strong[strong.oid == c.oid]
    dp = d[d.beta > 0].sort_values(["beta", "pheno"], ascending=[False, True])
    dn = d[d.beta < 0].sort_values(["beta", "pheno"], ascending=[True, True])
    pos = dp.iloc[0]
    neg = dn.iloc[0]
    rows.append(dict(
        oid=c.oid, symbol=c.symbol,
        n_pos_s=int((d.beta > 0).sum()), n_neg_s=int((d.beta < 0).sum()),
        pos_pheno=pos.pheno, pos_beta=pos.beta, pos_se=pos.se, pos_p=pos.p, pos_H4=pos.H4,
        pos_domain=pos.domain, pos_cases=(int(pos.num_cases) if pd.notna(pos.num_cases) else np.nan), pos_controls=(int(pos.num_controls) if pd.notna(pos.num_controls) else np.nan),
        neg_pheno=neg.pheno, neg_beta=neg.beta, neg_se=neg.se, neg_p=neg.p, neg_H4=neg.H4,
        neg_domain=neg.domain, neg_cases=(int(neg.num_cases) if pd.notna(neg.num_cases) else np.nan), neg_controls=(int(neg.num_controls) if pd.notna(neg.num_controls) else np.nan),
        rep_extremes_cross_domain=bool(pos.domain != neg.domain),
        rep_extremes_cross_disease_domain=bool(pos.domain not in NON_DISEASE and neg.domain not in NON_DISEASE and pos.domain != neg.domain),
        inst_chrom=pos.inst_chrom, inst_pos=pos.inst_pos, inst_rsid=pos.inst_rsid,
    ))

t = pd.DataFrame(rows).merge(q[qcols], on="oid", how="left")
t["chrom_num"] = pd.to_numeric(t.inst_chrom.astype(str).str.replace("chr", "", regex=False), errors="coerce")
t = t.sort_values(["chrom_num", "inst_pos", "symbol"]).reset_index(drop=True)
clusters = []
cid = 0
prev_ch, prev_pos = None, None
for r in t.itertuples(index=False):
    ch = int(r.chrom_num) if pd.notna(r.chrom_num) else -1
    if prev_ch != ch or prev_pos is None or (r.inst_pos - prev_pos) > 1_000_000:
        cid += 1
    clusters.append(f"C{cid}")
    prev_ch, prev_pos = ch, r.inst_pos
t["cluster"] = clusters
t = t.drop(columns=["chrom_num"]).reset_index(drop=True)
t.to_csv(OUT_DIR / "stage1_coloc_pair_table.tsv", sep="\t", index=False)
print("pair table:", len(t), "clusters:", cid,
      "rep cross domain:", int(t.rep_extremes_cross_domain.sum()),
      "rep cross disease-only domain:", int(t.rep_extremes_cross_disease_domain.sum()),
      "max Qp_dis_all=%.3g" % t.Qp_dis_all.max(), flush=True)
