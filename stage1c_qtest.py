import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent / "lib"))
from panel_spec import DATA_DIR, OUT_DIR
from domain_utils import NON_DISEASE, assign_domains

h = pd.read_csv(OUT_DIR / "coloc_hits.tsv.gz", sep="\t")
cnum = h.inst_chrom.astype(str).str.replace("chr", "", regex=False)
h = h[(h.q_glob < 0.05) & ~((cnum == "6") & h.inst_pos.between(25_000_000, 34_000_000))].copy()
h["H4"] = pd.to_numeric(h["H4"], errors="coerce")
h["strong"] = h["H4"] >= 0.8

man = pd.read_csv(DATA_DIR / "manifest_r12.tsv", sep="\t")[["phenocode", "phenotype", "category"]]
man["domain"] = assign_domains(man, pheno_col="phenocode", cat_col="category")
h = h.merge(man[["phenocode", "domain"]], left_on="pheno", right_on="phenocode", how="left")
h["domain"] = h["domain"].fillna("Other")

g = h[h.strong].assign(s=np.sign(h[h.strong].beta)).groupby(["oid", "symbol", "s"]).size().unstack(fill_value=0)
g["npos"] = g.get(1.0, 0)
g["nneg"] = g.get(-1.0, 0)
cand = g[(g.npos > 0) & (g.nneg > 0)].reset_index()[["oid", "symbol"]]


def cochran_q(b, se):
    b = np.asarray(b, dtype=float)
    se = np.asarray(se, dtype=float)
    K = len(b)
    if K < 2:
        return np.nan, 0, np.nan
    w = 1.0 / (se ** 2)
    bbar = float(np.sum(w * b) / np.sum(w))
    Q = float(np.sum(w * (b - bbar) ** 2))
    df = int(K - 1)
    return Q, df, float(stats.chi2.sf(max(Q, 0.0), df))


rows = []
for _, r in cand.iterrows():
    d = h[(h.oid == r.oid) & h.strong].sort_values("beta").drop_duplicates("pheno").copy()
    Q, df, pQ = cochran_q(d.beta.values, d.se.values)
    d["absz"] = (d.beta / d.se).abs()
    dd = d.sort_values("absz", ascending=False).groupby("domain", sort=False).head(1)
    Qd, dfd, pQd = cochran_q(dd.beta.values, dd.se.values)

    d_dis = d[~d.domain.isin(NON_DISEASE)].copy()
    d_dis["absz"] = (d_dis.beta / d_dis.se).abs()
    dd_dis = d_dis.sort_values("absz", ascending=False).groupby("domain", sort=False).head(1)
    Qda, dfda, pQda = cochran_q(d_dis.beta.values, d_dis.se.values)
    Qdd, dfdd, pQdd = cochran_q(dd_dis.beta.values, dd_dis.se.values)

    dis_domains_with_pos = set(d_dis.loc[d_dis.beta > 0, "domain"])
    dis_domains_with_neg = set(d_dis.loc[d_dis.beta < 0, "domain"])
    same_dis_dom_both = sorted(dis_domains_with_pos & dis_domains_with_neg)
    cross_dis_dom_rep = len(dd_dis) >= 2

    rows.append(dict(
        oid=r.oid, symbol=r.symbol, K=int(len(d)), n_domains=int(len(dd)),
        n_pos=int((d.beta > 0).sum()), n_neg=int((d.beta < 0).sum()),
        Q=Q, Qdf=df, Qp=pQ, Q_domain=Qd, Qdf_domain=dfd, Qp_domain=pQd,
        n_disease_edges=int(len(d_dis)), n_disease_domains=int(d_dis.domain.nunique()),
        n_nondisease_edges=int(d.domain.isin(NON_DISEASE).sum()),
        Q_dis_all=Qda, Qdf_dis_all=dfda, Qp_dis_all=pQda,
        Q_dis_domain=Qdd, Qdf_dis_domain=dfdd, Qp_dis_domain=pQdd,
        n_disease_domains_both_signs=int(len(same_dis_dom_both)),
        disease_domains_both_signs=";".join(same_dis_dom_both),
        disease_domain_list=",".join(sorted(d_dis.domain.unique().tolist())),
        domain_list=",".join(sorted(dd.domain.tolist())),
        rep_extremes_in_different_disease_domains=False,
    ))

for row in rows:
    d = h[(h.oid == row["oid"]) & h.strong].sort_values("beta").drop_duplicates("pheno")
    pos_r = d[d.beta > 0].sort_values("beta", ascending=False).iloc[0]
    neg_r = d[d.beta < 0].sort_values("beta", ascending=True).iloc[0]
    row["rep_extremes_in_different_disease_domains"] = bool(
        (pos_r.domain not in NON_DISEASE) and (neg_r.domain not in NON_DISEASE) and (pos_r.domain != neg_r.domain)
    )

t = pd.DataFrame(rows).sort_values("Qp")
t.to_csv(OUT_DIR / "stage1_q_test_65.tsv", sep="\t", index=False)
print("candidates:", len(t), "Qp<0.05 (all edges):", int((t.Qp < 0.05).sum()),
      "Qp_domain<0.05 (domain reps):", int((t.Qp_domain < 0.05).sum()),
      "Qp_dis_all<0.05 (disease-only):", int((t.Qp_dis_all < 0.05).sum()),
      "Qp_dis_domain<0.05 (disease domain reps):", int((t.Qp_dis_domain < 0.05).sum()),
      "n_disease_domains>=2:", int((t.n_disease_domains >= 2).sum()),
      "rep extremes cross disease domain:", int(t.rep_extremes_in_different_disease_domains.sum()), flush=True)
