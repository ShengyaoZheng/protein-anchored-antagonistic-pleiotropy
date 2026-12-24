import sys
from pathlib import Path
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent / "lib"))
from panel_spec import DATA_DIR, OUT_DIR
from domain_utils import NON_DISEASE, assign_domains

OUT_DIR.mkdir(parents=True, exist_ok=True)
h = pd.read_csv(OUT_DIR / "coloc_hits.tsv.gz", sep="\t")
man = pd.read_csv(DATA_DIR / "manifest_r12.tsv", sep="\t")
man["domain"] = assign_domains(man, pheno_col="phenocode", cat_col="category")

cnum = h.inst_chrom.astype(str).str.replace("chr", "", regex=False)
nonmhc = ~((cnum == "6") & h.inst_pos.between(25_000_000, 34_000_000))
h = h[(h.q_glob < 0.05) & nonmhc].copy()
h = h.merge(man[["phenocode", "category", "domain", "num_cases", "num_controls"]], left_on="pheno", right_on="phenocode", how="left")
h["H4"] = pd.to_numeric(h["H4"], errors="coerce")
h["coloc_strong"] = h["H4"] >= 0.8
h["coloc_any"] = h["H4"] >= 0.5

rows = []
for (oid, symbol), d in h.groupby(["oid", "symbol"]):
    pos = d[d.beta > 0]
    neg = d[d.beta < 0]
    if pos.empty or neg.empty:
        continue
    p_ext = pos.loc[pos.beta.idxmax()]
    n_ext = neg.loc[neg.beta.idxmin()]
    p_z = pos.loc[(pos.beta / pos.se).idxmax()]
    n_z = neg.loc[(neg.beta / neg.se).idxmin()]
    d_pos_dis = pos[~pos.domain.isin(NON_DISEASE)]
    d_neg_dis = neg[~neg.domain.isin(NON_DISEASE)]
    rows.append(dict(
        oid=oid, symbol=symbol,
        n_hits=len(d), n_pos=len(pos), n_neg=len(neg),
        n_pos_coloc=int(pos.coloc_strong.sum()), n_neg_coloc=int(neg.coloc_strong.sum()),
        n_pos_coloc_any=int(pos.coloc_any.sum()), n_neg_coloc_any=int(neg.coloc_any.sum()),
        pos_pheno=p_ext.pheno, pos_domain=p_ext.domain, pos_beta=p_ext.beta, pos_se=p_ext.se,
        pos_p=p_ext.p, pos_H4=p_ext.H4, pos_cases=(int(p_ext.num_cases) if pd.notna(p_ext.num_cases) else np.nan), pos_controls=(int(p_ext.num_controls) if pd.notna(p_ext.num_controls) else np.nan),
        neg_pheno=n_ext.pheno, neg_domain=n_ext.domain, neg_beta=n_ext.beta, neg_se=n_ext.se,
        neg_p=n_ext.p, neg_H4=n_ext.H4, neg_cases=(int(n_ext.num_cases) if pd.notna(n_ext.num_cases) else np.nan), neg_controls=(int(n_ext.num_controls) if pd.notna(n_ext.num_controls) else np.nan),
        rep_extremes_in_different_domains=bool(p_ext.domain != n_ext.domain),
        rep_extremes_in_different_disease_domains=bool(
            p_ext.domain not in NON_DISEASE and n_ext.domain not in NON_DISEASE and p_ext.domain != n_ext.domain
        ),
        n_domains_total=int(d.domain.nunique()),
        n_pos_disease_domains=int(d_pos_dis.domain.nunique()),
        n_neg_disease_domains=int(d_neg_dis.domain.nunique()),
        pos_pheno_z=p_z.pheno, neg_pheno_z=n_z.pheno,
        inst_rsid=d.inst_rsid.iloc[0], inst_chrom=d.inst_chrom.iloc[0], inst_pos=d.inst_pos.iloc[0],
    ))

t = pd.DataFrame(rows)
t["descriptive_beta_span"] = t.pos_beta - t.neg_beta
t = t.sort_values(["descriptive_beta_span", "symbol"], ascending=[False, True]).reset_index(drop=True)
t.to_csv(OUT_DIR / "stage1_discordant_by_protein.tsv", sep="\t", index=False)

print("Discordant proteins (q_glob<0.05, non-MHC):", len(t))
print("  >=3 pos & >=3 neg:", ((t.n_pos >= 3) & (t.n_neg >= 3)).sum())
print("  >=5 pos & >=5 neg:", ((t.n_pos >= 5) & (t.n_neg >= 5)).sum())
print("  H4>=0.8 both directions:", ((t.n_pos_coloc > 0) & (t.n_neg_coloc > 0)).sum())
print("  representative extremes in different domains:", int(t.rep_extremes_in_different_domains.sum()),
      "in different disease-only domains:", int(t.rep_extremes_in_different_disease_domains.sum()), flush=True)
