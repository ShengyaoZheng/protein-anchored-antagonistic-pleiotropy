import sys
from pathlib import Path
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent / "lib"))
from panel_spec import DATA_DIR, OUT_DIR, CANDS

pair = pd.read_csv(OUT_DIR / "stage1_coloc_pair_table.tsv", sep="\t")
mr = pd.read_csv(OUT_DIR / "stage2_mr_results.tsv", sep="\t")
p12 = pd.read_csv(OUT_DIR / "stage2_coloc_p12.tsv", sep="\t")
sens_file = DATA_DIR / "sens100_all.tsv"
sens = pd.read_csv(sens_file, sep="\t") if sens_file.exists() else pd.DataFrame(columns=["oid", "pheno", "sens_result"])

max_h3_map = p12.groupby("pair")["H3"].max().to_dict()

wide_rows = []
for _, g in p12.groupby("pair", sort=False):
    g0 = g.iloc[0]
    oid_s = g0["pair"].split("__")[0]
    ph_s = g0["pair"][len(oid_s) + 2:]
    by_p = g.set_index("p12")["H4"].to_dict()
    wide_rows.append(dict(oid=oid_s, ep=ph_s, H4_1e6=by_p.get(1e-6, np.nan), H4_1e5=by_p.get(1e-5, np.nan), H4_1e4=by_p.get(1e-4, np.nan)))
wide = pd.DataFrame(wide_rows)


def get_mr(sym, role, st):
    r = mr[(mr.symbol == sym) & (mr.role == role) & (mr.set == st)]
    return r.iloc[0] if len(r) else None


def get_sens(oid, pheno):
    r = sens[(sens.oid == oid) & (sens.pheno == pheno)]
    return r.sens_result.iloc[0] if len(r) else "NA"


rows = []
for sym in CANDS:
    p = pair[pair.symbol == sym].iloc[0]
    oid = p.oid
    row = dict(
        symbol=sym, oid=oid, pos_pheno=p.pos_pheno, neg_pheno=p.neg_pheno,
        lead_beta_pos=p.pos_beta, lead_beta_neg=p.neg_beta,
        lead_p_pos=p.pos_p, lead_p_neg=p.neg_p,
        lead_H4_pos=p.pos_H4, lead_H4_neg=p.neg_H4,
    )
    for role, ep in [("pos", p.pos_pheno), ("neg", p.neg_pheno)]:
        w = wide[(wide.oid == oid) & (wide.ep == ep)]
        if len(w):
            w = w.iloc[0]
            min_h4 = float(np.nanmin([w.H4_1e6, w.H4_1e5, w.H4_1e4]))
        else:
            min_h4 = np.nan
        row[f"coloc_p12_min_H4_{role}"] = min_h4
        row[f"coloc_p12_max_H3_{role}"] = max_h3_map.get(f"{oid}__{ep}", np.nan)
        for st, tag in [("P5e8_r205", "p5e8"), ("P1e4_r205", "p1e4")]:
            m = get_mr(sym, role, st)
            row[f"k_{tag}_{role}"] = m.k if m is not None else np.nan
            row[f"beta_{tag}_{role}"] = m.beta if m is not None else np.nan
            row[f"se_{tag}_{role}"] = m.se if m is not None else np.nan
            row[f"p_{tag}_{role}"] = m.p if m is not None else np.nan
            row[f"Qp_{tag}_{role}"] = m.Qp if m is not None else np.nan
            row[f"I2_{tag}_{role}"] = m.I2 if m is not None else np.nan
            row[f"wm_{tag}_{role}"] = m.beta_wm if m is not None else np.nan
        row[f"sens100_{role}"] = get_sens(oid, ep)
    rows.append(row)

s = pd.DataFrame(rows)
cols = ["symbol", "oid", "pos_pheno", "neg_pheno", "lead_beta_pos", "lead_beta_neg", "lead_p_pos", "lead_p_neg",
        "lead_H4_pos", "lead_H4_neg",
        "coloc_p12_min_H4_pos", "coloc_p12_max_H3_pos", "k_p5e8_pos", "beta_p5e8_pos", "se_p5e8_pos",
        "p_p5e8_pos", "Qp_p5e8_pos", "I2_p5e8_pos", "wm_p5e8_pos", "k_p1e4_pos", "beta_p1e4_pos", "se_p1e4_pos", "p_p1e4_pos", "Qp_p1e4_pos", "I2_p1e4_pos",
        "wm_p1e4_pos", "sens100_pos",
        "coloc_p12_min_H4_neg", "coloc_p12_max_H3_neg", "k_p5e8_neg", "beta_p5e8_neg", "se_p5e8_neg",
        "p_p5e8_neg", "Qp_p5e8_neg", "I2_p5e8_neg", "wm_p5e8_neg", "k_p1e4_neg", "beta_p1e4_neg", "se_p1e4_neg", "p_p1e4_neg", "Qp_p1e4_neg", "I2_p1e4_neg",
        "wm_p1e4_neg", "sens100_neg"]
s = s[cols]
s.to_csv(OUT_DIR / "stage2_candidate_summary.tsv", sep="\t", index=False)

wide2 = []
for _, r in s.iterrows():
    for role in ["pos", "neg"]:
        ep = r[f"{role}_pheno"]
        w = wide[(wide.ep == ep) & (wide.oid == r.oid)]
        vals = w.iloc[0] if len(w) else None
        wide2.append(dict(symbol=r.symbol, role=role, ep=ep,
                          H4_1e6=vals.H4_1e6 if vals is not None else np.nan,
                          H4_1e5=vals.H4_1e5 if vals is not None else np.nan,
                          H4_1e4=vals.H4_1e4 if vals is not None else np.nan))
pd.DataFrame(wide2).to_csv(OUT_DIR / "stage2_coloc_p12_wide.tsv", sep="\t", index=False)

tr_file = OUT_DIR / "stage5_tractability65.tsv"
drugs = pd.read_csv(tr_file, sep="\t").set_index("symbol")["n_drugs"].to_dict() if tr_file.exists() else {}
rep = []
for _, r in s.iterrows():
    def fmt(role):
        return f"{r[f'beta_p5e8_{role}']:.2f} ({r[f'se_p5e8_{role}']:.2f}), {r[f'p_p5e8_{role}']:.1e}"
    rep.append(dict(
        symbol=r.symbol, k=int(r.k_p5e8_pos), pos=r.pos_pheno, pos_ivw=fmt("pos"), pos_Qp=r.Qp_p5e8_pos,
        neg=r.neg_pheno, neg_ivw=fmt("neg"), neg_Qp=r.Qp_p5e8_neg,
        H4_1e6=f"{r.coloc_p12_min_H4_pos:.2f}/{r.coloc_p12_min_H4_neg:.2f}",
        sens=f"{r.sens100_pos}/{r.sens100_neg}", drugs=int(drugs.get(r.symbol, 0)),
    ))
pd.DataFrame(rep).to_csv(OUT_DIR / "stage2_report_table.tsv", sep="\t", index=False)

assert len(s) == 12
print("stage2 summary:", len(s), flush=True)
