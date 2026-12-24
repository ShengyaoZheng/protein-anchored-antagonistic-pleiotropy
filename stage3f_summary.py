import sys
from pathlib import Path
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent / "lib"))
from panel_spec import OUT_DIR
from align_utils import parse_bool

s2 = pd.read_csv(OUT_DIR / "stage2_candidate_summary.tsv", sep="\t")
su = pd.read_csv(OUT_DIR / "stage3b_susie_coloc.tsv", sep="\t")
mv = pd.read_csv(OUT_DIR / "stage3c_mvmr_results.tsv", sep="\t")
st = pd.read_csv(OUT_DIR / "stage3e_steiger_results.tsv", sep="\t")

rows = []
for _, r in s2.iterrows():
    for role in ["pos", "neg"]:
        pheno = r[f"{role}_pheno"]
        sus = su[(su.oid == r.oid) & (su.pheno == pheno)]
        sus_h4 = sus.susie_h4_max.iloc[0] if len(sus) else np.nan
        sus_note = sus.note.iloc[0] if len(sus) else "missing"
        ncs1 = sus.n_cs1.iloc[0] if len(sus) and "n_cs1" in sus.columns else np.nan
        ncs2 = sus.n_cs2.iloc[0] if len(sus) and "n_cs2" in sus.columns else np.nan
        row = dict(symbol=r.symbol, role=role, pheno=pheno,
                   abf_h4=r[f"lead_H4_{role}"], p12min_h4=r[f"coloc_p12_min_H4_{role}"],
                   k=int(r[f"k_p5e8_{role}"]), beta_univariate=r[f"beta_p5e8_{role}"],
                   se_uni=r[f"se_p5e8_{role}"], p_uni=r[f"p_p5e8_{role}"],
                   susie_h4=sus_h4, susie_note=sus_note, susie_ncs1=ncs1, susie_ncs2=ncs2)
        for cf in ["BMI_IRN", "HEIGHT_IRN", "CURRENT_SMOKER"]:
            m = mv[(mv.symbol == r.symbol) & (mv.role == role) & (mv.pheno == pheno) & (mv.conf == cf)]
            row[f"b_mv_{cf}"] = m.beta_protein.iloc[0] if len(m) else np.nan
            row[f"se_mv_{cf}"] = m.se_protein.iloc[0] if len(m) else np.nan
            row[f"p_mv_{cf}"] = m.p_protein.iloc[0] if len(m) else np.nan
            row[f"mv_note_{cf}"] = m.note.iloc[0] if len(m) else "missing"
        ste = st[(st.symbol == r.symbol) & (st.role == role) & (st.pheno == pheno)]
        row["steiger_p"] = ste.steiger_p.iloc[0] if len(ste) else np.nan
        row["steiger_dir"] = parse_bool(ste.correct_dir.iloc[0]) if len(ste) else False
        row["steiger_r2_exp"] = ste.r2_exp.iloc[0] if len(ste) else np.nan
        row["steiger_r2_out"] = ste.r2_out.iloc[0] if len(ste) else np.nan
        for _c in ["prevalence_at_worst_p", "r2_out_min_grid", "r2_out_max_grid", "steiger_p_min_grid",
                   "steiger_p_sample_fraction", "r2_out_sample_fraction", "sample_case_fraction",
                   "n_exp_mean", "n_out_total"]:
            row[_c] = (float(ste[_c].iloc[0]) if len(ste) and _c in ste and pd.notna(ste[_c].iloc[0]) else np.nan)
        row["steiger_dir_all_grid_concordant"] = parse_bool(ste.steiger_dir_all_grid_concordant.iloc[0]) if len(ste) and "steiger_dir_all_grid_concordant" in ste and pd.notna(ste.steiger_dir_all_grid_concordant.iloc[0]) else False
        rows.append(row)

out = pd.DataFrame(rows)
out.to_csv(OUT_DIR / "stage3_summary.tsv", sep="\t", index=False)
print("stage3 summary:", out.shape, "SuSiE ok:", int(out.susie_note.eq("ok").sum()),
      "Steiger correct:", int(out.steiger_dir.sum()), flush=True)
