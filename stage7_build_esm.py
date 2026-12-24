import json
import math
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from openpyxl import Workbook
from openpyxl.comments import Comment
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter

sys.path.insert(0, str(Path(__file__).resolve().parent / "lib"))
from panel_spec import DATA_DIR, OUT_DIR

ESM_PATH = OUT_DIR / "ESM_1.xlsx"

TITLE = "Protein-anchored antagonistic pleiotropy in the human plasma proteome: phenome-wide cis-Mendelian randomization, colocalization and external replication"
JOURNAL = "Human Genetics"
AUTHOR = "Shengyao Zheng"
AFFILIATION = "School of Public Health, Anhui Medical University, Hefei 230032, Anhui, China"
EMAIL = "15357702870@163.com"
ORCID = "0009-0003-0271-2909"

UNDERFLOW_NOTE = ("Cells displaying 0.00E+00 in P-value or q-value columns denote values below the IEEE-754 double-precision "
                  "minimum positive normal/subnormal display threshold (approximately P < 2.23 x 10^-308, IEEE-754 double-precision underflow). "
                  "The underlying numeric values are stored unchanged and are not edited. ")

GLOBAL_NOTES = (
    "All summary statistics are read directly from the pipeline output directory (analysis/out) produced by run_repro.sh; no manual numbers are pasted. "
    "Unless stated otherwise, protein instrument beta is per SD higher plasma protein (log2 or assay-standardised scale as reported by UKB-PPP pQTL), "
    "and FinnGen R12 outcome beta is log odds ratio for binary endpoints. Sample sizes (num_cases, num_controls and total_n = num_cases + num_controls) "
    "are taken from the FinnGen R12 manifest (data/manifest_r12.tsv); endpoints not listed in that manifest have blank sample-size cells (manifest covers 2,469 of 2,489 endpoints). "
    + UNDERFLOW_NOTE
    + "Downstream interpretive tiers (anchor, reference control, secondary, excluded) apply uniform rules over a non-randomly selected 12-protein deep-panel candidate set "
      "and are analytically distinct from the upstream SAP v1.0/v1.1 candidate Tier 1/2/3 rules (see S16 and S17). "
      "O63 (prolonged labour, mapped from EFEMP1 positive edge) is a post hoc exploratory mapping shown in S5b and excluded from all primary stratification and gating."
)

STR = lambda p: str(p)


def as_bool_series(s):
    return s.astype(str).str.lower().isin(["true", "1", "yes"])

def bh_qvals(p):
    p = np.asarray(p, dtype=float)
    n = len(p)
    order = np.argsort(p)
    ranked = p[order] * n / np.arange(1, n + 1, dtype=float)
    q = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(n, dtype=float)
    out[order] = np.clip(q, 0.0, 1.0)
    return out



man = pd.read_csv(DATA_DIR / "manifest_r12.tsv", sep="\t")[["phenocode", "num_cases", "num_controls"]].drop_duplicates("phenocode")
ncase_map = man.set_index("phenocode")["num_cases"].to_dict()
nctrl_map = man.set_index("phenocode")["num_controls"].to_dict()


def add_ncase_cols(df, pheno_col):
    df = df.copy()
    df["num_cases"] = df[pheno_col].map(ncase_map)
    df["num_controls"] = df[pheno_col].map(nctrl_map)
    df["total_n"] = df["num_cases"] + df["num_controls"]
    return df


s5_main = pd.read_csv(OUT_DIR / "stage5_main_table.tsv", sep="\t")
s5_sec = pd.read_csv(OUT_DIR / "stage5_secondary_table.tsv", sep="\t")
s5_exc = pd.read_csv(OUT_DIR / "stage5_exclusions.tsv", sep="\t")
tr = pd.read_csv(OUT_DIR / "stage5_tractability65.tsv", sep="\t")
s3 = pd.read_csv(OUT_DIR / "stage3_summary.tsv", sep="\t")
mr2 = pd.read_csv(OUT_DIR / "stage2_mr_results.tsv", sep="\t")
mr2_main = mr2[mr2.set == "P5e8_r205"].copy()

for d in (s5_main, s5_sec):
    if "abf_h4" not in d.columns:
        s3map = {(r.symbol, r.role): r.abf_h4 for r in s3.itertuples(index=False)}
        d["abf_h4"] = [s3map.get((s, r), np.nan) for s, r in zip(d.symbol, d.role)]

s1_df = s5_exc.copy()
if "cov_assumption" not in s1_df.columns:
    s1_df["cov_assumption"] = "descriptive_beta_contrast_only_no_pairwise_covariance_test"

s2_df = s5_sec.copy()
assert len(s2_df) > 0, "S2 secondary table is unexpectedly empty under Plan A"
s2_df["cov_assumption"] = "descriptive_beta_contrast_only_no_pairwise_covariance_test"

# Explicit sample sizes and non-ambiguous protein-level vs edge-level gate flags (Plan A rules)
s1_df = add_ncase_cols(s1_df, "pheno_r12")
s2_df = add_ncase_cols(s2_df, "pheno_r12")
for _df in (s1_df, s2_df):
    _pm = as_bool_series(_df["panukb_mapped"])
    _sd = as_bool_series(_df["steiger_dir"])
    _df["this_edge_steiger_reverse_sig"] = (~_sd) & (_df["steiger_p"] < 0.05)
    _rep_edge = _pm & (np.sign(_df["panukb_beta"]) == np.sign(_df["beta_r12"])) & (_df["panukb_p"] < 0.05)
    _df["this_mapped_edge_replicated"] = np.where(_pm, _rep_edge, pd.Series([None]*len(_df), index=_df.index, dtype=object))
    _prot_st = _df.groupby("symbol")["this_edge_steiger_reverse_sig"].transform("max").astype(bool)
    _mapped_any = _pm.groupby(_df["symbol"]).transform(lambda x: bool(x.any()))
    _prot_rep_any = _rep_edge.groupby(_df["symbol"]).transform("max").astype(bool)
    _df["protein_st_fail"] = _prot_st
    _df["protein_pk_fail"] = _mapped_any & (~_prot_rep_any)
s1_df = s1_df.rename(columns={"reason": "protein_level_reason_detail"})
assert not bool(s2_df.protein_st_fail.any()) and not bool(s2_df.protein_pk_fail.any()), "S2 secondary proteins must pass both exclusion gates"

s3_df = tr.copy()

s4_df = pd.read_csv(OUT_DIR / "stage1_discordant_by_protein.tsv", sep="\t")
s4_df["pos_total_n"] = s4_df.pos_cases + s4_df.pos_controls
s4_df["neg_total_n"] = s4_df.neg_cases + s4_df.neg_controls
s4_df["cov_assumption"] = "descriptive_beta_contrast_only_no_pairwise_covariance_test"
assert len(s4_df) == 192
assert not any("z_diff" in c or c == "rho" or "p_diff" in c or "q_diff" in c for c in s4_df.columns)

s5a_df = pd.read_csv(OUT_DIR / "stage4b_panukb_replication.tsv", sep="\t")
assert len(s5a_df) == 17
if "q_bh" not in s5a_df.columns:
    s5a_df["q_bh"] = bh_qvals(s5a_df["p_panukb"].to_numpy(dtype=float))

s5b_df = pd.read_csv(OUT_DIR / "stage4c_efemp1_labour_summary.tsv", sep="\t")
assert len(s5b_df) == 1 and s5b_df.iloc[0].symbol == "EFEMP1" and s5b_df.iloc[0].role == "pos"

s6_df = pd.read_csv(OUT_DIR / "stage4d_r13_replication.tsv", sep="\t")
assert len(s6_df) == 24

_s3_ph = {(r.symbol, r.role): r.pheno for r in s3.itertuples(index=False)}
for _d in (s5a_df, s5b_df, s6_df):
    _pcol = "pheno_r12" if "pheno_r12" in _d.columns else None
    if _pcol is not None:
        _d = add_ncase_cols(_d, _pcol)
    else:
        _phs = [(_s3_ph.get((s_, r_))) for s_, r_ in zip(_d.symbol, _d.role)]
        _d["num_cases"] = [ncase_map.get(p_, np.nan) for p_ in _phs]
        _d["num_controls"] = [nctrl_map.get(p_, np.nan) for p_ in _phs]
        _d["total_n"] = _d["num_cases"] + _d["num_controls"]
        _d["finngen_r12_pheno_for_sample_size"] = _phs
    if _d is s5a_df: s5a_df = _d
    elif _d is s5b_df: s5b_df = _d
    else: s6_df = _d


s7_df = pd.read_csv(OUT_DIR / "stage3c_mvmr_results.tsv", sep="\t")
uni_map = {(r.symbol, r.role, r.pheno): (r.beta_univariate, r.p_uni) for r in s3.itertuples(index=False)}
s7_df["beta_uni"] = [uni_map.get((s, r, p), (np.nan, np.nan))[0] for s, r, p in zip(s7_df.symbol, s7_df.role, s7_df.pheno)]
s7_df["p_uni"] = [uni_map.get((s, r, p), (np.nan, np.nan))[1] for s, r, p in zip(s7_df.symbol, s7_df.role, s7_df.pheno)]
s7_df["dir_preserved"] = np.sign(s7_df.beta_protein) == np.sign(s7_df.beta_uni)
s7_df["nom_sig_dir"] = s7_df["dir_preserved"] & (s7_df.p_protein < 0.05)
s7_df["weak_instrument_caution"] = s7_df.k_cis < 3
assert len(s7_df) == 72

ir = pd.read_csv(OUT_DIR / "stage6_instrument_robustness.tsv", sep="\t")
mres = pd.read_csv(OUT_DIR / "stage6_mr_egger.tsv", sep="\t").drop(columns=["tier"], errors="ignore")
s8_df = ir.merge(mres, on=["symbol", "role", "pheno"], how="left", suffixes=("", "_eg"))
mrg_cols = mr2_main[["symbol", "role", "endpoint", "beta", "se", "p", "se_re", "p_re", "Q", "Qdf", "Qp", "I2"]].rename(columns={
    "endpoint": "pheno", "beta": "ivw_main_beta", "se": "ivw_main_se", "p": "ivw_main_p",
    "se_re": "ivw_main_se_RE", "p_re": "ivw_main_p_RE", "Q": "ivw_Q", "Qdf": "ivw_Qdf", "Qp": "ivw_Qp", "I2": "ivw_I2"
})
s8_df = s8_df.merge(mrg_cols, on=["symbol", "role", "pheno"], how="left")
s8_df["beta_main_ci_low"] = s8_df.beta_main - 1.96 * s8_df.se_main
s8_df["beta_main_ci_high"] = s8_df.beta_main + 1.96 * s8_df.se_main
s8_df = add_ncase_cols(s8_df, "pheno")
assert len(s8_df) == 24
wml = pd.read_csv(OUT_DIR / "stage6_wm_loo.tsv", sep="\t")
assert len(wml) == 24 and wml[["symbol", "role", "pheno"]].drop_duplicates().shape[0] == 24
s8_df = s8_df.merge(wml, on=["symbol", "role", "pheno"], how="left", validate="one_to_one")
assert s8_df["wm_main_beta"].notna().all() and s8_df["wm_main_se"].notna().all()

cres = pd.read_csv(OUT_DIR / "stage6_coloc_h4h3.tsv", sep="\t").drop(columns=["tier"], errors="ignore")
p12w = pd.read_csv(OUT_DIR / "stage2_coloc_p12_wide.tsv", sep="\t")
s9_df = s3.copy()
s9_df = s9_df.merge(p12w[["symbol", "role", "ep", "H4_1e6", "H4_1e5", "H4_1e4"]], left_on=["symbol", "role", "pheno"], right_on=["symbol", "role", "ep"], how="left").drop(columns=["ep"])
s9_df = s9_df.merge(cres.drop(columns=["H4_at_p12_1e6", "H4_at_p12_1e4"], errors="ignore"), on=["symbol", "role", "pheno"], how="left")
s9_df["beta_uni_ci_low"] = s9_df.beta_univariate - 1.96 * s9_df.se_uni
s9_df["beta_uni_ci_high"] = s9_df.beta_univariate + 1.96 * s9_df.se_uni
s9_df = add_ncase_cols(s9_df, "pheno")
s9_df["prevalence_grid_min"] = 0.001
s9_df["prevalence_grid_max"] = 0.30
s9_df["r_exp"] = np.sqrt(s9_df["steiger_r2_exp"])
s9_df["r_out_worst_p"] = np.sqrt(s9_df["steiger_r2_out"])
s9_df["prevalence_source"] = "general-population prevalence sensitivity grid {0.001, 0.01, 0.05, 0.10, 0.20, 0.30}; steiger_p is worst-case maximum P across grid and steiger_dir=TRUE only if concordant direction across all grid points; sample case fraction is shown only in sample_case_fraction / steiger_p_sample_fraction columns and is NOT used as prevalence in primary Steiger"
assert len(s9_df) == 24
su_erv = pd.read_csv(OUT_DIR / "stage3b_susie_erv_comparison_metrics.tsv", sep="\t")
assert len(su_erv) == 24 and su_erv[["symbol", "pheno"]].drop_duplicates().shape[0] == 24
su_erv_keep = su_erv.rename(columns={
    "n_cs1_ervTRUE": "susie_ncs1_ervTRUE", "n_cs2_ervTRUE": "susie_ncs2_ervTRUE", "h4_ervTRUE": "susie_h4_ervTRUE",
    "conv_ervTRUE": "susie_conv_ervTRUE", "s1_sigma2_ervTRUE": "susie_s1_sigma2_ervTRUE", "s2_sigma2_ervTRUE": "susie_s2_sigma2_ervTRUE",
    "note_ervTRUE": "susie_note_ervTRUE", "s1_sigma2_ervFALSE": "susie_s1_sigma2_ervFALSE", "s2_sigma2_ervFALSE": "susie_s2_sigma2_ervFALSE",
    "n_cs2_ervFALSE": "susie_ncs2_ervFALSE_check", "h4_ervFALSE": "susie_h4_ervFALSE_check",
})[["symbol", "pheno", "susie_ncs2_ervFALSE_check", "susie_h4_ervFALSE_check",
   "susie_h4_ervTRUE", "susie_ncs1_ervTRUE", "susie_ncs2_ervTRUE", "susie_conv_ervTRUE",
   "susie_s1_sigma2_ervTRUE", "susie_s2_sigma2_ervTRUE", "susie_s1_sigma2_ervFALSE", "susie_s2_sigma2_ervFALSE", "susie_note_ervTRUE"]]
s9_df = s9_df.merge(su_erv_keep, on=["symbol", "pheno"], how="left", validate="one_to_one")
assert int(s9_df["susie_ncs2_ervFALSE_check"].fillna(-1).astype(int).eq(s9_df["susie_ncs2"].fillna(-1).astype(int)).sum()) == 24
_h4f_chk = s9_df["susie_h4_ervFALSE_check"].to_numpy(dtype=float)
_h4m_chk = s9_df["susie_h4"].to_numpy(dtype=float)
assert np.all((np.isnan(_h4f_chk) == np.isnan(_h4m_chk))) and np.nanmax(np.abs(_h4f_chk - _h4m_chk)) < 1e-12
s9_df = s9_df.drop(columns=["susie_ncs2_ervFALSE_check", "susie_h4_ervFALSE_check"])
s9_df["susie_h4_absdiff_ervTRUE"] = np.abs(s9_df["susie_h4_ervTRUE"] - s9_df["susie_h4"])
s9_erv_ncs2_same = int((s9_df["susie_ncs2_ervTRUE"] == s9_df["susie_ncs2"]).sum())
s9_erv_ncs1_same = int((s9_df["susie_ncs1_ervTRUE"] == s9_df["susie_ncs1"]).sum())
s9_erv_max_h4_diff = float(s9_df["susie_h4_absdiff_ervTRUE"].max())
s9_erv_s1_min = float(s9_df["susie_s1_sigma2_ervTRUE"].min())
s9_erv_s1_max = float(s9_df["susie_s1_sigma2_ervTRUE"].max())
s9_erv_s2_min = float(s9_df["susie_s2_sigma2_ervTRUE"].min())
s9_erv_s2_max = float(s9_df["susie_s2_sigma2_ervTRUE"].max())
s9_erv_conv_all = bool((s9_df["susie_conv_ervTRUE"].astype(str) == "11").all())

s10_df = pd.read_csv(OUT_DIR / "stage1_coloc_pair_table.tsv", sep="\t")
s10_df["pos_total_n"] = s10_df.pos_cases + s10_df.pos_controls
s10_df["neg_total_n"] = s10_df.neg_cases + s10_df.neg_controls
s10_df["cov_assumption"] = "descriptive_beta_contrast_only_no_pairwise_covariance_test"
s10_df = s10_df.merge(tr[["symbol", "n_drugs", "max_stage", "strong_tractability", "strong_modality"]], on="symbol", how="left")
s10_df = s10_df.sort_values(["n_drugs", "K", "symbol"], ascending=[False, False, True]).reset_index(drop=True)
assert len(s10_df) == 65
assert not any("z_diff" in c or c == "rho" or "rho" in c.lower().split("_") for c in s10_df.columns)

s11_df = pd.read_csv(OUT_DIR / "stage3d_efemp1_second_signal.tsv", sep="\t")
assert len(s11_df) == 2 and (s11_df.second == "rs17278665").all()
s11_df["marginal_lead_beta"] = s11_df.lead_ratio
s11_df["marginal_lead_se"] = s11_df.lead_ratio_se
s11_df["marginal_lead_p"] = s11_df.lead_ratio_p
s11_df["marginal_secondary_beta"] = s11_df.sec_ratio
s11_df["marginal_secondary_se"] = s11_df.sec_se
s11_df["marginal_secondary_p"] = s11_df.sec_p
s11_df["conditional_secondary_beta"] = s11_df.cond_ratio
s11_df["conditional_secondary_se"] = s11_df.cond_ratio_se
s11_df["conditional_secondary_p"] = s11_df.cond_p
s11_df["combined_ivw_beta"] = s11_df.beta_ivw21
s11_df["combined_ivw_se"] = s11_df.se_ivw21
s11_df["combined_ivw_p"] = s11_df.p_ivw21
s11_df = add_ncase_cols(s11_df, "pheno")
gls_all = pd.read_csv(OUT_DIR / "stage3d_efemp1_gls_crosscheck.tsv", sep="\t")
assert len(gls_all) == 5
gls_s11 = gls_all[gls_all["s11_pheno_key"].notna() & (gls_all["s11_pheno_key"].astype(str) != "")].copy()
assert len(gls_s11) == 2
gls_s11_sub = gls_s11[["s11_pheno_key", "r_prot", "R2_prot", "gls_or", "gls_lo", "gls_hi", "gls_p", "gls_Q", "gls_Qp",
                       "indep_ivw_or", "indep_ivw_lo", "indep_ivw_hi", "indep_ivw_p", "indep_ivw_Qp"]].rename(columns={
    "r_prot": "r_ld_protein_raising_alleles", "R2_prot": "R2_protein_raising_alleles",
    "gls_or": "gls_two_snp_or", "gls_lo": "gls_two_snp_lo", "gls_hi": "gls_two_snp_hi", "gls_p": "gls_two_snp_p",
    "gls_Q": "gls_two_snp_Q", "gls_Qp": "gls_two_snp_Qp",
    "indep_ivw_or": "indep_ivw21_or", "indep_ivw_lo": "indep_ivw21_lo", "indep_ivw_hi": "indep_ivw21_hi",
    "indep_ivw_p": "indep_ivw21_p", "indep_ivw_Qp": "indep_ivw21_Qp"})
s11_df = s11_df.merge(gls_s11_sub, left_on="pheno", right_on="s11_pheno_key", how="left", validate="one_to_one").drop(columns=["s11_pheno_key"])
assert s11_df["gls_two_snp_or"].notna().all() and s11_df["r_ld_protein_raising_alleles"].notna().all()
s11b_df = gls_all.drop(columns=["s11_pheno_key"]).copy()

s12_df = pd.read_csv(OUT_DIR / "stage3e_steiger_population_prevalence_sensitivity.tsv", sep="\t")
assert len(s12_df) == 144
s12_df = add_ncase_cols(s12_df, "pheno")

s13_df = pd.read_csv(OUT_DIR / "stage0_hits_3172.tsv", sep="\t")
assert len(s13_df) == 3172

s14_df = pd.read_csv(OUT_DIR / "stage0_tested_instruments_1637.tsv", sep="\t")
assert len(s14_df) == 1637

s15_df = pd.read_csv(OUT_DIR / "stage0_oid_funnel_2833.tsv", sep="\t")
assert len(s15_df) == 2833

s16_df = pd.read_csv(OUT_DIR / "stage0_sap_colocpos_novelty_1296.tsv", sep="\t")
assert len(s16_df) == 1296

s17_df = pd.read_csv(OUT_DIR / "stage0_sap_tier_summary.tsv", sep="\t")
s18_df = pd.read_csv(OUT_DIR / "stage7b_bbj_directional.tsv", sep="\t")
assert len(s18_df) > 0 and s18_df[["oid", "pheno", "bbj_pheno"]].drop_duplicates().shape[0] == len(s18_df)
s18_df = add_ncase_cols(s18_df, "pheno")
bbj_sum = json.loads((OUT_DIR / "stage7b_bbj_summary.json").read_text(encoding="utf-8"))
_b_all = bbj_sum["all_coloc_pos_1296"]
_b_t12 = bbj_sum["tier_pot_Tier1_pot_and_Tier2_subset"]
_b_sd = bbj_sum["sdccag8_angina_bbj_ang"]
tier_ledger_audit = json.loads((OUT_DIR / "tier_ledger_rebuild_audit.json").read_text(encoding="utf-8"))
assert tier_ledger_audit["tier_final_mismatches_vs_archived"] == 0 and tier_ledger_audit["tier_reason_mismatches_vs_archived"] == 0

# Dynamic counts for captions (never hardcode unverified values)
n_main_prot = int(s5_main.symbol.nunique())
n_main_edges = len(s5_main)
n_main_anchor_prot = int(s5_main.loc[s5_main.tier == "anchor", "symbol"].nunique())
n_main_ctrl_prot = int(s5_main.loc[s5_main.tier == "control", "symbol"].nunique())
n_sec_prot = int(s2_df.symbol.nunique())
n_exc_prot = int(s1_df.symbol.nunique())

n_qdom_ge2 = int((pd.read_csv(OUT_DIR / "stage1_q_test_65.tsv", sep="\t").n_disease_domains >= 2).sum())
s10_q = s10_df
n_d_dis_q05 = int(((s10_q.n_disease_domains >= 2) & (s10_q.Qp_dis_domain < 0.05)).sum())
n_dis_ge2 = int((s10_q.n_disease_domains >= 2).sum())
n_all_qdom_ge2 = int((s10_q.n_domains >= 2).sum())
n_all_qdom_q05 = int(((s10_q.n_domains >= 2) & (s10_q.Qp_domain < 0.05)).sum())
unmapped7 = sorted(set(zip(s3.symbol, s3.role)) - set(zip(s5a_df.symbol, s5a_df.role)))
unmapped7_str = ", ".join(f"{sym} {role} ({s3.loc[(s3.symbol==sym)&(s3.role==role), 'pheno'].iloc[0]})" for sym, role in unmapped7)

mvmr_kcis1 = int((s7_df.k_cis == 1).sum())
mvmr_kmin, mvmr_kmax = int(s7_df.k.min()), int(s7_df.k.max())
mvmr_kcmin, mvmr_kcmax = int(s7_df.k_cis.min()), int(s7_df.k_cis.max())
mvmr_est = int(((s7_df.k >= 3) & (s7_df.k_cis >= 1)).sum())
mvmr_ok_note = int((s7_df.note.astype(str) == "ok").sum())
mvmr_dir = int(s7_df.dir_preserved.sum())
mvmr_nomsig = int(s7_df.nom_sig_dir.sum())
mvmr_het = int((s7_df.heter_p < 0.05).sum())

p5a_nom = int(s5a_df.rep_sig.sum())
p5a_bh = int((s5a_df.q_bh < 0.05).sum())
m_s5a_main = s5a_df.merge(s5_main[["symbol", "role"]].drop_duplicates(), on=["symbol", "role"])
m_s5a_main = m_s5a_main.drop_duplicates(["symbol", "role"])

steig_main = s9_df.merge(s5_main[["symbol", "role"]].drop_duplicates(), on=["symbol", "role"])
steig_main = steig_main.drop_duplicates(["symbol", "role"])
n_sm_dir = int(steig_main.steiger_dir.sum())
n_sm_psig = int((steig_main.steiger_p < 0.05).sum())
n_sm_dir_psig = int((steig_main.steiger_dir & (steig_main.steiger_p < 0.05)).sum())
n_all_dir = int(s9_df.steiger_dir.sum())
n_all_psig = int((s9_df.steiger_p < 0.05).sum())
n_all_dir_psig = int((s9_df.steiger_dir & (s9_df.steiger_p < 0.05)).sum())

steig_sens_base = s9_df[["symbol", "role", "pheno", "steiger_dir", "steiger_p"]].rename(columns={"steiger_dir": "dir_base", "steiger_p": "p_base"})
s12_chk = s12_df.merge(steig_sens_base, on=["symbol", "role", "pheno"])
n_sens_flip_dir = int((s12_chk.steiger_dir != s12_chk.dir_base).sum())
n_sens_flip_psig = int(((s12_chk.steiger_p < 0.05) != (s12_chk.p_base < 0.05)).sum())
n_ref_flip_dir = int((as_bool_series(s9_df["steiger_dir"]) != (s9_df["steiger_r2_exp"] > s9_df["r2_out_sample_fraction"])).sum())
n_ref_flip_psig = int(((s9_df["steiger_p"] < 0.05) != (s9_df["steiger_p_sample_fraction"] < 0.05)).sum())

v_acc = "Five-element title-page metadata: "

sheets = [
    dict(name="S1_Excluded", label="Table S1", df=s1_df,
         cap=(f"Supplementary Table S1. Proteins and edges assigned to the excluded interpretive category under the uniform downstream rules "
              f"({n_exc_prot} proteins, {len(s1_df)} edges). The deep panel comprises 12 proteins (10 non-control candidate proteins plus 2 biological reference controls, 24 edges in total), all evaluated under identical rules; "
              f"exclusion is a protein-level gate outcome (all edges of an excluded protein appear in this table): "
              f"protein_st_fail = TRUE when at least one edge of the protein has steiger_dir = FALSE and steiger_p < 0.05 (significant reverse orientation); "
              f"protein_pk_fail = TRUE when the protein has at least one initial 17 ICD-10 proxy mapping but none of its mapped edges replicates in Pan-UKB (same sign as FinnGen and P < 0.05). "
              f"A protein is excluded if protein_st_fail OR protein_pk_fail is TRUE. Absence of an initial ICD-10 mapping alone NEVER causes exclusion, and H4 >= 0.80 was an entry criterion into the deep panel, not an exclusion gate. "
              f"To prevent row-level misreading, this_edge_steiger_reverse_sig and this_mapped_edge_replicated describe the individual row's edge (this_mapped_edge_replicated is blank for edges without an initial mapping), "
              f"whereas protein_st_fail, protein_pk_fail and protein_level_reason_detail summarize the protein-level gate. "
              f"Data source: stage5_exclusions.tsv (recomputed by stage5_build_tables.py). num_cases, num_controls and total_n are FinnGen R12 manifest values for pheno_r12. "
              + UNDERFLOW_NOTE)),
    dict(name="S2_Secondary", label="Table S2", df=s2_df,
         cap=(f"Supplementary Table S2. Proteins and edges assigned to the secondary interpretive category under the uniform downstream rules "
              f"({n_sec_prot} proteins, {len(s2_df)} edges: {', '.join(sorted(s2_df.symbol.unique()))}). This is a non-empty result table computed directly by code. "
              f"Anchor qualification requires at least one edge of a non-control protein to satisfy all three conditions simultaneously: upstream novelty_class == novel_screen, presence of an initial 17 ICD-10 proxy mapping, and Pan-UKB same-direction replication at P < 0.05 on that mapping. "
              + "Specific reasons each secondary protein did not qualify as an anchor: "
              + "; ".join(
                  f"{sym}: " + ", ".join(
                      f"{r.role} edge ({r.pheno_r12}) novelty={r.novelty_class_this_side}, initial mapping={'none' if not r.panukb_mapped else r.panukb_file}, "
                      f"Pan-UKB replicated={'N/A' if pd.isna(r.panukb_rep) else str(bool(r.panukb_rep))}"
                      for r in s2_df[s2_df.symbol == sym].itertuples(index=False)
                  )
                  for sym in sorted(s2_df.symbol.unique())
              ) + ". "
              f"Data source: stage5_secondary_table.tsv (recomputed by stage5_build_tables.py). All secondary proteins pass both exclusion gates (protein_st_fail = FALSE and protein_pk_fail = FALSE); column flags use the same definitions as in Table S1. num_cases, num_controls and total_n are FinnGen R12 manifest values for pheno_r12. " + UNDERFLOW_NOTE)),
    dict(name="S3_Tractability65", label="Table S3", df=s3_df,
         cap=("Supplementary Table S3. Open Targets Platform drug tractability and modality summary for the 65 proteins with bidirectional strong colocalization "
              "(posterior probability of a shared causal variant H4 >= 0.80 for both a positive and a negative endpoint association). "
              "Data source: frozen tractability65.tsv bundled in data/ (originally retrieved from Open Targets Platform GraphQL API for the 65 symbols; default pipeline run uses the frozen table without network calls; "
              "setting HG_LIVE_API=1 in run_repro.sh re-queries Open Targets live). n_drugs counts associated drug mechanisms reported by the API response; max_stage is the highest clinical stage token; "
              "strong_tractability and strong_modality summarize small-molecule/antibody tractability categories. Unit of observation is the protein (n = 65 proteins, each defined by one lead cis-pQTL in the upstream scan).")),
    dict(name="S4_Discordant", label="Table S4", df=s4_df,
         cap=(f"Supplementary Table S4. All {len(s4_df)} non-MHC proteins with bidirectional discordant associations in FinnGen R12 (at least one positive and one negative endpoint with global FDR q_glob < 0.05, single cis lead Wald ratio per pair; "
              f"screen size = 1,637 tested proteins x 2,489 endpoints = 4,074,493 tests). Representative positive and negative endpoints are the maximum positive beta and minimum negative beta respectively. "
              f"rep_extremes_in_different_domains = {int(as_bool_series(s4_df.rep_extremes_in_different_domains).sum())}/{len(s4_df)}; "
              f"rep_extremes_in_different_disease_domains (excluding non-disease classes Other, Drug-utilization, Anthropometry/lifestyle) = {int(as_bool_series(s4_df.rep_extremes_in_different_disease_domains).sum())}/{len(s4_df)}. "
              "DESCRIPTIVE CONTRAST ONLY: no covariance-adjusted effect-difference z-test or P-value is reported because cross-endpoint outcome error covariances cannot be estimated reliably without individual-level data; "
              "column cov_assumption records this explicitly. pos_cases/pos_controls and neg_cases/neg_controls give FinnGen R12 manifest cases and non-cases (non-case sample size = num_controls) for the representative endpoints. "
              "pos_pheno_z and neg_pheno_z are descriptive z-statistics of the outcome association of the representative endpoints, not difference tests. " + UNDERFLOW_NOTE)),
    dict(name="S5a_PanUKB_17", label="Table S5a", df=s5a_df,
         cap=(f"Supplementary Table S5a. External outcome-dataset replication in Pan-UK Biobank (Pan-UKB EUR) for the initial 17 ICD-10 proxy mappings across the 12 deeply tested proteins (10 non-control candidate proteins plus 2 biological reference controls) "
              f"(out of 24 deep-panel edges, 17 have an initial ICD-10 mapping; the 7 unmapped deep-panel edges are: {unmapped7_str}). "
              f"Pan-UKB GWAS SNP estimates were retrieved from Pan-UKB flat summary-statistics files after GRCh38-to-GRCh37 liftover and aligned to UKB-PPP effect alleles; "
              f"in the self-contained package they are read from the verified SNP-level snapshot data/snapshots/panukb_snp_estimates.tsv.gz (set HG_LIVE_FETCH=1 to refresh online). "
              f"Statistics: fixed-effect slope IVW through the origin with weights w = 1/SE_PanUKB^2, beta = sum(w*beta_exp*beta_panukb)/sum(w*beta_exp^2) and SE = sqrt(1/sum(w*beta_exp^2)) (reduces to the single-SNP Wald ratio beta_panukb/beta_exp when k = 1), k instruments per edge, "
              f"Cochran's Q and Q P-value (Qp), sign concordance of individual SNP betas (sign_conc), same_dir (sign of Pan-UKB IVW beta equals FinnGen R12 IVW beta), "
              f"rep_sig (same_dir and nominal P < 0.05), and q_bh (Benjamini-Hochberg FDR across these 17 tests). "
              f"Results: nominal same-direction P < 0.05 in {p5a_nom}/17 edges; BH q_bh < 0.05 in {p5a_bh}/17 edges (all same direction). "
              "These initial 17 mappings are downstream mappings, not listed in the SAP v1.0 text archived in Online Resource 2. num_cases, num_controls and total_n columns give FinnGen R12 manifest sample sizes for the matched FinnGen R12 endpoint (finngen_r12_pheno_for_sample_size; column pheno_r12 where present), provided for cross-reference with Pan-UKB estimates. " + UNDERFLOW_NOTE)),
    dict(name="S5b_EFEMP1_O63", label="Table S5b", df=s5b_df,
         cap=("Supplementary Table S5b. Post hoc exploratory external mapping of EFEMP1 positive edge to prolonged labour in Pan-UKB (ICD-10 O63, prolonged labour as a long-labour proxy for O15_LABOUR_LONG). "
              "This mapping was defined post hoc after inspecting candidate phenotypes and is NOT part of the initial 17 ICD-10 proxy mappings. "
              "Per Plan A (reviewer-aligned stratification), it is reported here and in Fig. 5 as an exploratory result only and is NOT used in any primary/secondary/excluded gating decision. "
              "Data source: stage4c_efemp1_labour_summary.tsv; same IVW formula and alignment as Table S5a. " + UNDERFLOW_NOTE)),
    dict(name="S6_R13", label="Table S6", df=s6_df,
         cap=("Supplementary Table S6. Replication in FinnGen release 13 (R13) for all 24 edges of the 12 deeply tested candidate proteins (12 proteins x 2 directional endpoints = 24 edges). "
              "Important interpretive boundary: FinnGen R13 is an updated release of the same FinnGen cohort (larger follow-up and revised endpoint definitions for 2 endpoints mapped via MAP13: C3_PROSTATE_WIDE and C3_THYROID_PAPILLARY_ADENO), "
              "so R13 is longitudinal release replication within the same Finnish cohort rather than an independent cohort; Pan-UKB (Table S5a) is an external outcome dataset providing phenotype-level replication that shares UK Biobank participants with UKB-PPP (not a non-overlapping population). "
              "Effect estimates align alleles to UKB-PPP effect allele and use fixed-effect slope IVW on the 5e-8, r^2 < 0.05 cis instrument set. "
              "In the package, R13 estimates are read from the verified SNP-level snapshot data/snapshots/r13_snp_rows.tsv.gz and endpoint list r13_phenocodes.txt (HG_LIVE_FETCH=1 refreshes online). "
              "same_dir = sign(beta_r13) equals sign(beta_r12); rep_sig = same_dir and p_r13 < 0.05. " + UNDERFLOW_NOTE)),
    dict(name="S7_MVMR_IVW", label="Table S7", df=s7_df,
         cap=(f"Supplementary Table S7. Multivariable Mendelian randomization (MVMR-IVW) adjusting separately for three cardiometabolic/lifestyle confounders (BMI_IRN, HEIGHT_IRN, CURRENT_SMOKER) across all 24 deep-panel edges (24 x 3 = {len(s7_df)} models). "
              f"Estimability rule: total instruments k >= 3, protein cis-set instruments retained in the aligned union (src in cis or both, denoted k_cis; k_cis >= 1 required), and full column rank of the exposure/confounder design matrix. "
              f"Observed distribution: k range {mvmr_kmin}-{mvmr_kmax}, k_cis range {mvmr_kcmin}-{mvmr_kcmax}; {mvmr_est}/{len(s7_df)} models meet k >= 3 and k_cis >= 1; "
              f"{mvmr_kcis1}/{len(s7_df)} models have k_cis = 1 and {int((s7_df.k_cis < 3).sum())}/{len(s7_df)} have k_cis < 3 (all {int((s7_df.k_cis < 3).sum())} models with k_cis < 3 have weak_instrument_caution = TRUE); {mvmr_ok_note}/{len(s7_df)} have note == ok. "
              f"beta_protein/se_protein/p_protein and ci_low_protein/ci_high_protein are the adjusted protein effect and 95% CI from MVMR-IVW; beta_uni/p_uni are the corresponding univariable IVW estimates on the same instrument set. "
              f"dir_preserved = sign(beta_protein) == sign(beta_uni) ({mvmr_dir}/{len(s7_df)} models); nom_sig_dir = dir_preserved and p_protein < 0.05 ({mvmr_nomsig}/{len(s7_df)} models); "
              f"heter_p < 0.05 in {mvmr_het}/{len(s7_df)} models. WEAK-INSTRUMENT CAVEAT: Sanderson-Windmeijer conditional F statistics were NOT computed; because many models retain few protein cis-set instruments "
              "(k_cis = 1 in 18 models), residual weak-instrument bias cannot be excluded. MVMR is therefore an exploratory sensitivity analysis only and is never used as a gating criterion. " + UNDERFLOW_NOTE)),
    dict(name="S8_Robustness", label="Table S8", df=s8_df,
         cap=(f"Supplementary Table S8. Instrument-selection and pleiotropy robustness for all 24 deep-panel edges, together with full main-instrument-set univariable IVW heterogeneity statistics, weighted-median estimates and leave-one-out IVW bounds. "
              "Main instrument set = cis pQTL P < 5 x 10^-8 and LD clumping r^2 < 0.05 (tag main). Alternative sets: r^2 < 0.01 (ld_r2_01), P < 1e-4 with r^2 < 0.05 (p_1e4), and P < 1e-4 with r^2 < 0.01 (p_1e4_r2_01). "
              "beta_main/se_main/p_main/k_main are the univariable fixed-effect IVW estimates on the main set; ivw_Q, ivw_Qdf, ivw_Qp, ivw_I2, ivw_main_se_RE and ivw_main_p_RE are Cochran's Q, its degrees of freedom, Q P-value, I^2 statistic, multiplicative random-effects SE and random-effects P-value for the main instrument set. "
              "egger_slope, egger_intercept and egger_int_p are MR-Egger slope, intercept and intercept P-value (directional pleiotropy test), and egger_Qp is MR-Egger Cochran Q P-value (stage6_egger_coloc.R via TwoSampleMR; MR-Egger estimable only when k >= 3). "
              "WEIGHTED MEDIAN (columns wm_<tag>_beta, wm_<tag>_se, wm_<tag>_p, wm_<tag>_ci_low, wm_<tag>_ci_high): inverse-variance weighted median of SNP ratio estimates computed with the identical weighted-median function as stage2b_mr.py (verified to agree with stage2b_mr.py beta_wm to < 1e-12); "
              "SE is the standard deviation of 10,000 nonparametric bootstrap resamples of SNP indices drawn with replacement while retaining SNP inverse-variance weights (deterministic SHA-256-derived seed fixed per symbol/role/pheno/set), and P and 95% CI (beta +/- 1.96 SE) use a two-sided normal approximation. "
              "For k = 1 the weighted median reduces exactly to the single-SNP Wald ratio and its analytic Wald SE is used for wm_<tag>_se/p/ci. "
              "LEAVE-ONE-OUT IVW BOUNDS (columns loo_ivw_<tag>_min and loo_ivw_<tag>_max, k_<tag>_wm gives the number of instruments k in each set): minimum and maximum of the leave-one-out fixed-effect inverse-variance weighted IVW estimates obtained by omitting one instrument at a time (recomputing weights among the remaining k-1 instruments, identical to stage2b_mr.py loo_min/loo_max to < 1e-12). "
              "Leave-one-out bounds are undefined and left blank for k = 1 edges (k = 1 on main set: PDLIM5 pos and neg edges, and PDLIM5 relaxed-set k = 2 edges remain too few for MR-Egger). "
              "num_cases, num_controls and total_n are FinnGen R12 manifest values for pheno. Sample size per MR model is the number of instruments k plus endpoint cases/non-cases listed. " + UNDERFLOW_NOTE)),
    dict(name="S9_ColocPrior", label="Table S9", df=s9_df,
         cap=(f"Supplementary Table S9. Combined colocalization prior sensitivity, SuSiE-colocalization under two residual-variance settings, univariable MR and Steiger directionality results for all 24 deep-panel edges (12 deeply tested proteins x 2 directional endpoints). "
              "Colocalization uses coloc.abf with default priors p1 = 1e-4, p2 = 1e-4, p12 = 1e-5 (abf_h4); H4_1e6, H4_1e5, H4_1e4 and H4_at_p12_1e3 show p12 sensitivity across [1e-6, 1e-3]; H4_over_H3 = H4/H3 and H3_default = distinct-variants posterior at default priors. "
              "SuSiE-colocalization (susieR, coverage 0.95, L = 10, max_iter = 300, LD correlation matrix from 1000 Genomes EUR phase 3 with eigenvalue floor 1e-4 PSD projection when needed): "
              "main columns susie_h4, susie_note, susie_ncs1 and susie_ncs2 correspond to explicit estimate_residual_variance = FALSE (residual variance fixed at 1). "
              "Sensitivity columns suffix _ervTRUE correspond to estimate_residual_variance = TRUE on the same PSD-cleaned LD matrix (estimating residual variance from z-scores and n), with susie_s1_sigma2_ervTRUE and susie_s2_sigma2_ervTRUE reporting the estimated exposure and outcome residual variances (under FALSE both equal 1, also recorded as susie_s1_sigma2_ervFALSE/susie_s2_sigma2_ervFALSE), "
              "and susie_h4_absdiff_ervTRUE = |susie_h4_ervTRUE - susie_h4|. "
              f"Summary of this sensitivity comparison: outcome credible-set count n_cs2 is identical between the two settings for {s9_erv_ncs2_same}/24 edges; exposure credible-set count n_cs1 is identical for {s9_erv_ncs1_same}/24 edges; "
              f"maximum absolute difference in SuSiE H4 across estimable pairs is {s9_erv_max_h4_diff:.6f}; estimated exposure residual variance under TRUE ranges {s9_erv_s1_min:.4f}-{s9_erv_s1_max:.4f} and outcome residual variance ranges {s9_erv_s2_min:.4f}-{s9_erv_s2_max:.4f}; "
              f"all fitted SuSiE exposure and outcome models converged under both settings (conv_ervFALSE and susie_conv_ervTRUE equal 11 for all 24 pairs: {bool(s9_df['susie_conv_ervTRUE'].astype(str).eq('11').all())} for ERV=TRUE). "
              "beta_univariate, se_uni, p_uni, k, beta_uni_ci_low, beta_uni_ci_high are fixed-effect IVW estimates on the main instrument set. "
              "STEIGER (population-prevalence worst-case over grid): r2_out computed with TwoSampleMR::get_r_from_lor(lor = outcome beta, af = outcome allele frequency, ncase = cases, ncontrol = non-cases, prevalence in {0.001, 0.01, 0.05, 0.10, 0.20, 0.30}); "
              "steiger_p is the worst-case maximum Steiger P across these 6 prevalence levels and steiger_dir = TRUE requires concordant direction at all 6 levels. Sample case fraction columns are audit-only and never used in primary Steiger or gating. "
              "Exposure sample size n_exp_mean is the mean n1 across cis-region variants in the colocalization input; num_cases, num_controls and total_n are FinnGen R12 manifest sample sizes. " + UNDERFLOW_NOTE)),
    dict(name="S10_Coloc65", label="Table S10", df=s10_df,
         cap=(f"Supplementary Table S10. Complete overview of all {len(s10_df)} non-MHC proteins with strong bidirectional colocalization (posterior probability H4 >= 0.80 for both a positive and a negative endpoint association). "
              "Representative endpoints are the maximum beta among H4 >= 0.80 positive edges (pos_beta, pos_pheno) and minimum beta among H4 >= 0.80 negative edges (neg_beta, neg_pheno); K is the total number of strong (H4 >= 0.80) colocalized edges for that protein. "
              "Multi-domain and heterogeneity summary (merged from stage1_q_test_65.tsv and recomputed by stage1c_qtest.py using standard Cochran's Q = sum(1/SE_i^2 (beta_i - beta_bar)^2) with df = K-1): "
              "Q/Qdf/Qp over all K strong edges; Q_domain/Qdf_domain/Qp_domain over one representative endpoint per domain (endpoint with largest |z| within each domain, n_domains distinct domains); "
              "n_disease_domains and Qp_dis_all / Qp_dis_domain after excluding the three non-disease classes Other, Drug-utilization and Anthropometry/lifestyle. "
              f"Pure disease-domain cross-domain count: {n_dis_ge2}/65 proteins span >= 2 disease domains, and {n_d_dis_q05}/{n_dis_ge2} of those (={n_d_dis_q05}/65 of all 65) have domain-representative Cochran Q P < 0.05 in disease domains "
              f"(versus {n_all_qdom_ge2}/65 spanning >= 2 domains and {n_all_qdom_q05}/{n_all_qdom_ge2} Q P < 0.05 when all domain labels including non-disease classes are counted). "
              "IMPORTANT STATISTICAL INTERPRETATION: these 65 proteins were selected BECAUSE they have opposite-sign strong-colocalized associations and domain representatives are chosen by extreme |z|, so Cochran Q P-values are post-selection descriptive heterogeneity summaries (testing homogeneity of beta, not direction difference), NOT independent confirmatory tests. "
              "NO covariance-adjusted effect-difference tests (z_diff/rho) are reported (cov_assumption = descriptive_beta_contrast_only_no_pairwise_covariance_test); rep_extremes_cross_domain = " + str(int(as_bool_series(s10_df.rep_extremes_cross_domain).sum())) + "/65 and rep_extremes_cross_disease_domain = " + str(int(as_bool_series(s10_df.rep_extremes_cross_disease_domain).sum())) + "/65 are descriptive cross-domain checks. "
              "pos_cases/pos_controls/pos_total_n and neg_cases/neg_controls/neg_total_n give FinnGen R12 manifest case, non-case and total sample sizes; cluster labels C1-C61 group instruments whose cis positions are within 1 Mb (61 independent loci). "
              "Open Targets tractability columns merged from data/tractability65.tsv. " + UNDERFLOW_NOTE)),
    dict(name="S11_EFEMP1_second", label="Table S11", df=s11_df,
         cap=("Supplementary Table S11. Secondary-signal analysis at the EFEMP1 locus (lead rs3791679 and secondary rs17278665) for the two FinnGen R12 endpoints (2 rows: " + str(s11_df.iloc[0].pheno) + " and " + str(s11_df.iloc[1].pheno) + "). "
              "LD coding convention: r_ld and R2 give the signed Pearson correlation of 1000 Genomes EUR phase 3 dosages aligned to each SNP's UKB-PPP pQTL effect allele (both EA = G: r_ld = -0.2459, R2 = 0.0605). "
              "Because G at rs3791679 raises EFEMP1 whereas G at rs17278665 lowers EFEMP1 (protein-raising allele C, exposure beta on G = -0.1776), r_ld_protein_raising_alleles (and R2_protein_raising_alleles) reports the correlation aligned to the protein-raising alleles G and C, recomputed offline from the bundled 1000 Genomes EUR dosages (n = 503 samples; r = +0.2459, r^2 = 0.0605). "
              "Conditional Wald ratios are invariant to simultaneous allele-orientation flips because numerator and denominator signs reverse together. "
              "Marginal and conditional Wald ratios: marginal_lead_* (= lead_ratio*), marginal_secondary_* (= sec_ratio*) and conditional_secondary_* (= cond_ratio*) give beta, SE and two-sided normal P per unit higher protein on the protein scale. "
              "combined_ivw_* (beta_ivw21/se_ivw21/p_ivw21) is an unweighted-LD ordinary fixed-effect IVW across 16 candidate variants including rs17278665 and is retained for completeness, not as the primary two-signal estimator. "
              "For LD-aware two-signal pooling, columns indep_ivw21_* show ordinary two-SNP IVW ignoring correlation between the two signals and gls_two_snp_* show the correlation-aware generalized least squares (GLS) two-signal estimate using R = [[1, r_prot], [r_prot, 1]] (V = R * outer(seo, seo) on outcome betas, GLS beta = (bx' W bo)/(bx' W bx), SE = sqrt(1/(bx' W bx)) with W = V^-1, beta in log-OR per unit higher protein on protein-raising alleles, reported as OR = exp(beta); gls_two_snp_Q and gls_two_snp_Qp are the 1-df Cochran Q heterogeneity statistic and its P-value from the GLS residuals). "
              "For the cross-cohort comparison with inguinal hernia datasets (including FinnGen R12/R13 K11_HERING and Pan-UKB K40 reported in Wang et al. 2026, J Cell Mol Med), see Table S11b (worksheet S11b_EFEMP1_HerniaCross). " + UNDERFLOW_NOTE)),
    dict(name="S11b_EFEMP1_HerniaCross", label="Table S11b", df=s11b_df,
         cap=("Supplementary Table S11b. Cross-cohort single-variant and two-signal correlation-aware GLS comparison at the EFEMP1 locus (rs3791679 lead and rs17278665 secondary signal; 5 dataset-endpoint rows, 2 variants per row in the bundled snapshot data/snapshots/efemp1_wang_crosscheck_snapshot.tsv). "
              "All outcome betas (bo_prot) and exposure betas (bx_prot = +0.2340 for rs3791679 and +0.1776 for rs17278665) are aligned to the protein-raising allele (G for rs3791679, C for rs17278665), so OR < 1 denotes lower odds of the outcome per SD higher plasma EFEMP1. "
              "Exposure estimates are from UKB-PPP Olink cis-pQTL (n approximately 46,600 per variant in our discovery resource). "
              "lead_* and second_* are single-variant Wald ratios; indep_ivw21_* is two-variant fixed-effect IVW treating the two signals as independent; gls_* is correlation-aware GLS using r_prot = +0.245880 (R2 = 0.060457) computed from 1000 Genomes EUR dosages (503 samples); gls_Q and gls_Qp are two-signal Cochran Q (1 df) and P-value. "
              "Published comparison values from Wang et al. (2026) J Cell Mol Med 30:e71468 (doi:10.1111/jcmm.71468) are cited in the manuscript text and were not pasted into these computed columns: their discovery used UKB-PPP Olink Explore 3072 (European n = 34,557) and FinnGen R13 K11_HERING (44,409 cases) and Pan-UKB K40 (18,291 cases; low_confidence_EUR excluded), reporting lead OR 0.483 (FinnGen R13) and 0.420 (Pan-UKB), secondary-signal OR 0.414 and 0.385, and two-signal Cochran Q P = 0.021 (FinnGen R13) and 0.348 (Pan-UKB). "
              "Here, identical outcome definitions in FinnGen R13 K11_HERING and Pan-UKB K40 yield nearly identical two-signal heterogeneity P-values (gls_Qp), whereas our original Table S11 endpoints (HERING_UNILATERAL with 953 cases and O15_LABOUR_LONG) differ in case definition and sample size. "
              "Overlap boundary: UKB-PPP participants are nested within Pan-UK Biobank and FinnGen R13 expands (rather than replaces independently of) FinnGen R12, so cross-dataset comparisons here assess endpoint definition and release consistency rather than non-overlapping population replication. " + UNDERFLOW_NOTE)),
    dict(name="S12_Steiger_PopPrev", label="Table S12", df=s12_df,
         cap=(f"Supplementary Table S12. Steiger directionality sensitivity analysis across assumed general population prevalence values for all 24 deep-panel edges. "
              f"Grid: prevalence_assumed in {{0.001, 0.01, 0.05, 0.10, 0.20, 0.30}} (6 levels x 24 edges = {len(s12_df)} rows). "
              "For binary outcomes, outcome variance explained r2_out is computed with TwoSampleMR::get_r_from_lor(lor = outcome beta, af = outcome allele frequency, ncase = FinnGen R12 cases, ncontrol = non-cases, prevalence = prevalence_assumed). "
              f"Table S9 reports the worst-case maximum P across these 6 levels and requires concordant direction at all 6 levels; relative to that Table S9 summary, across all {len(s12_df)} individual prevalence-grid rows there are {n_sens_flip_dir} direction mismatches and {n_sens_flip_psig} P<0.05 status mismatches. "
              f"Compared with the non-primary sample-case-fraction reference columns in Table S9, the primary worst-case definition changes {n_ref_flip_dir} directions and {n_ref_flip_psig} P<0.05 statuses across 24 edges (protein-level Steiger gate exclusions and interpretive tiers are unchanged). "
              "prevalence_source states the assumed prevalence grid. num_cases, num_controls and total_n are FinnGen R12 manifest values for pheno. " + UNDERFLOW_NOTE)),
    dict(name="S13_Hits3172", label="Table S13", df=s13_df,
         cap=("Supplementary Table S13. Complete table of all 3,172 non-MHC protein-endpoint hits passing global Benjamini-Hochberg FDR q_glob < 0.05 in the primary cis-MR screen "
              "(MHC excluded: instrument on chr6 between 25,000,000 and 34,000,000 GRCh38 removed). This table is recomputed from scratch by stage0_primary_scan.py inside run_repro.sh, not a static input. "
              "Primary screen design: 1,637 tested proteins (non-palindromic lead cis instrument with F >= 10 and valid FinnGen R12 outcome match) x 2,489 phenotypic endpoints (2,469 manifest endpoints plus 20 additional endpoints, including quantitative traits HEIGHT_IRN, WEIGHT_IRN, BMI_IRN and lifestyle endpoints) = 4,074,493 tests. "
              "Per protein-endpoint pair only ONE lead instrument is used, so IVW reduces exactly to the single-SNP Wald ratio beta = beta_out / beta_exp and SE = SE_out / |beta_exp| (code: stage0_primary_scan.py, z = beta/se, P = 2*Phi(-|z|)). "
              "FDR correction is Benjamini-Hochberg: q_glob across all 4,074,493 tests (primary SAP criterion), and descriptive q_prot (within protein across endpoints) and q_pheno (within endpoint across proteins) reported per SAP section 4 (never used alone as pass criteria). "
              "H0-H4 are colocalization posterior probabilities archived from the upstream SAP run for these 3,172 hit pairs (coloc.abf default priors; archived in data/upstream/coloc_abf_3172.tsv.gz with scripts in data/upstream/coloc_scripts/); "
              "9 dental/oral endpoints had no converged pair ID in the upstream archive (coloc_class = coloc_na, H4 = blank/NaN) and are retained and labelled coloc_na without altering H4. "
              "Sample sizes (num_cases, num_controls) come from FinnGen R12 manifest; domain classification is from the harmonized category mapping shared with Fig. 2. " + UNDERFLOW_NOTE)),
    dict(name="S14_LeadInstruments1637", label="Table S14", df=s14_df,
         cap=(f"Supplementary Table S14. Complete instrument table for the 1,637 lead variants actually tested in the primary cis-MR screen (1 protein = 1 lead instrument, {s14_df.oid.nunique():,} unique OIDs). "
              "Selection rule (build_instruments.py, archived and integrity-checked in Online Resource 2): within each protein's cis window, retain biallelic single-nucleotide variants with P < 5 x 10^-8, ImpMAF >= 0.01, SE > 0 and a valid rsID; "
              "form 1 Mb position clusters (adjacent variants < 1 Mb apart) and choose the minimum-P variant per cluster as independent lead. "
              "Upstream, 2,833 OIDs had cis windows (windows.tsv): 789 had 0 qualifying leads and 2,044 had 1 independent lead each; of the 2,044 leads, 308 were palindromic (A/T or C/G, excluded under SAP), leaving 1,736 non-palindromic leads with F >= 10; "
              "99 of these 1,736 had no valid aligned outcome SNP in FinnGen R12, yielding 1,637 tested proteins. "
              f"Among these 1,637 tested lead instruments (column F = (beta/se)^2), F ranges from {s14_df.F.min():,.1f} to {s14_df.F.max():,.1f} with median {s14_df.F.median():,.1f} and interquartile range {s14_df.F.quantile(0.25):,.1f}-{s14_df.F.quantile(0.75):,.1f}. "
              "Columns: oid, symbol, rsid, chrom, pos (GRCh38), ea (effect allele), oa (other allele), beta, se, p (exposure pQTL association), maf (minor allele frequency), n (exposure sample size), F, palindromic ('0'). " + UNDERFLOW_NOTE)),
    dict(name="S15_OID_Funnel_2833", label="Table S15", df=s15_df,
         cap=("Supplementary Table S15. Complete protein-by-protein (OID-level) exclusion list and flow for all 2,833 proteins with cis windows. "
              "Exact reconciliation verified by hard assertions in stage0b_upstream_funnel.py: 2,833 total OIDs = 789 with no qualifying lead at P < 5e-8 (primary_scan_status = not_tested, instrument_status = excluded_no_cis_lead_p5e8) "
              "+ 308 with a palindromic lead (excluded_palindromic_lead) + 99 non-palindromic leads with no valid outcome SNP match in FinnGen R12 (no_valid_outcome_match) + 1,637 tested proteins (tested). "
              "For those 99 OIDs, instrument_status is labelled nonpalindromic_lead_F_ge_10 to indicate they passed non-palindromic lead and F >= 10 criteria before outcome matching, while exclusion_reason records the actual reason not tested (no valid outcome SNP in R12). Every OID has its cis window bounds (GRCh38), number of cis variants passing QC and P < 5e-8, number of independent 1 Mb leads, lead SNP details (rsid, pos, alleles, beta, se, p, maf, F, palindromic status), final status and explicit exclusion_reason. "
              "Together with S14 and data/upstream/finngen_outcome_extracts.npz, any reader can rebuild the entire 4,074,493-test primary screen offline via bash run_repro.sh.")),
    dict(name="S16_SAP_ColocPos_Novelty", label="Table S16", df=s16_df,
         cap=("Supplementary Table S16. Complete upstream SAP Step 3 novelty and Step 4 tier ledgers for all 1,296 coloc_pos pairs (non-MHC q_glob < 0.05 with posterior probability of a shared causal variant PP.H4 >= 0.80). "
              "This table directly exposes the novelty search outputs and upstream SAP tier assignments so readers do not have to rely on summary labels in the text. "
              "Columns from data/novelty_final.tsv.gz: novelty_class in {novel_screen (864 pairs, 351 proteins), known (431 pairs, including 29 pairs classified known through the known_inherited cross-phenotype inheritance rule), uncertain (1 pair)}. "
              "novel_screen means no qualifying published genetic association for that protein and endpoint was retrieved in the archived search sources (PubMed strict/broad query strings in data/novelty_terms.tsv, GWAS Catalog, Open Targets Genetics; columns pm_strict_n, gwas_n_match, gwas_locus_known, ot_n_match, known_strict, known_broad, known_gwas) AFTER applying the cross-phenotype inheritance rule implemented in the archived upstream script data/upstream/coloc_scripts/novelty_final.py. "
              "SAP v1.0 specified two labels (known and novel_screen); SAP amendment v1.1 introduced cross-phenotype inheritance into known and uncertainty handling, which the implemented novelty_final.py logic realizes as the three displayed novelty_class categories. "
              "INTERPRETIVE BOUNDARY: novelty labels reflect literature-search coverage, query terms and search-source indexing at the time of the upstream scan (performed during the upstream scan cycle immediately before the full 2,489-endpoint FinnGen R12 screen was run, using the archived fixed query strings), NOT proof of biological novelty. "
              "Columns from data/sens100_all.tsv (beta, se, dir_consistent, pass_p): +/-100 kb local sensitivity around the lead variant (sens_result values pass_p, dir_only, no_sig_in_100kb, fail, no_aligned_outcome_snp). "
              "Upstream tier columns from archived tier_table_final.tsv.gz: tier_pot is the initial SAP-defined candidate tier generated by deterministic rules (tier_pot distribution: Tier1_pot 764, Tier2 431, Tier3 101); tier_final is a partial post hoc adjudication ledger (distribution: Tier1_cons 9, Tier1_pot_pending 737, Tier2 449, Tier3 101) reflecting upstream SuSiE on only 23 of the 1,296 pairs (21 numeric H4, 2 no_summary), manual review on 15 pairs, and +/-500 kb direction checks, with tier_reason giving the exact reason category; 737 Tier1_pot pairs never underwent SuSiE adjudication and remain pending. "
              "These upstream SAP tiers are analytically distinct from this paper's downstream interpretive anchor/secondary/excluded categories and are not used for downstream gating. " + UNDERFLOW_NOTE)),
    dict(name="S17_SAP_Tier_Ledger", label="Table S17", df=s17_df,
         cap=(f"Supplementary Table S17. SAP v1.0/v1.1 upstream funnel, statistical thresholds and candidate/adjudication tier summary ({{len(s17_df)}} rows, 6 columns), cross-checked at runtime against recomputed primary-scan outputs. "
              "SAP v1.0 preceded the full 2,489-endpoint FinnGen R12 screen and SAP amendment v1.1 (v1.1 text bundled in Online Resource 2) documented subsequent refinements after single-SNP ABF colocalization and strict PubMed retrieval. "
              "Transparency statement retained from SAP: prior to SAP v1.0, the author had inspected BBJ v1 full-scan results (574 global q_glob hits), an earlier FinnGen round (94 proteins) and an alphabetically ordered FinnGen pilot (first 314 endpoints); SAP v1.0 is therefore a version-controlled internal statistical analysis plan with documented prior pilot/partial-scan exposure, not a blinded prospective protocol. "
              "SAP-specified primary thresholds: non-palindromic single-lead Wald/IVW, global BH q_glob < 0.05, MHC exclusion (chr6:25-34 Mb), coloc H4 >= 0.80, +/-100 kb sensitivity and literature/GWAS-Catalog novelty assessment. BBJ v1 was a cross-ancestry directional reference only and never entered FDR families or gating (directional results for current coloc_pos pairs are reported in Table S18). "
              "Per SAP section 4, three FDR calibres are reported without hiding negatives: non-MHC q_glob < 0.05 = 3,172 pairs (747 proteins), non-MHC q_prot < 0.05 = 4,335 pairs, non-MHC q_pheno < 0.05 = 6,949 pairs. "
              "Upstream coloc classes: coloc_pos 1,296, coloc_suggest 311, coloc_no 1,556, coloc_na 9 (sum = 3,172). Initial candidate tiers tier_pot: Tier1_pot 764, Tier2 431, Tier3 101. Partial post hoc adjudication ledger tier_final: Tier1_cons 9, Tier1_pot_pending 737, Tier2 449, Tier3 101 "
              "(independently rebuilt from bundled upstream SuSiE, manual-review and +/-500 kb inputs by stage0c_rebuild_tier_ledger.py with 0/1,296 mismatches against both archived tier_final and tier_reason; file-integrity verification records of the SAP document and its seven specified scripts are documented in the archive README inside Online Resource 2). "
              "Data source: recomputed stage0 outputs cross-checked with data/upstream/stage_summary.json and data/upstream/tier_table_final.tsv.gz. " + UNDERFLOW_NOTE)),
    dict(name="S18_BBJ_Directional", label="Table S18", df=s18_df,
         cap=(f"Supplementary Table S18. Exploratory cross-ancestry BBJ directional reference for all 1,296 coloc_pos pairs (complete long table of {{len(s18_df)}} unique (oid, pheno, bbj_pheno) combinations, with num_cases/num_controls/total_n referring to the FinnGen R12 endpoint in column pheno). "
              "Design: exposure is the SAME UKB-PPP European cis lead instrument used in the FinnGen primary screen (one non-palindromic lead variant per protein; single-SNP Wald ratio beta_bbj = beta_out_BBJ / beta_exp_UKBPPP, so k = 1 for every tested BBJ entry); outcomes are BBJ hum0197 v3 BBJ-only GWAS in Japanese participants (182 binary SAIGE and 38 quantitative BOLT phenotypes, 220 phenotypes total; effect alleles harmonized across SAIGE Allele2 and BOLT ALLELE1 conventions in the upstream BBJ scan). "
              "Matching: hg38 UKB-PPP/FinnGen lead instruments were matched to hg19 BBJ summary statistics by rsID; only ~63% of non-palindromic European lead rsIDs are present in a typical BBJ outcome file because of lower allele frequencies and rsID availability in Japanese samples (upstream BBJ scan tested 1,116 of 1,736 non-palindromic lead proteins). EUR-to-EAS allele-frequency differences are substantial (upstream median |delta MAF| 0.105, 95th percentile 0.32) and single-SNP LD differs across ancestries. "
              "SAP mapping coverage: the SAP-defined MAP (reproduced in data/upstream/ledger_inputs/bbj_trait_map.json) maps 31 FinnGen phenocodes to 31 distinct BBJ target phenotypes; it is used exactly as specified upstream and no new trait pairs are added post hoc. FinnGen endpoints not in MAP receive one row per FinnGen pair with direction_class = no_bbj_mapping ("
              f"{_b_all['class_counts_including_untested'].get('no_bbj_mapping', 0):,} rows); mapped targets for which the lead rsID was not tested in that BBJ GWAS receive direction_class = not_tested_in_bbj ({_b_all['class_counts_including_untested'].get('not_tested_in_bbj', 0):,} rows). "
              f"Among all 1,296 coloc_pos pairs, {_b_all['pairs_with_sap_bbj_mapping']} have an SAP BBJ mapping and {_b_all['unique_finngen_pairs_with_at_least_one_bbj_test']} have at least one tested BBJ outcome estimate ({_b_all['tested_finngen_bbj_combinations']} tested FinnGen-BBJ phenotype combinations). "
              "Mutually exclusive direction classes on tested combinations compare sign(beta_bbj) with sign(beta_main_finngen) (FinnGen R12 single-lead MR beta_main): "
              f"concordant_fdr = concordant sign with BBJ global Benjamini-Hochberg q_glob < 0.05 ({_b_all['concordant_q_glob_lt_0p05_combos']} combos), "
              f"concordant_nominal_only = concordant sign with 0.05 <= q_glob and nominal P < 0.05 ({_b_all['class_counts_including_untested'].get('concordant_nominal_only', 0)}), "
              f"concordant_ns = concordant sign with P >= 0.05 ({_b_all['class_counts_including_untested'].get('concordant_ns', 0)}), "
              f"opposite_fdr = opposite sign with q_glob < 0.05 ({_b_all['opposite_q_glob_lt_0p05_combos']}), "
              f"opposite_nominal_only = opposite sign with P < 0.05 and q_glob >= 0.05 ({_b_all['class_counts_including_untested'].get('opposite_nominal_only', 0)}), "
              f"opposite_ns = opposite sign with P >= 0.05 ({_b_all['class_counts_including_untested'].get('opposite_ns', 0)}). "
              f"Total concordant nominal P < 0.05 combinations = {_b_all['concordant_p_lt_0p05_combos']} vs opposite nominal P < 0.05 combinations = {_b_all['opposite_p_lt_0p05_combos']} out of {_b_all['tested_finngen_bbj_combinations']} tested combinations; "
              f"at the FinnGen pair level, {_b_all['finngen_pairs_with_any_concordant_p_lt_0p05']} tested pairs have at least one concordant nominal P < 0.05 BBJ estimate versus {_b_all['finngen_pairs_with_any_opposite_p_lt_0p05']} with at least one opposite nominal P < 0.05 estimate ("
              f"{_b_all['finngen_pairs_with_both_concordant_and_opposite_p_lt_0p05']} pairs have both). "
              f"On the upstream Tier1_pot + Tier2 candidate subset ({_b_t12['unique_finngen_pairs_total']:,} coloc_pos pairs, {_b_t12['unique_finngen_pairs_with_at_least_one_bbj_test']} tested unique pairs, {_b_t12['tested_finngen_bbj_combinations']} tested combinations), counts reproduce the upstream cross-ancestry summary exactly: "
              f"{_b_t12['concordant_q_glob_lt_0p05_combos']} concordant q_glob<0.05 + {_b_t12['class_counts_including_untested'].get('concordant_nominal_only', 0)} concordant nominal-only = {_b_t12['concordant_p_lt_0p05_combos']} concordant P<0.05, {_b_t12['class_counts_including_untested'].get('concordant_ns', 0)} concordant NS, {_b_t12['class_counts_including_untested'].get('opposite_ns', 0)} opposite NS, {_b_t12['opposite_p_lt_0p05_combos']} opposite nominal P<0.05. "
              "q_glob is BBJ's own genome-wide phenome scan BH q-value across 244,591 tests in that upstream BBJ scan, NOT our 4,074,493-test FinnGen scan. Main-panel note: among the 10 main-panel edges, SDCCAG8 endpoints map to BBJ cardiovascular phenotypes; SDCCAG8-I9_ANGINA maps to BBJ Ang (beta = "
              f"{_b_sd['beta']:.4f}, SE = {_b_sd['se']:.4f}, P = {_b_sd['p']:.3f}, q_glob = {_b_sd['q_glob']:.3f}, class = {_b_sd['direction_class']}), direction-concordant with FinnGen but non-significant in BBJ. "
              "INTERPRETIVE BOUNDARY: BBJ entries are cross-ancestry single-SNP directional references using European exposure instruments on Japanese outcomes, not independent instrument validation; they are excluded from all FDR families and protein gating. " + UNDERFLOW_NOTE)),

]


wb = Workbook()
cover = wb.active
cover.title = "Cover"
cover.sheet_view.showGridLines = True

thin = Side(border_style="thin", color="BFBFBF")
border = Border(left=thin, right=thin, top=thin, bottom=thin)
font_black = Font(name="Arial", size=10, color="000000")
font_bold = Font(name="Arial", size=10, bold=True, color="000000")
font_title = Font(name="Arial", size=13, bold=True, color="000000")
fill_header = PatternFill(start_color="E8E8E8", end_color="E8E8E8", fill_type="solid")
fill_meta = PatternFill(start_color="F5F5F5", end_color="F5F5F5", fill_type="solid")

cover_rows = [
    ("Manuscript title", TITLE),
    ("Journal", JOURNAL),
    ("Author", AUTHOR + " (sole author and corresponding author)"),
    ("Affiliation", AFFILIATION),
    ("E-mail", EMAIL),
    ("ORCID", ORCID),
    ("Electronic supplementary material", "Online Resource 1 (ESM_1.xlsx). Online Resource 2 (ESM_2.zip) contains the complete self-contained reproducible code package."),
]
r_idx = 1
cover.cell(r_idx, 1, "Electronic Supplementary Material 1 (ESM_1.xlsx)").font = font_title
r_idx += 2
for k, v in cover_rows:
    c1 = cover.cell(r_idx, 1, k)
    c2 = cover.cell(r_idx, 2, v)
    c1.font = font_bold
    c2.font = font_black
    c1.fill = fill_meta
    c1.border = border
    c2.border = border
    c1.alignment = Alignment(vertical="top", wrap_text=True)
    c2.alignment = Alignment(vertical="top", wrap_text=True)
    r_idx += 1

r_idx += 1
UNIFORM_FOOTNOTE_LINE = "0.00E+00 denotes P < 2.2x10^-308 (IEEE-754 double-precision underflow to zero). Underlying numeric values are unchanged. This exact uniform line is also set in the page footer of every worksheet containing such cells and attached as an individual cell comment on each affected cell (no extra rows are inserted into data ranges so row/column counts remain exact for programmatic readers)."
uc1 = cover.cell(r_idx, 1, "Uniform P-value underflow footnote (0.00E+00)")
uc2 = cover.cell(r_idx, 2, UNIFORM_FOOTNOTE_LINE)
uc1.font = Font(name="Arial", size=10, bold=True, color="000000")
uc2.font = Font(name="Arial", size=10, bold=True, color="000000")
uc1.fill = fill_meta
uc1.border = border; uc2.border = border
uc1.alignment = Alignment(vertical="top", wrap_text=True)
uc2.alignment = Alignment(vertical="top", wrap_text=True)
cover.row_dimensions[r_idx].height = 46
r_idx += 1
cover.cell(r_idx, 1, "Global notes for all sheets").font = font_bold
cover.cell(r_idx, 2, GLOBAL_NOTES).font = font_black
cover.cell(r_idx, 2).alignment = Alignment(vertical="top", wrap_text=True)
cover.cell(r_idx, 1).alignment = Alignment(vertical="top", wrap_text=True)
cover.row_dimensions[r_idx].height = 150
r_idx += 2

h1 = cover.cell(r_idx, 1, "Table number and worksheet name")
h2 = cover.cell(r_idx, 2, "Full caption (data source, sample size, statistical methods, thresholds, and interpretation boundaries)")
for c in (h1, h2):
    c.font = font_bold
    c.fill = fill_header
    c.border = border
    c.alignment = Alignment(vertical="center", wrap_text=True)
cover.freeze_panes = f"A{r_idx + 1}"
r_idx += 1

# Runtime caption hygiene: keep captions consistent with offline driver and non-jargon wording
_cap_fixes = [
    ("default pipeline run uses the frozen table without network calls; setting HG_LIVE_API=1 in run_repro.sh re-queries Open Targets live", "offline driver run_repro.sh uses this frozen table throughout with network calls disabled"),
    ("(set HG_LIVE_FETCH=1 to refresh online). ", "read by run_repro.sh offline without network calls. "),
    ("(HG_LIVE_FETCH=1 refreshes online). ", "read offline by run_repro.sh. "),
    ("Per Plan A (reviewer-aligned stratification), it is reported here and in Fig. 5 as an exploratory result only and is NOT used in any primary/secondary/excluded gating decision. ", "It is reported here and in Fig. 5 as an exploratory result only and is never used in any protein-tier or gating decision. "),
    ("(k_cis = 1 in 18 models)", f"(k_cis = 1 in {int((s7_df.k_cis == 1).sum())} models)"),
]
for _sh in sheets:
    for _a, _b in _cap_fixes:
        _sh["cap"] = _sh["cap"].replace(_a, _b)
        _sh["cap"] = _sh["cap"].replace("{len(s17_df)}", str(len(s17_df))).replace("{len(s18_df)}", str(len(s18_df)))
    if _sh["name"] == "S8_Robustness":
        _sh["cap"] += " For the main set (tag main), these are explicitly named wm_main_beta, wm_main_se, wm_main_ci_low, wm_main_ci_high, wm_main_p, loo_ivw_main_min and loo_ivw_main_max."
for item in sheets:
    c1 = cover.cell(r_idx, 1, f"{item['label']} ({item['name']})")
    c2 = cover.cell(r_idx, 2, item["cap"])
    c1.font = font_bold
    c2.font = font_black
    c1.border = border
    c2.border = border
    c1.alignment = Alignment(vertical="top", wrap_text=True)
    c2.alignment = Alignment(vertical="top", wrap_text=True)
    est_lines = max(3, min(28, math.ceil(len(item["cap"]) / 125)))
    cover.row_dimensions[r_idx].height = est_lines * 14.5
    r_idx += 1

cover.column_dimensions["A"].width = 34
cover.column_dimensions["B"].width = 135

p_col_keywords = ("p_", "pval", "_p", "q_glob", "q_prot", "q_pheno", "q_bh", "Qp", "Qp_", "heter_p", "steiger_p", "p12min")
def is_p_column(col_name):
    c = col_name.lower()
    if "chrom" in c or "pos" in c or "group" in c:
        return False
    return ("q_glob" in c or "q_prot" in c or "q_pheno" in c or "q_bh" in c or c.endswith("qp") or c.startswith("qp_")
            or c == "p" or c.endswith("_p") or "_p_" in c or c.startswith("p_") or "pval" in c or c in ("p_uni", "p_main", "p_protein"))


underflow_zero_total = 0
sheets_with_underflow_footer = []
for item in sheets:
    ws = wb.create_sheet(title=item["name"])
    underflow_zero_cells_in_sheet = 0
    df = item["df"].copy()
    df.columns = [str(c) for c in df.columns]
    comment_text = f"{item['label']} - {item['name']}\n\n{item['cap']}"
    for j, col in enumerate(df.columns, start=1):
        cell = ws.cell(1, j, col)
        cell.font = font_bold
        cell.fill = fill_header
        cell.alignment = Alignment(vertical="center", wrap_text=True)
        if j == 1:
            cell.comment = Comment(comment_text, "Author", height=480, width=720)
        elif is_p_column(col) or col in ("H4", "abf_h4", "susie_h4"):
            cell.comment = Comment(UNDERFLOW_NOTE, "Author", height=150, width=480)
    for i, row in enumerate(df.itertuples(index=False, name=None), start=2):
        for j, val in enumerate(row, start=1):
            if val is None or (isinstance(val, float) and np.isnan(val)):
                cell = ws.cell(i, j, None)
            elif isinstance(val, (np.bool_, bool)):
                cell = ws.cell(i, j, bool(val))
            elif isinstance(val, (np.integer,)):
                cell = ws.cell(i, j, int(val))
            elif isinstance(val, (np.floating, float)):
                cell = ws.cell(i, j, float(val) if math.isfinite(float(val)) else None)
            else:
                sval = str(val)
                if sval.lower() in ("nan", "none", "<na>"):
                    cell = ws.cell(i, j, None)
                else:
                    cell = ws.cell(i, j, sval)
            cell.font = font_black
            if isinstance(cell.value, float) and is_p_column(df.columns[j - 1]):
                cell.number_format = "0.00E+00"
                if float(cell.value) == 0.0:
                    cell.comment = Comment("0.00E+00 denotes P < 2.2x10^-308 (IEEE-754 double-precision underflow to zero); the underlying numeric value is unchanged.", "Author", height=90, width=360)
                    underflow_zero_cells_in_sheet += 1
                    underflow_zero_total += 1
    ws.freeze_panes = "B2"
    ws.auto_filter.ref = f"A1:{get_column_letter(len(df.columns))}{len(df) + 1}"
    for j, col in enumerate(df.columns, start=1):
        sample_vals = [str(col)] + [str(df.iloc[k, j - 1]) for k in range(min(len(df), 60)) if df.iloc[k, j - 1] is not None and pd.notna(df.iloc[k, j - 1])]
        w = max(len(s) for s in sample_vals) + 3 if sample_vals else 12
        ws.column_dimensions[get_column_letter(j)].width = min(max(w, 10), 42)
    if underflow_zero_cells_in_sheet > 0:
        # Visible uniform footnote in the worksheet page footer (page-layout view and printout) without adding rows to data range
        ws.oddFooter.center.text = "0.00E+00 denotes P < 2.2x10^-308 (underflow; underlying values unchanged)"
        ws.oddFooter.center.size = 9
        ws.oddFooter.center.font = "Arial"
        ws.oddFooter.center.color = "000000"
        sheets_with_underflow_footer.append(item["name"])

wb.save(ESM_PATH)

# verify all fonts in workbook are black or default (no blue text)
from openpyxl import load_workbook
wb2 = load_workbook(ESM_PATH)
blue_fonts = 0
for ws in wb2.worksheets:
    for row in ws.iter_rows():
        for c in row:
            if c.font and c.font.color and c.font.color.type == "rgb":
                rgb = str(c.font.color.rgb)[-6:]
                if rgb.upper() not in ("000000",):
                    blue_fonts += 1
assert blue_fonts == 0, f"non-black font cells: {blue_fonts}"

import re as _re
_expected_sheets = ['Cover', 'S1_Excluded', 'S2_Secondary', 'S3_Tractability65', 'S4_Discordant', 'S5a_PanUKB_17', 'S5b_EFEMP1_O63', 'S6_R13', 'S7_MVMR_IVW', 'S8_Robustness', 'S9_ColocPrior', 'S10_Coloc65', 'S11_EFEMP1_second', 'S11b_EFEMP1_HerniaCross', 'S12_Steiger_PopPrev', 'S13_Hits3172', 'S14_LeadInstruments1637', 'S15_OID_Funnel_2833', 'S16_SAP_ColocPos_Novelty', 'S17_SAP_Tier_Ledger', 'S18_BBJ_Directional']
assert wb2.sheetnames == _expected_sheets, f"Sheet list mismatch: {wb2.sheetnames}"
assert len(wb2.sheetnames) == 21 and len(sheets) == 20
_banned_esm = _re.compile(r"(?i)regist\w*|(?<![A-Za-z])lock(?:ed|ing|s)?(?![A-Za-z])|18:24|Asia/Shanghai|2026-12-2[23]|\bMD5\b|[0-9a-fA-F]{32}|\{(?:len|int|float|str|_b_)[^}]*\}")
_bad_esm = []
for _ws in wb2.worksheets:
    for _row in _ws.iter_rows():
        for _c in _row:
            _texts = ([_c.value] if isinstance(_c.value, str) else []) + ([_c.comment.text] if _c.comment else [])
            for _t in _texts:
                _m = _banned_esm.search(_t)
                if _m:
                    _bad_esm.append((_ws.title, _c.coordinate, _m.group(0)))
assert not _bad_esm, f"Disallowed audit-lock strings in ESM_1: {_bad_esm[:10]}"
assert float(s14_df["F"].median()) > 0
meta = dict(
    title=TITLE, journal=JOURNAL, author=AUTHOR, affiliation=AFFILIATION, email=EMAIL,
    n_sheets_total=len(wb2.sheetnames), data_sheets=len(sheets), sheet_names=wb2.sheetnames,
    s14_F_min=float(s14_df.F.min()), s14_F_median=float(s14_df.F.median()), s14_F_max=float(s14_df.F.max()),
    s9_erv_ncs2_identical_n=s9_erv_ncs2_same, s9_erv_ncs1_identical_n=s9_erv_ncs1_same, s9_erv_max_abs_h4_diff=s9_erv_max_h4_diff,
    s9_erv_all_converged=bool(s9_erv_conv_all), s9_erv_s1_sigma2_min=s9_erv_s1_min, s9_erv_s1_sigma2_max=s9_erv_s1_max,
    s9_erv_s2_sigma2_min=s9_erv_s2_min, s9_erv_s2_sigma2_max=s9_erv_s2_max,
    s18_long_rows=int(len(s18_df)), s18_all_coloc_pos_summary=_b_all, s18_tier12_subset_summary=_b_t12,
    main_n_prot=n_main_prot, main_n_edges=n_main_edges, sec_n_prot=n_sec_prot, exc_n_prot=n_exc_prot,
    s8_ivw_Qp05_main=int((s8_df.merge(s5_main[["symbol", "role"]].drop_duplicates(), on=["symbol", "role"]).drop_duplicates(["symbol", "role"]).ivw_Qp < 0.05).sum()),
    s9_sm_dir=n_sm_dir, s9_sm_psig=n_sm_psig, s9_sm_dir_psig=n_sm_dir_psig,
    s9_all_dir=n_all_dir, s9_all_psig=n_all_psig, s9_all_dir_psig=n_all_dir_psig,
    s12_flip_dir=n_sens_flip_dir, s12_flip_psig=n_sens_flip_psig,
    underflow_zero_cells=underflow_zero_total, sheets_with_underflow_footer=sheets_with_underflow_footer,
)
(OUT_DIR / "esm_build_meta.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")
print("ESM_1.xlsx written:", ESM_PATH, "sheets:", len(wb2.sheetnames), "data sheets:", len(sheets), flush=True)
print(json.dumps(meta, indent=2), flush=True)
