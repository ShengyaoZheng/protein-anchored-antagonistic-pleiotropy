import json
import sys
from pathlib import Path
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent / "lib"))
from panel_spec import DATA_DIR, OUT_DIR
from domain_utils import assign_domains

UP = DATA_DIR / "upstream"
OUT_DIR.mkdir(parents=True, exist_ok=True)

win = pd.read_csv(DATA_DIR / "windows.tsv", sep="\t")
ins_sum = pd.read_csv(UP / "instruments_summary.tsv", sep="\t")
li = pd.read_csv(UP / "lead_instruments.tsv", sep="\t", dtype={"palindromic": str})
tested = pd.read_csv(OUT_DIR / "stage0_tested_proteins_1637.tsv", sep="\t")
tested_set = set(tested.oid.astype(str))

isum_map = ins_sum.set_index("oid")
li_map = li.set_index("oid")

rows = []
for r in win.itertuples(index=False):
    oid = str(r.oid)
    s = isum_map.loc[oid] if oid in isum_map.index else None
    n_sig = int(s.nsig) if s is not None else 0
    n_lead = int(s.nlead) if s is not None else 0
    base = dict(
        oid=oid, symbol=r.symbol, chrom=r.chrom, cis_lo=int(r.lo), cis_hi=int(r.hi),
        n_cis_variants_in_region=int(s.nrow) if s is not None else 0,
        n_cis_pqtl_p5e8_pass_qc=n_sig, n_independent_1mb_leads=n_lead,
    )
    if n_lead == 0:
        base.update(
            lead_rsid="", lead_pos=np.nan, lead_ea="", lead_oa="", lead_beta=np.nan, lead_se=np.nan, lead_p=np.nan,
            lead_maf=np.nan, lead_F=np.nan, palindromic="",
            instrument_status="excluded_no_cis_lead_p5e8", primary_scan_status="not_tested",
            exclusion_reason="No cis SNV with P < 5e-8, ImpMAF >= 0.01, biallelic SNV, valid rsID and SE > 0 in the cis window",
        )
    else:
        q = li_map.loc[oid]
        pal = str(q.palindromic) in ("1", "1.0")
        info = dict(
            lead_rsid=str(q.rsid), lead_pos=int(q.pos), lead_ea=str(q.ea), lead_oa=str(q.oa),
            lead_beta=float(q.beta), lead_se=float(q.se), lead_p=float(q.p), lead_maf=float(q.maf),
            lead_F=float(q.F), palindromic="yes" if pal else "no",
        )
        base.update(info)
        if pal:
            base.update(instrument_status="excluded_palindromic_lead", primary_scan_status="not_tested",
                        exclusion_reason="Lead variant is palindromic (A/T or G/C allele pair)")
        elif oid not in tested_set:
            base.update(instrument_status="nonpalindromic_lead_F_ge_10", primary_scan_status="no_valid_outcome_match",
                        exclusion_reason="No valid aligned outcome SNP in FinnGen R12 release files")
        else:
            base.update(instrument_status="selected_for_primary_scan", primary_scan_status="tested",
                        exclusion_reason="")
    rows.append(base)

funnel = pd.DataFrame(rows)
assert len(funnel) == 2833
n_no_lead = int((funnel.primary_scan_status == "not_tested").sum() - (funnel.instrument_status == "excluded_palindromic_lead").sum())
n_pal = int((funnel.instrument_status == "excluded_palindromic_lead").sum())
n_nomatch = int((funnel.primary_scan_status == "no_valid_outcome_match").sum())
n_tested = int((funnel.primary_scan_status == "tested").sum())
assert n_no_lead == 789 and n_pal == 308 and n_nomatch == 99 and n_tested == 1637, (n_no_lead, n_pal, n_nomatch, n_tested)
funnel.to_csv(OUT_DIR / "stage0_oid_funnel_2833.tsv", sep="\t", index=False)

inst1637 = li[li.oid.isin(tested_set)].copy()
inst1637 = inst1637.sort_values(["chrom", "pos"]).reset_index(drop=True)
inst1637 = inst1637[["oid", "symbol", "rsid", "chrom", "pos", "ea", "oa", "beta", "se", "p", "maf", "n", "F", "palindromic"]]
assert len(inst1637) == 1637 and inst1637.oid.nunique() == 1637
inst1637.to_csv(OUT_DIR / "stage0_tested_instruments_1637.tsv", sep="\t", index=False)

# 3,172 hit table with domain and manifest sample sizes for S13
hits = pd.read_csv(OUT_DIR / "coloc_hits.tsv.gz", sep="\t")
man = pd.read_csv(DATA_DIR / "manifest_r12.tsv", sep="\t")[["phenocode", "phenotype", "category", "num_cases", "num_controls"]]
man["domain"] = assign_domains(man, pheno_col="phenocode", cat_col="category")
hits_out = hits.merge(man[["phenocode", "phenotype", "domain", "num_cases", "num_controls"]], left_on="pheno", right_on="phenocode", how="left")
hits_out = hits_out.drop(columns=["phenocode"])
cols_h = ["oid", "symbol", "pheno", "phenotype", "domain", "num_cases", "num_controls", "beta", "se", "ci_low", "ci_high", "p", "q_glob", "q_prot", "q_pheno",
          "inst_rsid", "inst_chrom", "inst_pos", "nsnps", "H0", "H1", "H2", "H3", "H4", "top_rsid", "coloc_class"]
hits_out[cols_h].to_csv(OUT_DIR / "stage0_hits_3172.tsv", sep="\t", index=False)

# SAP-specified upstream summary funnel and tier counts
ver = json.loads((OUT_DIR / "stage0_upstream_verification.json").read_text())
ss_ref = json.loads((UP / "stage_summary.json").read_text())
h4 = hits.H4
n_colpos = int((h4 >= 0.8).sum())
n_colsu = int(((h4 >= 0.5) & (h4 < 0.8)).sum())
n_colno = int((h4 < 0.5).sum())
n_colna = int(h4.isna().sum())
assert (n_colpos, n_colsu, n_colno, n_colna) == (ss_ref["coloc_pos"], ss_ref["coloc_suggest"], ss_ref["coloc_no"], ss_ref["coloc_na"])
assert ver["q_glob_005_total"] == ss_ref["scan_qglob005"] and n_no_lead + n_pal + n_nomatch + n_tested == 2833

nf = pd.read_csv(DATA_DIR / "novelty_final.tsv.gz", sep="\t")
sens = pd.read_csv(DATA_DIR / "sens100_all.tsv", sep="\t")
assert len(nf) == 1296 and len(sens) == 1296

tt = pd.read_csv(UP / "tier_table_final.tsv.gz", sep="\t")
assert len(tt) == 1296
m_t = tt.merge(nf[["oid", "pheno", "pm_strict_n", "gwas_n_match", "gwas_locus_known", "ot_n_match", "known_strict", "known_broad", "known_gwas", "known_inherited"]],
               on=["oid", "pheno"], how="left")
m_t = m_t.merge(sens[["oid", "pheno", "beta", "se", "dir_consistent", "pass_p"]], on=["oid", "pheno"], how="left")
m_t.to_csv(OUT_DIR / "stage0_sap_colocpos_novelty_1296.tsv", sep="\t", index=False)

sap_rows = []
def add(step, category, n_pairs, n_prot, source, note=""):
    sap_rows.append(dict(sap_step=step, category=category, n_pairs=int(n_pairs), n_proteins=int(n_prot) if (n_prot is not None and pd.notna(n_prot)) else np.nan,
                         source=source, note=note))

add("Instrument funnel", "OIDs with cis window (windows.tsv)", len(win), win.oid.nunique(), "data/windows.tsv", "Starting UKB-PPP cis windows")
add("Instrument funnel", "Excluded: no qualifying cis lead", n_no_lead, n_no_lead, "instruments_summary.tsv nlead==0", "P < 5e-8, MAF >= 0.01, biallelic SNV, rsID, SE > 0")
add("Instrument funnel", "Independent cis lead variants", 2044, 2044, "lead_instruments.tsv", "1 Mb position cluster, lead = minimum P")
add("Instrument funnel", "Excluded: palindromic lead", n_pal, n_pal, "lead_instruments.tsv palindromic==1", "SAP Step primary non-palindromic filter")
add("Instrument funnel", "Non-palindromic F >= 10 leads", 1736, 1736, "lead_instruments.tsv", "All 1736 have F >= 10 (minimum F = 30.0)")
add("Instrument funnel", "Excluded: no FinnGen R12 outcome match", n_nomatch, n_nomatch, "stage0_primary_scan recompute", "No aligned outcome SNP at lead position")
add("SAP Step 1 Primary scan", "Tested proteins", n_tested, n_tested, "stage0_primary_scan", "1 lead SNP per protein (Wald ratio = single-SNP IVW)")
add("SAP Step 1 Primary scan", "Total protein-endpoint tests", ver["n_tests"], ver["n_proteins"], "stage0_primary_scan", "1637 proteins x 2489 endpoints")
add("SAP Step 1 Primary scan", "q_glob < 0.05 (including MHC)", ver["q_glob_005_total"], np.nan, "stage0_primary_scan", "Recomputed 100% overlap with upstream reference")
add("SAP Step 1 Primary scan", "q_prot < 0.05 (including MHC, descriptive)", ver["all_including_mhc_q_prot_005_pairs"], np.nan, "stage0_primary_scan", "Protein-specific BH, descriptive only per SAP")
add("SAP Step 1 Primary scan", "q_pheno < 0.05 (including MHC, descriptive)", ver["all_including_mhc_q_pheno_005_pairs"], np.nan, "stage0_primary_scan", "Phenotype-specific BH, descriptive only per SAP")
add("SAP Step 1 Primary scan", "Excluded: MHC (chr6:25-34 Mb, hg38)", ver["mhc_excluded_q_glob_005_edges"], np.nan, "stage0_primary_scan", "SAP instrument-region exclusion")
add("SAP Step 1 Primary scan", "screen_pos: non-MHC q_glob < 0.05", ver["nonmhc_q_glob_005_edges"], ver["nonmhc_q_glob_005_proteins"], "OUT_DIR/coloc_hits.tsv.gz", "747 proteins")
add("SAP Step 1 Primary scan", "non-MHC q_prot < 0.05 (descriptive)", ver["nonmhc_q_prot_005_pairs"], np.nan, "stage0_primary_scan", "SAP section 4 three-FDR reporting")
add("SAP Step 1 Primary scan", "non-MHC q_pheno < 0.05 (descriptive)", ver["nonmhc_q_pheno_005_pairs"], np.nan, "stage0_primary_scan", "SAP section 4 three-FDR reporting")

hp = hits[hits.H4 >= 0.8]
su = hits[(hits.H4 >= 0.5) & (hits.H4 < 0.8)]
cn = hits[hits.H4 < 0.5]
add("SAP Step 2 Colocalization", "coloc_pos (PP.H4 >= 0.80)", n_colpos, hp.oid.nunique(), "OUT_DIR/coloc_hits.tsv.gz", "Default priors p1=p2=1e-4, p12=1e-5")
add("SAP Step 2 Colocalization", "coloc_suggest (0.50 <= PP.H4 < 0.80)", n_colsu, su.oid.nunique(), "OUT_DIR/coloc_hits.tsv.gz", "Reported, not Tier 1")
add("SAP Step 2 Colocalization", "coloc_no (PP.H4 < 0.50)", n_colno, cn.oid.nunique(), "OUT_DIR/coloc_hits.tsv.gz", "Reported per SAP section 4 (no hiding negatives)")
add("SAP Step 2 Colocalization", "coloc_na (insufficient data / 9 dental endpoints)", n_colna, int(hits.loc[hits.H4.isna(), "oid"].nunique()), "OUT_DIR/coloc_hits.tsv.gz", "pair IDs assigned from oid and pheno")

add("SAP Step 3 Novelty", "novel_screen (coloc_pos only)", int((nf.novelty_class == "novel_screen").sum()), int(nf.loc[nf.novelty_class == "novel_screen", "symbol"].nunique()), "data/novelty_final.tsv.gz", "PubMed strict/broad, GWAS Catalog, Open Targets + cross-trait inheritance check")
add("SAP Step 3 Novelty", "known (coloc_pos only)", int((nf.novelty_class == "known").sum()), int(nf.loc[nf.novelty_class == "known", "symbol"].nunique()), "data/novelty_final.tsv.gz", "Known on at least one source or inherited from same-locus known trait")
add("SAP Step 3 Novelty", "uncertain (coloc_pos only)", int((nf.novelty_class == "uncertain").sum()), int(nf.loc[nf.novelty_class == "uncertain", "symbol"].nunique()), "data/novelty_final.tsv.gz", "Uncertain broad genetic hit")

add("SAP Step 4 +/-100 kb sensitivity", "pass_p (direction-consistent and q_glob < 0.05)", int((sens.sens_result == "pass_p").sum()), int(sens.loc[sens.sens_result == "pass_p", "symbol"].nunique()), "data/sens100_all.tsv", "Direction-consistent and q_glob < 0.05 in +/-100 kb window")
add("SAP Step 4 +/-100 kb sensitivity", "dir_only (direction-consistent only)", int((sens.sens_result == "dir_only").sum()), int(sens.loc[sens.sens_result == "dir_only", "symbol"].nunique()), "data/sens100_all.tsv", "Direction-consistent only in +/-100 kb window")

t3_reason_counts = tt.loc[tt.tier_pot == "Tier3", "tier_reason"].value_counts().to_dict()
add("SAP-defined candidate tiers (tier_pot, coloc_pos set)", "tier_pot = Tier1_pot", int((tt.tier_pot == "Tier1_pot").sum()), int(tt.loc[tt.tier_pot == "Tier1_pot", "symbol"].nunique()), "stage4_tier.py rules on upstream archived inputs", "Initial candidate tier from SAP rules (q_glob<0.05, H4>=0.8, novel_screen, +/-100 kb sensitivity pass); not a final adjudicated tier")
add("SAP-defined candidate tiers (tier_pot, coloc_pos set)", "tier_pot = Tier2", int((tt.tier_pot == "Tier2").sum()), int(tt.loc[tt.tier_pot == "Tier2", "symbol"].nunique()), "stage4_tier.py rules on upstream archived inputs", "Known colocalization hits under upstream rules")
add("SAP-defined candidate tiers (tier_pot, coloc_pos set)", "tier_pot = Tier3", int((tt.tier_pot == "Tier3").sum()), int(tt.loc[tt.tier_pot == "Tier3", "symbol"].nunique()), "stage4_tier.py rules on upstream archived inputs", "Fails +/-100 kb sensitivity (sens_fail) or novelty uncertain")
tfn_notes = {
    "Tier1_cons": "9 pairs passing upstream SuSiE H4>=0.80 and manual likely_novel review (9 distinct clusters); partial post hoc adjudication label, not used for downstream gating",
    "Tier1_pot_pending": "737 Tier1_pot pairs not adjudicated by upstream SuSiE (Stage B tested only 23 of the 1,296 pairs); retained here solely as a descriptive label and never counted as confirmed Tier 1",
    "Tier2": "449 pairs: 431 tier_pot Tier2 (known_colpos) plus 18 downgraded from Tier1_pot (6 susie_drop_conflict, 4 susie_hold_manual_likely_known, 2 susie_hold_manual_uncertain, 2 susie_na:no_summary, 4 pass+sens500_fail)",
    "Tier3": "101 pairs unchanged from tier_pot Tier3 (sens_fail sensitivity failures or 1 novelty_uncertain pair)",
}
for val in ["Tier1_pot_pending", "Tier2", "Tier3", "Tier1_cons"]:
    g = tt[tt.tier_final == val]
    add("Partial post hoc adjudication ledger (tier_final; descriptive only)", str(val), len(g), g.symbol.nunique(), "Rebuilt from bundled SuSiE, manual review and +/-500 kb inputs by stage0c_rebuild_tier_ledger.py", tfn_notes[val] + "; distinct from post hoc interpretive anchor tiers")

pd.DataFrame(sap_rows).to_csv(OUT_DIR / "stage0_sap_tier_summary.tsv", sep="\t", index=False)
print(f"Upstream funnel verified: 2833 = 789(no lead) + 308(pal) + 99(no outcome match) + 1637(tested); coloc_pos={n_colpos}, novel_screen={(nf.novelty_class=='novel_screen').sum()}", flush=True)
