import json
from pathlib import Path
import numpy as np
import pandas as pd
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent / "lib"))
from panel_spec import DATA_DIR, OUT_DIR

UP = Path(DATA_DIR) / "upstream"
LI = UP / "ledger_inputs"


def main():
    base = pd.read_csv(OUT_DIR / "stage0_sap_colocpos_novelty_1296.tsv", sep="\t")
    assert len(base) == 1296 and base[["oid", "pheno"]].drop_duplicates().shape[0] == 1296

    su = pd.read_csv(LI / "susie_results_28.tsv", sep="\t")
    assert len(su) == 28
    su["susie_decision_calc"] = np.where(
        su.note.astype(str) != "ok",
        "na:" + su.note.astype(str),
        np.where(su.susie_h4_max >= 0.80, "hold", "drop"),
    )
    mr = pd.read_csv(LI / "manual_review_verdicts.tsv", sep="\t")
    assert len(mr) == 15 and mr[["oid", "pheno"]].drop_duplicates().shape[0] == 15
    s5 = pd.read_csv(LI / "sens500_all_764.tsv", sep="\t")
    assert len(s5) == 764 and s5[["oid", "pheno"]].drop_duplicates().shape[0] == 764

    in_keys = set(zip(base.oid, base.pheno))
    su["in_coloc_pos_1296"] = [k in in_keys for k in zip(su.oid, su.pheno)]
    n_su_in = int(su.in_coloc_pos_1296.sum())
    n_su_out = int((~su.in_coloc_pos_1296).sum())
    su_in = su[su.in_coloc_pos_1296]
    n_su_h4 = int(su_in.susie_h4_max.notna().sum())
    assert (n_su_in, n_su_out, n_su_h4) == (23, 5, 21)
    assert su_in.susie_decision_calc.value_counts().to_dict() == {"hold": 15, "drop": 6, "na:no_summary": 2}
    assert mr.manual_verdict.value_counts().to_dict() == {"likely_novel": 9, "likely_known": 4, "uncertain": 2}

    se_col = "se" if "se" in base.columns else "se_x"
    assert se_col in base.columns
    d = base[["oid", "symbol", "pheno", "beta_main", se_col, "cluster_id", "tier_pot", "novelty_class", "sens_result"]].copy()
    d = d.rename(columns={se_col: "se"})
    d = d.merge(su[["oid", "pheno", "note", "susie_h4_max"]], on=["oid", "pheno"], how="left")
    d["susie_decision_re"] = np.where(
        d.note.isna(), np.nan,
        np.where(d.note.astype(str) != "ok", "na:" + d.note.astype(str), np.where(d.susie_h4_max >= 0.80, "hold", "drop")),
    )
    d = d.merge(mr[["oid", "pheno", "manual_verdict"]], on=["oid", "pheno"], how="left")
    d = d.merge(s5[["oid", "pheno", "k500", "beta_500", "pass_p_500"]], on=["oid", "pheno"], how="left")
    d["sens500_dir_ok_re"] = np.where(d.beta_500.isna(), True, np.sign(d.beta_500) == np.sign(d.beta_main))
    d["sens500_pass_re"] = ((d.sens500_dir_ok_re.astype(bool)) & ((d.k500.fillna(0) >= 2) | d.pass_p_500.eq(True))).astype(object)
    t1_mask = d.tier_pot == "Tier1_pot"
    d.loc[~t1_mask, "sens500_pass_re"] = np.nan
    assert int((~d.loc[t1_mask, "sens500_pass_re"].astype(bool)).sum()) == 4

    tfs, trs = [], []
    for r in d.itertuples(index=False):
        if r.tier_pot == "Tier1_pot":
            if pd.isna(r.susie_decision_re):
                if not bool(r.sens500_pass_re):
                    tfs.append("Tier2"); trs.append("pass+sens500_fail")
                else:
                    tfs.append("Tier1_pot_pending"); trs.append("pass")
            else:
                sd = r.susie_decision_re
                mv = r.manual_verdict if isinstance(r.manual_verdict, str) else ""
                if sd == "hold" and mv == "likely_novel":
                    tfs.append("Tier1_cons"); trs.append("pass")
                elif sd == "hold" and mv == "likely_known":
                    tfs.append("Tier2"); trs.append("susie_hold_manual_likely_known")
                elif sd == "hold" and mv == "uncertain":
                    tfs.append("Tier2"); trs.append("susie_hold_manual_uncertain")
                elif sd == "drop":
                    tfs.append("Tier2"); trs.append("susie_drop_conflict")
                else:
                    tfs.append("Tier2"); trs.append("susie_na:no_summary")
        elif r.tier_pot == "Tier2":
            tfs.append("Tier2"); trs.append("known_colpos")
        else:
            if r.novelty_class == "uncertain":
                tfs.append("Tier3"); trs.append("novelty_uncertain")
            else:
                tfs.append("Tier3"); trs.append("sens_fail:" + str(r.sens_result))

    d["tier_final_re"] = tfs
    d["tier_reason_re"] = trs
    t1c = d[d.tier_final_re == "Tier1_cons"].copy()
    t1c_z = (t1c.beta_main / t1c.se).abs()
    keep_idx = t1c.assign(az=t1c_z).groupby("cluster_id")["az"].idxmax()
    dup = t1c.index.difference(keep_idx)
    assert len(dup) == 0, f"Unexpected Tier1_cons cluster duplicates: {len(dup)}"

    tf_mism = int((d.tier_final_re.to_numpy() != base.tier_final.to_numpy()).sum())
    tr_mism = int((d.tier_reason_re.to_numpy() != base.tier_reason.to_numpy()).sum())
    assert tf_mism == 0, f"tier_final rebuild mismatch count = {tf_mism}"
    assert tr_mism == 0, f"tier_reason rebuild mismatch count = {tr_mism}"

    ct = pd.crosstab(d.tier_pot, d.tier_final_re)
    expected_ct = pd.DataFrame(
        [[9, 737, 18, 0], [0, 0, 431, 0], [0, 0, 0, 101]],
        index=pd.Index(["Tier1_pot", "Tier2", "Tier3"], name="tier_pot"),
        columns=["Tier1_cons", "Tier1_pot_pending", "Tier2", "Tier3"],
    )
    assert ct.equals(expected_ct), f"Cross-tabulation mismatch:\n{ct}"

    s17_path = OUT_DIR / "stage0_sap_tier_summary.tsv"
    s17 = pd.read_csv(s17_path, sep="\t")
    for val in ["Tier1_cons", "Tier1_pot_pending", "Tier2", "Tier3"]:
        n_expect = int((d.tier_final_re == val).sum())
        m = (s17.sap_step.str.startswith("Partial post hoc adjudication ledger")) & (s17.category == val)
        assert int(m.sum()) == 1, f"Expected exactly 1 S17 row for tier_final {val}, got {int(m.sum())}"
        assert int(s17.loc[m, "n_pairs"].iloc[0]) == n_expect, f"S17 count mismatch for {val}"

    audit = dict(
        rebuilt_rows=int(len(d)),
        tier_final_mismatches_vs_archived=tf_mism,
        tier_reason_mismatches_vs_archived=tr_mism,
        crosstab_tier_pot_by_tier_final=ct.to_dict(orient="index"),
        upstream_susie_total_rows=int(len(su)),
        upstream_susie_in_coloc_pos_1296=int(n_su_in),
        upstream_susie_in_set_numeric_h4=int(n_su_h4),
        upstream_susie_in_set_decisions=su_in.susie_decision_calc.value_counts().to_dict(),
        upstream_susie_out_of_set_cfhr_amd_rows=int(n_su_out),
        manual_review_count=int(len(mr)),
        manual_review_verdicts=mr.manual_verdict.value_counts().to_dict(),
        sens500_direction_fail_tier1pot=int((~d.loc[d.tier_pot == "Tier1_pot", "sens500_pass_re"]).sum()),
        tier1pot_to_tier2_downgraded_total=int(((d.tier_pot == "Tier1_pot") & (d.tier_final_re == "Tier2")).sum()),
        tier1_cons_cluster_count=int(t1c.cluster_id.nunique()),
        interpretation="Partial post hoc adjudication ledger; not a SAP-finalised conservative Tier 1 list and not used for downstream gating.",
    )
    (OUT_DIR / "tier_ledger_rebuild_audit.json").write_text(json.dumps(audit, indent=2), encoding="utf-8")
    print("stage0c tier ledger rebuild verified: 0/1296 tier_final and 0/1296 tier_reason mismatches; 764 = 9 + 737 + 18", flush=True)


if __name__ == "__main__":
    main()
