# -*- coding: utf-8 -*-
"""Merge Stage B (SuSiE-coloc, manual review), assign final tiers:
  tier_final:
    Tier1_cons        : Tier1_pot + SuSiE h4>=0.80 + manual likely_novel + cluster-deduped (1 per cluster)
    Tier1_pot_pending : Tier1_pot but SuSiE not run (only Top-23 reviewed)
    Tier2             : as SAP (suggest or colpos known); also SuSiE-drop conflicts moved here
    Tier3            : rest
Outputs: res/susie_results.tsv, res/tier_table_final.tsv, res/cfhr_susie_adjudication.tsv
"""
import numpy as np
import pandas as pd

S = "/home/user/Doubao/chats/20879626088568834/warehouse/99_work/finngen_pqtl_scan"


def main():
    a = pd.read_csv(S + "/susie/results_a.tsv", sep="\t")
    b = pd.read_csv(S + "/susie/results_b.tsv", sep="\t")
    s = pd.concat([a, b], ignore_index=True)
    s["susie_decision"] = np.where(s.note != "ok", "na:" + s.note.astype(str),
                                   np.where(s.susie_h4_max >= 0.80, "hold", "drop"))
    s.to_csv(S + "/res/susie_results.tsv", sep="\t", index=False)
    print(s[["symbol", "pheno", "susie_h4_max", "n_cs1", "n_cs2", "susie_decision"]].to_string())

    d = pd.read_csv(S + "/res/tier_table.tsv", sep="\t")
    sm = s[["oid", "pheno", "susie_h4_max", "n_cs1", "n_cs2", "susie_decision", "best_hit1", "best_hit2", "note"]]
    d = d.merge(sm, on=["oid", "pheno"], how="left")
    mr = pd.read_csv(S + "/coloc/manual_review_top.tsv", sep="\t")
    mr["pair"] = mr["oid"] + "|" + mr["pheno"]
    mm = mr.set_index("pair")["manual_verdict"].to_dict()
    d["pair"] = d["oid"] + "|" + d["pheno"]
    d["manual_verdict"] = d["pair"].map(mm)

    def final_tier(r):
        if r.tier_pot == "Tier1_pot":
            if pd.isna(r.susie_decision):
                return "Tier1_pot_pending"
            if r.susie_decision == "hold" and r.manual_verdict == "likely_novel":
                return "Tier1_cons"
            if r.susie_decision == "hold":
                return "Tier2"  # hold but manual likely_known/uncertain
            return "Tier2"  # susie drop/na -> conflict, per SAP low-count rule (report both, count low)
        return r.tier_pot

    d["tier_final"] = d.apply(final_tier, axis=1)
    # cluster-dedup among Tier1_cons: keep strongest (max |z|) per cluster
    d["z"] = d.beta_main / d.se
    t1c = d[d.tier_final == "Tier1_cons"].copy()
    if len(t1c):
        keep_idx = t1c.assign(az=t1c.z.abs()).groupby("cluster_id")["az"].idxmax()
        d["dup_in_cluster"] = False
        dup = t1c.index.difference(keep_idx)
        d.loc[dup, "dup_in_cluster"] = True
        d.loc[dup, "tier_final"] = "Tier1_cons_dup"

    d.to_csv(S + "/res/tier_table_final.tsv", sep="\t", index=False)
    print("\n=== tier_final ===")
    print(d.tier_final.value_counts())
    c = d[d.tier_final == "Tier1_cons"]
    print("\nTier1_cons pairs:", len(c), "clusters:", c.cluster_id.nunique(), "proteins:", c.symbol.nunique())
    print(c[["oid", "symbol", "pheno", "beta_main", "se", "p", "q_glob", "H4", "susie_h4_max", "sens_result", "k", "cluster_id", "manual_verdict"]].sort_values("p").to_string())
    print("\n=== suisse-tested Top23 outcome ===")
    top = d[d.susie_decision.notna() & d.pair.isin(mr.pair)]
    print(pd.crosstab(top.susie_decision, top.manual_verdict))

    # CFHR adjudication table (coloc_no -> SusiE)
    s_cf = s[s.symbol.isin(["CFHR5", "F13B", "CFHR2", "CFHR4", "CFH"]) & (s.pheno == "H7_AMD")].copy()
    s_cf.to_csv(S + "/res/cfhr_susie_adjudication.tsv", sep="\t", index=False)
    print("\nCFHR adjudication:")
    print(s_cf[["symbol", "pheno", "susie_h4_max", "n_cs1", "n_cs2", "best_hit1", "best_hit2", "susie_decision"]].to_string())


if __name__ == "__main__":
    main()