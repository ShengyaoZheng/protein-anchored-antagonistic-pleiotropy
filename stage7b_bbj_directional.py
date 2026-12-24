import json
import sys
from pathlib import Path
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent / "lib"))
from panel_spec import DATA_DIR, OUT_DIR

TESTED_CLASSES = [
    "concordant_fdr",
    "concordant_nominal_only",
    "concordant_ns",
    "opposite_fdr",
    "opposite_nominal_only",
    "opposite_ns",
]


def summarize(df):
    vc = df.direction_class.value_counts().to_dict()
    cdict = {k: int(vc.get(k, 0)) for k in df.direction_class.unique().tolist()}
    tested = df[df.direction_class.isin(TESTED_CLASSES)]
    keys = ["oid", "pheno"]
    uniq_total = int(df[keys].drop_duplicates().shape[0])
    mappable = int(df.loc[df.direction_class != "no_bbj_mapping", keys].drop_duplicates().shape[0])
    uniq_tested = int(tested[keys].drop_duplicates().shape[0])
    n_combos = int(len(tested))
    tested = tested.assign(
        _conc_p05=tested.direction_class.isin(["concordant_fdr", "concordant_nominal_only"]),
        _opp_p05=tested.direction_class.isin(["opposite_fdr", "opposite_nominal_only"]),
    )
    conc_any = tested.groupby(keys)["_conc_p05"].max().astype(bool)
    opp_any = tested.groupby(keys)["_opp_p05"].max().astype(bool)
    out = dict(
        unique_finngen_pairs_total=uniq_total,
        pairs_with_sap_bbj_mapping=mappable,
        unique_finngen_pairs_with_at_least_one_bbj_test=uniq_tested,
        tested_finngen_bbj_combinations=n_combos,
        class_counts_including_untested=cdict,
        concordant_combos_total=int(tested.direction_class.isin(["concordant_fdr", "concordant_nominal_only", "concordant_ns"]).sum()),
        concordant_p_lt_0p05_combos=int(tested.direction_class.isin(["concordant_fdr", "concordant_nominal_only"]).sum()),
        concordant_q_glob_lt_0p05_combos=int((tested.direction_class == "concordant_fdr").sum()),
        opposite_p_lt_0p05_combos=int(tested.direction_class.isin(["opposite_fdr", "opposite_nominal_only"]).sum()),
        opposite_q_glob_lt_0p05_combos=int((tested.direction_class == "opposite_fdr").sum()),
        finngen_pairs_with_any_concordant_p_lt_0p05=int(conc_any.sum()),
        finngen_pairs_with_any_opposite_p_lt_0p05=int(opp_any.sum()),
        finngen_pairs_with_both_concordant_and_opposite_p_lt_0p05=int((conc_any & opp_any).sum()),
    )
    assert out["class_counts_including_untested"].get("no_bbj_mapping", 0) + out["class_counts_including_untested"].get("not_tested_in_bbj", 0) + n_combos == len(df)
    assert concordant_sum_check(out)
    return out


def concordant_sum_check(out):
    cc = out["class_counts_including_untested"]
    return (cc.get("concordant_fdr", 0) + cc.get("concordant_nominal_only", 0) + cc.get("concordant_ns", 0)
            + cc.get("opposite_fdr", 0) + cc.get("opposite_nominal_only", 0) + cc.get("opposite_ns", 0)) == out["tested_finngen_bbj_combinations"]


def main():
    mp = json.loads((Path(DATA_DIR) / "upstream" / "ledger_inputs" / "bbj_trait_map.json").read_text(encoding="utf-8"))
    assert len(mp) == 31
    union_targets = sorted({x for v in mp.values() for x in v})
    assert len(union_targets) == 31

    base = pd.read_csv(OUT_DIR / "stage0_sap_colocpos_novelty_1296.tsv", sep="\t")
    assert len(base) == 1296
    slice_df = pd.read_csv(Path(DATA_DIR) / "snapshots" / "bbj_sap_mapped_slice.tsv.gz", sep="\t")
    assert set(slice_df.pheno.unique()).issubset(set(union_targets))
    assert set(slice_df.oid.unique()).issubset(set(base.oid.unique()))
    assert slice_df[["oid", "pheno"]].drop_duplicates().shape[0] == len(slice_df), "Duplicate (oid, bbj_pheno) in bundled BBJ slice"
    bmap = {(r.oid, r.pheno): r for r in slice_df.itertuples(index=False)}

    rows = []
    for r in base.itertuples(index=False):
        targets = mp.get(r.pheno, [])
        if not targets:
            rows.append(dict(
                oid=r.oid, symbol=r.symbol, pheno=r.pheno, beta_main_finngen=float(r.beta_main),
                tier_pot=r.tier_pot, bbj_pheno="", bbj_beta=np.nan, bbj_se=np.nan, bbj_p=np.nan, bbj_q_glob=np.nan,
                direction_class="no_bbj_mapping",
            ))
            continue
        for tp in sorted(targets):
            rec = bmap.get((r.oid, tp))
            if rec is None:
                rows.append(dict(
                    oid=r.oid, symbol=r.symbol, pheno=r.pheno, beta_main_finngen=float(r.beta_main),
                    tier_pot=r.tier_pot, bbj_pheno=tp, bbj_beta=np.nan, bbj_se=np.nan, bbj_p=np.nan, bbj_q_glob=np.nan,
                    direction_class="not_tested_in_bbj",
                ))
            else:
                conc = bool(np.sign(float(rec.beta)) == np.sign(float(r.beta_main)))
                p_val = float(rec.p)
                q_val = float(rec.q_glob)
                if p_val < 0.05:
                    tag = "concordant" if conc else "opposite"
                    suffix = "_fdr" if q_val < 0.05 else "_nominal_only"
                    dc = tag + suffix
                else:
                    dc = ("concordant_ns" if conc else "opposite_ns")
                rows.append(dict(
                    oid=r.oid, symbol=r.symbol, pheno=r.pheno, beta_main_finngen=float(r.beta_main),
                    tier_pot=r.tier_pot, bbj_pheno=tp, bbj_beta=float(rec.beta), bbj_se=float(rec.se),
                    bbj_p=p_val, bbj_q_glob=q_val, direction_class=dc,
                ))

    long = pd.DataFrame(rows)
    assert long[["oid", "pheno", "bbj_pheno"]].drop_duplicates().shape[0] == len(long), "Duplicate key in S18 long table"
    long.to_csv(OUT_DIR / "stage7b_bbj_directional.tsv", sep="\t", index=False)

    summ = {
        "bbj_design_note": (
            "Exposure instruments are the same UKB-PPP European cis lead variants as in the FinnGen screen "
            "(one non-palindromic lead variant per protein, single-SNP Wald ratio k = 1); outcomes are BBJ hum0197 v3 "
            "BBJ-only GWAS in Japanese participants (182 binary SAIGE and 38 quantitative BOLT phenotypes). "
            "Matching between hg38 FinnGen lead instruments and hg19 BBJ summary statistics is by rsID; "
            "direction reference only, not independent instrument validation, excluded from FDR families and protein gating."
        ),
        "map_n_finngen_traits": int(len(mp)),
        "map_n_distinct_bbj_traits": int(len(union_targets)),
        "all_coloc_pos_1296": summarize(long),
        "tier_pot_Tier1_pot_and_Tier2_subset": summarize(long[long.tier_pot.isin(["Tier1_pot", "Tier2"])]),
    }
    sd = long[(long.symbol == "SDCCAG8") & (long.pheno == "I9_ANGINA") & (long.bbj_pheno == "Ang")]
    assert len(sd) == 1
    r0 = sd.iloc[0]
    summ["sdccag8_angina_bbj_ang"] = dict(
        beta=float(r0.bbj_beta), se=float(r0.bbj_se), p=float(r0.bbj_p), q_glob=float(r0.bbj_q_glob),
        direction_class=str(r0.direction_class), finngen_beta_main=float(r0.beta_main_finngen),
    )
    (OUT_DIR / "stage7b_bbj_summary.json").write_text(json.dumps(summ, indent=2), encoding="utf-8")
    print("stage7b BBJ directional reference table written:", len(long), "rows; tested combos (all 1296):",
          summ["all_coloc_pos_1296"]["tested_finngen_bbj_combinations"], flush=True)


if __name__ == "__main__":
    main()
