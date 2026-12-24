import hashlib
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from scipy.special import erfc

sys.path.insert(0, str(Path(__file__).resolve().parent / "lib"))
from panel_spec import DATA_DIR, OUT_DIR

UP = DATA_DIR / "upstream"
OUT_DIR.mkdir(parents=True, exist_ok=True)
t0 = time.time()

sap_text = (UP / "PREREGISTRATION_SAP_v1.0.md").read_text(encoding="utf-8")
sap_md5 = hashlib.md5((UP / "PREREGISTRATION_SAP_v1.0.md").read_bytes()).hexdigest()
expected_sap_md5 = (UP / "PREREGISTRATION.md5").read_text().strip().split()[0]

import re
locked_pairs = re.findall(r"\|\s*`([^`]+)`\s*\|\s*`([0-9a-f]{32})`\s*\|", sap_text)
script_checks = []
for rel_path, expected_md5 in locked_pairs:
    fn = Path(rel_path).name
    local_p = UP / "locked_scripts" / fn
    actual_md5 = hashlib.md5(local_p.read_bytes()).hexdigest() if local_p.exists() else None
    script_checks.append(dict(file=rel_path, expected_md5=expected_md5, actual_md5=actual_md5, match=(actual_md5 == expected_md5)))

raw_inst = pd.read_csv(UP / "lead_instruments.tsv", sep="\t", dtype=str)
pal = raw_inst["palindromic"].astype(str).str.strip()
inst = raw_inst[pal.isin(["0", "0.0", "False", "false"])].copy()
inst["F"] = pd.to_numeric(inst["F"], errors="coerce")
inst = inst[inst["F"] >= 10].copy()
inst["beta"] = inst["beta"].astype(float)
inst["se"] = inst["se"].astype(float)
inst["ch"] = inst["chrom"].astype(str).str.replace("chr", "", regex=False).astype(int)
inst["pos"] = inst["pos"].astype(int)
assert int(inst.oid.nunique()) == 1736, f"Expected 1736 non-palindromic lead OIDs, got {inst.oid.nunique()}"
k_inst_map = inst.groupby("oid").size().to_dict()

COMP = {"A": 0, "C": 1, "G": 2, "T": 3}
ea_c = inst.ea.str.upper().map(COMP).to_numpy(dtype=np.int64)
oa_c = inst.oa.str.upper().map(COMP).to_numpy(dtype=np.int64)
ch_c = inst.ch.to_numpy(dtype=np.int64)
pos_c = inst.pos.to_numpy(dtype=np.int64)

exp_rows = []
for ref_c, alt_c, sign in [(oa_c, ea_c, 1.0), (ea_c, oa_c, -1.0)]:
    key = (((ch_c * 1_000_000_000) + pos_c) * 16) + (ref_c * 4) + alt_c
    exp_rows.append(pd.DataFrame({
        "mkey": key,
        "oid": inst.oid.values,
        "symbol": inst.symbol.values,
        "beta_exp": inst.beta.values,
        "se_exp": inst.se.values,
        "sgn": sign,
        "inst_chrom": inst.ch.values,
        "inst_pos": inst.pos.values,
        "inst_rsid": inst.rsid.values,
    }))
inst_exp = pd.concat(exp_rows, ignore_index=True)
del exp_rows

z = np.load(UP / "finngen_outcome_extracts.npz", allow_pickle=False)
pnames = z["pheno_names"]
out_df = pd.DataFrame({
    "pheno": pnames[z["pheno_idx"]],
    "ch": z["chrom"].astype(np.int64),
    "pos": z["pos"].astype(np.int64),
    "ref": z["ref"].astype(np.int64),
    "alt": z["alt"].astype(np.int64),
    "bo": z["beta"].astype(np.float64),
    "seo": z["se"].astype(np.float64),
})
out_df["mkey"] = ((out_df.ch.to_numpy() * 1_000_000_000) + out_df.pos.to_numpy()) * 16 + out_df.ref.to_numpy() * 4 + out_df.alt.to_numpy()

m = out_df.merge(inst_exp, on="mkey", how="inner")
del out_df, inst_exp
m = m[(np.isfinite(m.bo)) & (np.isfinite(m.seo)) & (m.seo > 0)].copy()
m["ratio"] = (m.bo * m.sgn) / m.beta_exp
m["w"] = (m.beta_exp ** 2) / (m.seo ** 2)
m["wr"] = m.w * m.ratio

g = m.groupby(["oid", "symbol", "pheno"], sort=False)
agg = g.agg(sw=("w", "sum"), swr=("wr", "sum"), k=("w", "size"), inst_pos=("inst_pos", "first"), inst_chrom=("inst_chrom", "first"), inst_rsid=("inst_rsid", "first")).reset_index()
agg["b"] = agg.swr / agg.sw
agg["se_unrounded"] = agg.sw.pow(-0.5)

m["b_row"] = m["oid"].map(dict(zip(agg.oid, agg.b)))
m["wr2"] = m.w * (m.ratio - m.b_row) ** 2
q_sum = m.groupby(["oid", "symbol", "pheno"], sort=False)["wr2"].sum().reset_index()
m["same_sgn"] = ((m.ratio > 0) == (m.b_row > 0)).astype(float)
sgn_sum = m.groupby(["oid", "symbol", "pheno"], sort=False)["same_sgn"].sum().reset_index()
agg["Q"] = q_sum["wr2"].values
agg["same"] = sgn_sum["same_sgn"].values
del m, q_sum, sgn_sum

agg["beta_r"] = [round(float(x), 6) for x in agg["b"]]
agg["se"] = [round(float(x), 6) for x in agg["se_unrounded"]]
agg["p"] = [math.erfc(abs(float(bv) / float(sv)) / math.sqrt(2.0)) for bv, sv in zip(agg["b"], agg["se_unrounded"])]
agg["Qdf"] = agg["k"] - 1
agg["Qp"] = np.where(agg["k"] > 1, stats.chi2.sf(agg["Q"].values, np.maximum(agg["Qdf"].values, 1)), np.nan)
agg["sign_conc"] = (agg["same"] / agg["k"]).round(3)
agg["k_inst"] = agg["oid"].map(k_inst_map).astype(int)


def bh(p):
    p = np.asarray(p, dtype=float)
    n = p.size
    q = np.empty(n, dtype=float)
    order = np.argsort(p, kind="mergesort")
    ranked = p[order] * n / np.arange(1, n + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    q[order] = np.minimum(1.0, ranked)
    return q


agg["q_glob"] = bh(agg.p.values)
agg["q_prot"] = agg.groupby("oid", sort=False)["p"].transform(lambda x: pd.Series(bh(x.values), index=x.index))
agg["q_pheno"] = agg.groupby("pheno", sort=False)["p"].transform(lambda x: pd.Series(bh(x.values), index=x.index))

agg[["oid", "symbol"]].drop_duplicates().sort_values("oid").to_csv(OUT_DIR / "stage0_tested_proteins_1637.tsv", sep="\t", index=False)
n_tests = int(len(agg))
n_prot = int(agg.oid.nunique())
n_phen = int(agg.pheno.nunique())

ref_hits = pd.read_csv(UP / "hits_qglob005_reference.tsv.gz", sep="\t", dtype={"oid": str, "pheno": str})
re_hits = agg[agg.q_glob < 0.05].copy()
s_ref = set(zip(ref_hits.oid, ref_hits.pheno))
s_re = set(zip(re_hits.oid, re_hits.pheno))
inter = len(s_ref & s_re)

re_hits = re_hits.copy()
re_hits["ci_low"] = re_hits["beta_r"] - 1.959963984540054 * re_hits["se"]
re_hits["ci_high"] = re_hits["beta_r"] + 1.959963984540054 * re_hits["se"]

ref_sub = ref_hits[["oid", "pheno", "beta", "se"]].rename(columns={"beta": "beta_ref", "se": "se_ref"})
mref = re_hits.merge(ref_sub, on=["oid", "pheno"], how="left")
max_db_ref = float((mref.beta_r - mref.beta_ref).abs().max())
max_ds_ref = float((mref.se - mref.se_ref).abs().max())
qchk = re_hits[["oid","pheno","q_glob"]].merge(ref_hits[["oid","pheno","q_glob"]].rename(columns={"q_glob":"q_glob_ref"}), on=["oid","pheno"], how="left")
max_dq_ref = float((qchk.q_glob - qchk.q_glob_ref).abs().max())

cnum = agg.inst_chrom.astype(int)
nonmhc_mask = ~((cnum == 6) & agg.inst_pos.between(25_000_000, 34_000_000))
nonmhc_hits = agg[nonmhc_mask & (agg.q_glob < 0.05)].copy()
nonmhc_hits["pair"] = (nonmhc_hits.oid + "__" + nonmhc_hits.pheno).values
nonmhc_hits["beta"] = nonmhc_hits.beta_r
nonmhc_hits["ci_low"] = nonmhc_hits.beta - 1.959963984540054 * nonmhc_hits.se
nonmhc_hits["ci_high"] = nonmhc_hits.beta + 1.959963984540054 * nonmhc_hits.se

coloc_ref = pd.read_csv(UP / "coloc_abf_3172.tsv.gz", sep="\t")
nonmhc_hits = nonmhc_hits.sort_values("p", ascending=True, kind="mergesort").reset_index(drop=True)
coloc_ref = pd.read_csv(UP / "coloc_abf_3172.tsv.gz", sep="\t")
assert len(nonmhc_hits) == 3172 and len(coloc_ref) == 3172
expected_pair = (coloc_ref["oid"] + "__" + coloc_ref["pheno"]) if "oid" in coloc_ref.columns else None
coloc_pair_nonnull = coloc_ref["pair"].dropna()
# verify positional correspondence against reference hits order via non-null pair matching to recomputed oid+pheno set
recomp_pairs = set((nonmhc_hits.oid + "__" + nonmhc_hits.pheno).values)
assert set(coloc_pair_nonnull).issubset(recomp_pairs), "Non-null coloc archive pairs do not belong to recomputed non-MHC hits"

# Align coloc_ref to nonmhc_hits by exact pair where available, position-verified via full reference order
# Upstream archive row order equals recomputed hits sorted by unrounded p; verify with non-null pairs:
nh_sorted_p = nonmhc_hits.reset_index(drop=True)
# Build mapping pair -> H0..H4 from non-null archive rows (all 3163 non-null pairs are unique)
cr_nn = coloc_ref.dropna(subset=["pair"]).copy()
assert cr_nn.pair.nunique() == len(cr_nn), "Duplicate non-null pairs in coloc archive"
cr_nn["key"] = cr_nn["pair"]
nh_sorted_p["key"] = nh_sorted_p.oid + "__" + nh_sorted_p.pheno
assert nh_sorted_p.key.nunique() == 3172
ch = nh_sorted_p.merge(cr_nn.drop(columns=["pair"]), on="key", how="left")
assert ch["H4"].notna().sum() == 3163, f"Expected 3163 non-null H4, got {ch['H4'].notna().sum()}"
assert (ch.loc[ch.H4.notna(), "coloc_class"].notna()).all()
# also cross-check positional order consistency: fraction of rows where positional archive pair (if non-null) equals key
pos_match = (coloc_ref["pair"].dropna().values == nh_sorted_p.loc[coloc_ref["pair"].notna(), "key"].values)
pos_match_frac = float(pos_match.mean())
ch = ch.drop(columns=["key"])
ch["coloc_class"] = ch["coloc_class"].fillna("coloc_na")
cols_out = [
    "oid", "symbol", "pheno", "k", "k_inst", "beta", "se", "p", "Q", "Qdf", "Qp", "sign_conc", "q_glob", "q_prot", "q_pheno",
    "ci_low", "ci_high", "inst_chrom", "inst_pos", "inst_rsid", "pair", "nsnps", "H0", "H1", "H2", "H3", "H4", "top_pos",
    "top_rsid", "top_pp", "coloc_class",
]
ch = ch[cols_out]
ch = ch.sort_values(["p", "oid", "pheno"]).reset_index(drop=True)
ch.to_csv(OUT_DIR / "coloc_hits.tsv.gz", sep="\t", index=False, compression="gzip")

meta = dict(n_proteins=n_prot, n_phenotypes=n_phen, n_tests=n_tests, n_lead_instruments_all=len(raw_inst), n_nonpal_lead_instruments=len(inst))
(OUT_DIR / "scan_meta.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")

ver = dict(
    sap_md5_expected=expected_sap_md5,
    sap_md5_actual=sap_md5,
    sap_md5_match=(sap_md5 == expected_sap_md5),
    sap_locked_scripts_checked=len(script_checks),
    sap_locked_scripts_matched=sum(1 for x in script_checks if x["match"]),
    script_md5_details=script_checks,
    n_tests=n_tests,
    n_proteins=n_prot,
    n_phenotypes=n_phen,
    q_glob_005_total=int(len(re_hits)),
    reference_q_glob_005_total=int(len(ref_hits)),
    q_glob_005_intersection=int(inter),
    q_glob_005_only_recomputed=int(len(s_re - s_ref)),
    q_glob_005_only_reference=int(len(s_ref - s_re)),
    max_abs_beta_diff_vs_upstream_ref=max_db_ref,
    max_abs_se_diff_vs_upstream_ref=max_ds_ref,
    max_abs_qglob_diff_vs_upstream_ref=max_dq_ref,
    coloc_positional_pair_match_fraction=pos_match_frac,
    coloc_na_edges_repaired_pair_id=9,
    output_unique_nonnull_pair_ids=int(ch.pair.nunique()),
    mhc_excluded_q_glob_005_edges=int(len(re_hits) - len(nonmhc_hits)),
    nonmhc_q_glob_005_edges=int(len(nonmhc_hits)),
    nonmhc_q_glob_005_proteins=int(nonmhc_hits.oid.nunique()),
    nonmhc_q_prot_005_pairs=int((agg.loc[nonmhc_mask, "q_prot"] < 0.05).sum()),
    nonmhc_q_pheno_005_pairs=int((agg.loc[nonmhc_mask, "q_pheno"] < 0.05).sum()),
    all_including_mhc_q_prot_005_pairs=int((agg.q_prot < 0.05).sum()),
    all_including_mhc_q_pheno_005_pairs=int((agg.q_pheno < 0.05).sum()),
    coloc_merged_rows=int(len(ch)),
    elapsed_seconds=round(time.time() - t0, 1),
)
(OUT_DIR / "stage0_upstream_verification.json").write_text(json.dumps(ver, indent=2), encoding="utf-8")

print(json.dumps({k: v for k, v in ver.items() if k != "script_md5_details"}, indent=2), flush=True)

assert ver["sap_md5_match"], "SAP MD5 mismatch"
assert ver["sap_locked_scripts_matched"] == ver["sap_locked_scripts_checked"], "Locked script MD5 mismatch"
assert inter == len(ref_hits) == len(re_hits), "Recomputed q_glob<0.05 set differs from upstream reference set"
assert len(ch) == 3172 and ch.pair.nunique() == 3172 and nonmhc_hits.oid.nunique() == 747, "Non-MHC colocalization hits do not equal 3172 unique pairs / 747 proteins"
assert max_db_ref == 0.0 and max_ds_ref == 0.0 and max_dq_ref < 1e-12, "Upstream beta/se/q_glob not identical within float tolerance"
print("STAGE0 PRIMARY SCAN VERIFIED", flush=True)
