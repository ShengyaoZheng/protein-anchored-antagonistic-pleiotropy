import sys
from pathlib import Path
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent / "lib"))
from panel_spec import DATA_DIR, OUT_DIR

hd = pd.read_csv(OUT_DIR / "stage2_harmonised.tsv", sep="\t")
hd = hd[hd.set == "P5e8_r205"].copy()

man = pd.read_csv(DATA_DIR / "manifest_r12.tsv", sep="\t")[["phenocode", "num_cases", "num_controls"]]
hd = hd.merge(man, left_on="pheno", right_on="phenocode", how="left")

co_dir = DATA_DIR / "coloc_input_24"
n1_map = {}
for fn in sorted(co_dir.glob("*.tsv.gz")):
    stem = fn.name.replace(".tsv.gz", "")
    oid_s, ph_s = stem.split("__", 1)
    if (oid_s, ph_s) not in n1_map:
        d0 = pd.read_csv(fn, sep="\t", usecols=["n1", "s2"])
        n1_map[(oid_s, ph_s)] = float(d0.n1.mean())

pair = pd.read_csv(OUT_DIR / "stage1_coloc_pair_table.tsv", sep="\t")
oid_by_pheno_role = {}
for r in pair.itertuples(index=False):
    oid_by_pheno_role[(r.symbol, r.pos_pheno)] = r.oid
    oid_by_pheno_role[(r.symbol, r.neg_pheno)] = r.oid

hd["oid"] = [oid_by_pheno_role.get((s, p), "") for s, p in zip(hd.symbol, hd.pheno)]
hd["n_exp"] = [n1_map.get((o, p), np.nan) for o, p in zip(hd.oid, hd.pheno)]
maf_map = {}
for fn in (OUT_DIR / "stage2_instruments").glob("*.tsv"):
    d = pd.read_csv(fn, sep="\t")
    for r in d.itertuples(index=False):
        maf_map[str(r.rsid)] = float(r.MAF)
hd["MAF_exp"] = [maf_map.get(str(r), np.nan) for r in hd.rsid]

cols = ["symbol", "role", "pheno", "rsid", "beta_exp", "se_exp", "MAF_exp", "beta_out", "se_out", "eaf_out", "n_exp", "num_cases", "num_controls"]
hd = hd.drop_duplicates(["symbol", "role", "pheno", "rsid"])[cols]
hd.to_csv(OUT_DIR / "stage3e_steiger_input.tsv", sep="\t", index=False)
print("Steiger input SNP rows:", len(hd), "NA MAF_exp:", int(hd.MAF_exp.isna().sum()), flush=True)
