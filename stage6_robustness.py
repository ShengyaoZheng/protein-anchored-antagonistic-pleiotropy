import os, sys, subprocess
from pathlib import Path
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent / "lib"))
from panel_spec import OUT_DIR, RSCRIPT

main = pd.read_csv(OUT_DIR / "stage5_main_table.tsv", sep="\t")
sec = pd.read_csv(OUT_DIR / "stage5_secondary_table.tsv", sep="\t")
mr = pd.read_csv(OUT_DIR / "stage2_mr_results.tsv", sep="\t")
hd = pd.read_csv(OUT_DIR / "stage2_harmonised.tsv", sep="\t")
hd = hd[hd.set == "P5e8_r205"].copy()

ex = pd.read_csv(OUT_DIR / "stage5_exclusions.tsv", sep="\t")
main_syms = main.symbol.unique().tolist()
sec_syms = sec.symbol.unique().tolist()
ex_syms = [x for x in ex.symbol.unique().tolist() if x not in main_syms and x not in sec_syms]
show_syms = main_syms + [s for s in sec_syms if s not in main_syms] + ex_syms
true_tier_map = {}
for _, rr in main.iterrows():
    true_tier_map.setdefault(rr.symbol, rr.tier)
for ss in sec_syms:
    true_tier_map[ss] = "secondary"
for ss in ex_syms:
    true_tier_map[ss] = "excluded"

rows = []
for sym in show_syms:
    s3sub = mr[(mr.symbol == sym) & (mr.set == "P5e8_r205")]
    for role in ["pos", "neg"]:
        q0 = s3sub[s3sub.role == role]
        if not len(q0):
            continue
        r = q0.iloc[0]
        d = dict(symbol=sym, role=role, pheno=r.endpoint, beta_main=r.beta, p_main=r.p)
        for st, tag in [("P5e8_r205", "main"), ("P5e8_r2_01", "ld_r2_01"), ("P1e4_r205", "p_1e4"), ("P1e4_r2_01", "p_1e4_r2_01")]:
            m = mr[(mr.symbol == sym) & (mr.role == role) & (mr.set == st)]
            if len(m):
                q = m.iloc[0]
                d[f"k_{tag}"] = int(q.k)
                d[f"beta_{tag}"] = float(q.beta)
                d[f"se_{tag}"] = float(q.se)
                d[f"p_{tag}"] = float(q.p)
                d[f"same_{tag}"] = bool(np.sign(q.beta) == np.sign(r.beta))
        rows.append(d)

ir = pd.DataFrame(rows)
ir["tier"] = ir.symbol.map(true_tier_map).fillna("other")
ir.to_csv(OUT_DIR / "stage6_instrument_robustness.tsv", sep="\t", index=False)

erecs = hd[["symbol", "role", "pheno", "beta_exp", "se_exp", "beta_out", "se_out"]].drop_duplicates(["symbol", "role", "pheno", "beta_exp", "beta_out"])
erecs.to_csv(OUT_DIR / "stage6_egger_input.tsv", sep="\t", index=False)

env = dict(os.environ)
env["HG_ANALYSIS_ROOT"] = str(OUT_DIR.parent)
env["HG_OUT_DIR"] = str(OUT_DIR)
env["HG_DATA_DIR"] = str(OUT_DIR.parents[0] / "data") if (OUT_DIR.parents[0] / "data").exists() else os.environ.get("HG_DATA_DIR", "")
subprocess.run([RSCRIPT, str(Path(__file__).resolve().parent / "stage6_egger_coloc.R")], check=True, env=env)


def tier_of(s):
    return true_tier_map.get(s, "other")


mres = pd.read_csv(OUT_DIR / "stage6_mr_egger.tsv", sep="\t")
mres["tier"] = mres.symbol.map(tier_of)
mres.to_csv(OUT_DIR / "stage6_mr_egger.tsv", sep="\t", index=False)

cres = pd.read_csv(OUT_DIR / "stage6_coloc_h4h3.tsv", sep="\t")
cres["tier"] = cres.symbol.map(tier_of)
cres.to_csv(OUT_DIR / "stage6_coloc_h4h3.tsv", sep="\t", index=False)
print("stage6 robustness done: instrument rows", len(ir), "egger", len(mres), "coloc", len(cres), flush=True)
