import sys
from pathlib import Path
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent / "lib"))
from panel_spec import OUT_DIR, CANDS

p = pd.read_csv(OUT_DIR / "stage1_coloc_pair_table.tsv", sep="\t").set_index("symbol")
rows = []
for s in CANDS:
    r = p.loc[s]
    for role in ["pos", "neg"]:
        ph = r[f"{role}_pheno"]
        rows.append(dict(oid=r.oid, symbol=s, pheno=ph, role=role, pair=f"{r.oid}__{ph}"))
d = pd.DataFrame(rows)
with open(OUT_DIR / "stage2_pairs.txt", "w") as f:
    f.write("\n".join(d.pair.tolist()) + "\n")
d[["oid", "symbol", "pheno", "role"]].to_csv(OUT_DIR / "stage3b_susie_pairs.tsv", sep="\t", index=False)
print("pairs:", len(d), flush=True)
