import sys
from pathlib import Path
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent / "lib"))
from panel_spec import DATA_DIR, OUT_DIR, CANDS

pair = pd.read_csv(OUT_DIR / "stage1_coloc_pair_table.tsv", sep="\t")
terms = pd.read_csv(DATA_DIR / "novelty_terms.tsv", sep="\t").drop_duplicates("pheno").set_index("pheno")["term"].to_dict()
nf = pd.read_csv(DATA_DIR / "novelty_final.tsv.gz", sep="\t")
nf = nf.set_index(["oid", "pheno"])

rows = []
for sym in CANDS:
    r = pair[pair.symbol == sym].iloc[0]
    row = dict(symbol=sym, oid=r.oid)
    classes = []
    for side in ["pos", "neg"]:
        ph = r[f"{side}_pheno"]
        key = (r.oid, ph)
        row[f"{side}_pheno"] = ph
        row[f"{side}_term"] = terms.get(ph, ph)
        if key in nf.index:
            nr = nf.loc[key]
            if isinstance(nr, pd.DataFrame):
                nr = nr.iloc[0]
            nc = str(nr.novelty_class)
            pmn = nr.pm_strict_n
            gwas = str(nr.gwas_matched_traits)
            reason = str(nr.known_reason)
            row[f"{side}_novel"] = (nc == "novel_screen")
            row[f"{side}_novelty_class"] = nc
            row[f"{side}_pm_strict"] = int(pmn)
            row[f"{side}_gwas"] = gwas
            row[f"{side}_reason"] = reason
        else:
            row[f"{side}_novel"] = False
            row[f"{side}_novelty_class"] = "missing"
            row[f"{side}_pm_strict"] = 0
            row[f"{side}_gwas"] = "-"
            row[f"{side}_reason"] = "no_novelty_record"
        classes.append(row[f"{side}_novelty_class"])
    row["novel_pos"] = row["pos_novel"]
    row["novel_neg"] = row["neg_novel"]
    row["n_sides_novel"] = int(row["pos_novel"]) + int(row["neg_novel"])
    row["verdict"] = "both_screen_novel" if row["n_sides_novel"] == 2 else ("one_side_screen_novel" if row["n_sides_novel"] == 1 else "neither_screen_novel")
    rows.append(row)

out = pd.DataFrame(rows)
out.to_csv(OUT_DIR / "stage3a_novelty_matrix.tsv", sep="\t", index=False)
print(out[["symbol", "n_sides_novel", "novel_pos", "novel_neg", "pos_novelty_class", "neg_novelty_class"]].to_string(index=False), flush=True)
