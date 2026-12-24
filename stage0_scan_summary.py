import json, sys
from pathlib import Path
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent / "lib"))
from panel_spec import DATA_DIR, OUT_DIR

OUT_DIR.mkdir(parents=True, exist_ok=True)
meta = json.loads((OUT_DIR / "scan_meta.json").read_text())
ver = json.loads((OUT_DIR / "stage0_upstream_verification.json").read_text())
h = pd.read_csv(OUT_DIR / "coloc_hits.tsv.gz", sep="\t")
cnum = h.inst_chrom.astype(str).str.replace("chr", "", regex=False)
nonmhc = ~((cnum == "6") & h.inst_pos.between(25_000_000, 34_000_000))
hs = h[(h.q_glob < 0.05) & nonmhc]

summary = dict(
    n_proteins=int(meta["n_proteins"]),
    n_phenotypes=int(meta["n_phenotypes"]),
    n_tests=int(meta["n_tests"]),
    n_qglob005_pairs_including_mhc=int(ver["q_glob_005_total"]),
    n_nonmhc_qglob005_pairs=int(len(hs)),
    n_nonmhc_qglob005_proteins=int(hs.oid.nunique()),
    n_mhc_excluded_qglob005_pairs=int(ver["mhc_excluded_q_glob_005_edges"]),
    sap_md5_match=bool(ver["sap_md5_match"]),
    locked_scripts_md5_matched=int(ver["sap_locked_scripts_matched"]),
    qglob005_reference_intersection=int(ver["q_glob_005_intersection"]),
)
pd.DataFrame([summary]).to_csv(OUT_DIR / "stage0_scan_summary.tsv", sep="\t", index=False)
print(json.dumps(summary), flush=True)
