import sys, time, os
from pathlib import Path
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent / "lib"))
from panel_spec import DATA_DIR, ANALYSIS_ROOT, CANDS, CAND_OIDS
from align_utils import is_palindromic
import ld_1000g as L

LD_DIR = ANALYSIS_ROOT / "out/stage2_ld"
INS_DIR = ANALYSIS_ROOT / "out/stage2_instruments"
LD_DIR.mkdir(parents=True, exist_ok=True)
INS_DIR.mkdir(parents=True, exist_ok=True)

win = pd.read_csv(DATA_DIR / "windows.tsv", sep="\t").set_index("oid")
pool = pd.read_csv(DATA_DIR / "cis_candidates.tsv.gz", sep="\t")


def clump(d, R, ids, r2max, pthr):
    if not np.all(np.isfinite(R)):
        raise ValueError("R contains non-finite values")
    sub = d[(d.Pval < pthr) & d.rsid.isin(ids)].sort_values(["Pval", "Pos"])
    keep = []
    idx = {r: i for i, r in enumerate(ids)}
    for rs in sub.rsid:
        i = idx[rs]
        if all(R[i, idx[k]] ** 2 < r2max for k in keep):
            keep.append(rs)
    return sub[sub.rsid.isin(keep)].copy()


for sym in CANDS:
    oid = CAND_OIDS[sym]
    t0 = time.time()
    lo, hi = int(win.loc[oid, "lo"]), int(win.loc[oid, "hi"])
    chrom = str(win.loc[oid, "chrom"]).replace("chr", "")
    d = pool[pool.symbol == sym].copy()
    d["MAF"] = np.minimum(d.ImpMAF, 1 - d.ImpMAF)
    d["rsid"] = d.rsids.astype(str).str.split(",").str[0]
    d["F"] = (d.Beta / d.SE) ** 2
    pal = [is_palindromic(a, b) for a, b in zip(d.effectAllele, d.otherAllele)]
    d = d[(d.Pos >= lo) & (d.Pos <= hi) & (d.MAF >= 0.01) & (d.F >= 10) & d.rsid.str.startswith("rs") & ~np.array(pal)].copy()
    d = d.sort_values("Pval").drop_duplicates("rsid").drop_duplicates("Pos")
    relax = d[d.Pval < 1e-4]
    ids = relax.rsid.tolist()

    npz = LD_DIR / f"{sym}_ld.npz"
    use_cache = npz.exists() and os.environ.get("HG_REBUILD_LD", "0") != "1"
    if use_cache:
        z = np.load(npz, allow_pickle=True)
        present = list(z["ids"])
        R = z["R"]
    else:
        present = None
        for attempt in range(4):
            try:
                present, X, _ = L.ld_for_ids(chrom, lo, hi, ids, flank=20000)
                if present is not None:
                    break
            except Exception as e:
                print(f"LD retry {attempt + 1} for {sym}: {e}", flush=True)
                time.sleep(3 * (attempt + 1))
        if present is None:
            raise RuntimeError(f"1000G LD fetch failed for {sym}")
        R = L.ld_matrix(X) if len(present) > 1 else np.zeros((len(present), len(present)))
        assert R.shape == (len(present), len(present))
        np.savez_compressed(npz, ids=np.array(present), R=R.astype(np.float64))

    rows = []
    for lab, pthr, r2max in [("P5e8_r205", 5e-8, 0.05), ("P5e8_r2_01", 5e-8, 0.01),
                             ("P1e4_r205", 1e-4, 0.05), ("P1e4_r2_01", 1e-4, 0.01)]:
        k = clump(d, R, present, r2max, pthr)
        k["set"] = lab
        rows.append(k)
    ins = pd.concat(rows, ignore_index=True)
    ins = ins[["set", "rsid", "Chrom", "Pos", "effectAllele", "otherAllele", "Beta", "SE", "Pval", "F", "ImpMAF", "MAF"]]
    ins.to_csv(INS_DIR / f"{sym}.tsv", sep="\t", index=False)
    counts = {lab: len(g) for lab, g in ins.groupby("set")}
    print(f"{sym}: pool={len(d)}, in1000G={len(present)}, sets={counts}, t={time.time() - t0:.0f}s", flush=True)
