import sys, time
from pathlib import Path
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent / "lib"))
from panel_spec import DATA_DIR, OUT_DIR, SUSIE_DIR
import ld_1000g as L

SUSIE_DIR.mkdir(parents=True, exist_ok=True)
WIN = pd.read_csv(DATA_DIR / "windows.tsv", sep="\t").set_index("oid")
COLOC_IN = DATA_DIR / "coloc_input_24"
COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}


def align(ea, oa, ref, alt):
    ea, oa = str(ea).upper(), str(oa).upper()
    ref, alt = str(ref).upper(), str(alt).upper()
    if {ea, oa} == {"A", "T"} or {ea, oa} == {"C", "G"}:
        return 0
    if alt == ea and ref == oa:
        return 1
    if ref == ea and alt == oa:
        return -1
    cea, coa = COMP.get(ea, ""), COMP.get(oa, "")
    if alt == cea and ref == coa:
        return 1
    if ref == cea and alt == coa:
        return -1
    return 0


def prep_pair(oid, pheno):
    meta_p = SUSIE_DIR / f"{oid}__{pheno}.meta.tsv"
    r_p = SUSIE_DIR / f"{oid}__{pheno}.R.bin"
    if meta_p.exists() and r_p.exists():
        m = pd.read_csv(meta_p, sep="\t")
        return f"cached n={len(m)}"
    f_in = COLOC_IN / f"{oid}__{pheno}.tsv.gz"
    d = pd.read_csv(f_in, sep="\t")
    d = d[d["rsid"].astype(str).str.startswith("rs")].drop_duplicates("rsid").reset_index(drop=True)
    chrom = str(WIN.loc[oid, "chrom"]).replace("chr", "")
    ids = d["rsid"].astype(str).tolist()
    lr = L.lift_region(chrom, int(d["pos"].min()), int(d["pos"].max()), flank=15000)
    if lr is None:
        return "liftover_failed"
    c37, s37, e37 = lr
    reg = None
    for att in range(4):
        try:
            L.invalidate_region(chrom, s37, e37)
            reg = L.fetch_region_hg19(chrom, s37, e37, keep_ids=set(ids))
            if reg and len(reg) >= 50:
                break
            reg = None
        except Exception as ex:
            print(f"  LD retry {att + 1} for {oid} {pheno}: {str(ex)[:120]}", flush=True)
            L.invalidate_region(chrom, s37, e37)
        time.sleep(2 + att * 3)
    if not reg:
        return "ld_fetch_failed"
    present = [rs for rs in ids if rs in reg]
    if len(present) < 50:
        return f"no_ld_variants={len(present)}"

    rows = []
    used = []
    for i, rs in enumerate(present):
        row = d[d["rsid"] == rs].iloc[0]
        pos37, ref, alt, dos = reg[rs]
        sg = align(row["ea"], row["oa"], ref, alt)
        if sg == 0:
            continue
        af = float(np.mean(dos)) / 2.0
        if af < 0.01 or af > 0.99:
            continue
        z1 = float(row["beta"]) / float(row["se"]) * sg
        z2 = float(row["bo"]) / float(row["seo"]) * sg
        if not (np.isfinite(z1) and np.isfinite(z2)):
            continue
        used.append(i)
        rows.append(dict(rsid=rs, pos=int(row["pos"]), ea=row["ea"], oa=row["oa"],
                         z_exp=z1, z_out=z2, n1=float(row["n1"]), n2=float(row["n2"]),
                         beta_out=float(row["bo"]) * sg, se_out=float(row["seo"])))
    if len(used) < 50:
        return f"too_few_aligned={len(used)}"
    X = np.vstack([reg[present[i]][3] for i in used])
    R = L.ld_matrix(X).astype(np.float32)
    pd.DataFrame(rows).to_csv(meta_p, sep="\t", index=False)
    R.tofile(r_p)
    return f"ok n={len(used)} ({len(d)} input)"


if __name__ == "__main__":
    pairs = pd.read_csv(OUT_DIR / "stage3b_susie_pairs.tsv", sep="\t")
    t0 = time.time()
    for i, r in enumerate(pairs.itertuples(index=False)):
        try:
            msg = prep_pair(r.oid, r.pheno)
        except Exception as e:
            msg = "ERR " + str(e)[:120]
        print(i + 1, r.oid, r.pheno, msg, "elapsed=%ds" % (time.time() - t0), flush=True)
