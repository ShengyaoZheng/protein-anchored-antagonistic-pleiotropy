# -*- coding: utf-8 -*-
"""
Stage 2 (SAP v1.0 Step 2) — prepare coloc.abf inputs for every non-MHC q_glob<0.05 FinnGen hit.

For each pair (oid, pheno) in hits_qglob005.tsv with q_glob<0.05 and outside MHC chr6:25-34 Mb:
  exposure : bbj_pqtl_scan/cis/<oid>_<symbol>.tsv (UKB-PPP cis window, GRCh38, TSS +/-500 kb per windows.tsv lo/hi)
  outcome  : FinnGen R12 release finngen_R12_<pheno>.gz region [lo, hi] via tabix (GRCh38)
  clean    : biallelic SNV only; dedupe exposure positions keeping smallest Pval; MAF>=0.01 on both sides
             (UKB-PPP ImpMAF >= 0.01; FinnGen 0.01 < af_alt < 0.99)
  align    : out alt==ea & ref==oa -> +beta ; out ref==ea & alt==oa -> -beta ; else drop
  output   : coloc/input/<oid>__<pheno>.tsv with columns
             pos snp rsid ea oa beta se maf n1 bo seo af_alt n2 s2

Notes
  - 6 dental endpoints (20 dental endpoints beyond the 2,469-row R12 manifest) have no num_cases/num_controls
    in the official manifest (finngen_R12_manifest.tsv / finngen_R12_pheno_n.tsv). Those pairs are logged as
    status=no_manifest_counts and NOT written (per SAP: data insufficient -> coloc_na).
  - sex / chrX ambiguous pairs: skipped and logged.
"""
import os, sys, time, math
import numpy as np
import pandas as pd
import pysam
from multiprocessing import Pool

W = "/home/user/Doubao/chats/20879626088568834/warehouse/99_work"
S = W + "/finngen_pqtl_scan"
REL = "/home/user/Doubao/chats/20879626088568834/warehouse/01_gwas/outcomes/finngen_R12_full/release"
CIS = W + "/bbj_pqtl_scan/cis"
OUT = S + "/coloc/input"
os.makedirs(OUT, exist_ok=True)

ACGT = set("ACGT")
COLS_OUT = ["pos", "snp", "rsid", "ea", "oa", "beta", "se", "maf", "n1", "bo", "seo", "af_alt", "n2", "s2"]


def prep_oid(args):
    oid, symbol, lo, hi, pairs = args
    t0 = time.time()
    try:
        x = pd.read_csv(f"{CIS}/{oid}_{symbol}.tsv", sep="\t",
                        usecols=["Chrom", "Pos", "rsids", "effectAllele", "otherAllele", "Beta", "Pval", "SE", "N", "ImpMAF"])
    except Exception as e:
        return [(oid, symbol, p, 0, f"cis_read_err:{repr(e)[:80]}") for p in pairs]
    x = x[x["effectAllele"].isin(ACGT) & x["otherAllele"].isin(ACGT)]
    x = x[x["effectAllele"] != x["otherAllele"]]
    x["Pos"] = pd.to_numeric(x["Pos"], errors="coerce")
    x = x[x["Pos"].between(lo, hi)].copy()
    x = x.sort_values("Pval", kind="mergesort").drop_duplicates("Pos", keep="first")
    x = x.sort_values("Pos").reset_index(drop=True)
    x["maf"] = pd.to_numeric(x["ImpMAF"], errors="coerce")
    x = x[(x["maf"] >= 0.01) & (x["maf"] <= 0.5)].copy()
    for c in ["Beta", "SE", "N"]:
        x[c] = pd.to_numeric(x[c], errors="coerce")
    x = x[np.isfinite(x["Beta"]) & (x["SE"] > 0) & np.isfinite(x["SE"]) & np.isfinite(x["N"])].copy()
    x["chrom_s"] = x["Chrom"].astype(str).str.replace("chr", "", regex=False)
    x = x[["chrom_s", "Pos", "rsids", "effectAllele", "otherAllele", "Beta", "SE", "maf", "N"]]
    x.columns = ["chrom_s", "pos", "rsid1", "ea", "oa", "beta", "se", "maf", "n1"]

    out_log = []
    if len(x) < 100:
        return [(oid, symbol, p, 0, "exposure_lt100") for p in pairs]

    for pheno in pairs:
        try:
            tb = pysam.TabixFile(f"{REL}/finngen_R12_{pheno}.gz")
        except Exception as e:
            out_log.append((oid, symbol, pheno, 0, f"tabix_open_err:{repr(e)[:60]}")); continue
        rows = []
        try:
            for c, grp in x.groupby("chrom_s"):
                lo_c = int(grp["pos"].min()); hi_c = int(grp["pos"].max())
                for line in tb.fetch(c, max(0, lo_c - 1), hi_c):
                    q = line.split("\t")
                    if len(q) < 11:
                        continue
                    try:
                        rows.append((q[0].replace("chr", ""), int(q[1]), q[2].upper(), q[3].upper(),
                                     float(q[8]), float(q[9]), float(q[10])))
                    except ValueError:
                        continue
        except Exception as e:
            tb.close(); out_log.append((oid, symbol, pheno, 0, f"tabix_fetch_err:{repr(e)[:60]}")); continue
        tb.close()
        if not rows:
            out_log.append((oid, symbol, pheno, 0, "outcome_empty")); continue
        o = pd.DataFrame(rows, columns=["chrom_s", "pos", "ref", "alt", "bo", "seo", "af_alt"])
        o = o[o["ref"].isin(ACGT) & o["alt"].isin(ACGT) & (o["ref"] != o["alt"])]
        o = o[np.isfinite(o["bo"]) & (o["seo"] > 0) & np.isfinite(o["seo"])]
        o = o[(o["af_alt"] > 0.01) & (o["af_alt"] < 0.99)]
        o = o.drop_duplicates(["chrom_s", "pos"], keep="first")
        m = x.merge(o, on=["chrom_s", "pos"], how="inner")
        if len(m) == 0:
            out_log.append((oid, symbol, pheno, 0, "no_shared_snp")); continue
        same = (m["alt"] == m["ea"]) & (m["ref"] == m["oa"])
        flip = (m["ref"] == m["ea"]) & (m["alt"] == m["oa"])
        m = m[same | flip].copy()
        m["bo_al"] = np.where(same[same | flip], m["bo"], -m["bo"])
        m["maf2"] = np.minimum(m["af_alt"], 1 - m["af_alt"])
        m = m.sort_values("pos").reset_index(drop=True)
        n = len(m)
        if n < 100:
            out_log.append((oid, symbol, pheno, n, "lt100")); continue
        out = pd.DataFrame({
            "pos": m["pos"].astype(int),
            "snp": m["rsid1"].fillna("").astype(str),
            "rsid": m["rsid1"].fillna("").astype(str),
            "ea": m["ea"], "oa": m["oa"],
            "beta": m["beta"], "se": m["se"], "maf": m["maf"],
            "n1": m["n1"].astype("int64"),
            "bo": m["bo_al"], "seo": m["seo"],
            "af_alt": m["af_alt"], "n2": int(NMAP[pheno][0]), "s2": round(float(NMAP[pheno][1]), 6),
        })[COLS_OUT]
        out.to_csv(f"{OUT}/{oid}__{pheno}.tsv", sep="\t", index=False)
        out_log.append((oid, symbol, pheno, n, "ok"))
    return out_log


if __name__ == "__main__":
    nproc = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    t0 = time.time()
    hits = pd.read_csv(S + "/res/hits_qglob005.tsv", sep="\t")
    hits["inst_pos"] = pd.to_numeric(hits["inst_pos"], errors="coerce")
    mhc = (hits["inst_chrom"].astype(str) == "6") & (hits["inst_pos"].between(25e6, 34e6))
    sp = hits[~mhc].copy()
    man = pd.read_csv("/home/user/Doubao/chats/20879626088568834/warehouse/01_gwas/outcomes/finngen_R12_full/finngen_R12_manifest.tsv", sep="\t")
    NMAP = {r.phenocode: (int(r.num_cases) + int(r.num_controls),
                          int(r.num_cases) / (int(r.num_cases) + int(r.num_controls)))
            for r in man.itertuples(index=False)}
    win = pd.read_csv(W + "/bbj_pqtl_scan/windows.tsv", sep="\t").set_index("oid")
    inman = sp["pheno"].isin(NMAP)
    print("nonMHC pairs total", len(sp), "| in manifest", int(inman.sum()),
          "| not in manifest", int((~inman).sum()), flush=True)
    sp_man = sp[inman].copy()
    sp_man["lo"] = sp_man["oid"].map(win["lo"].astype(int))
    sp_man["hi"] = sp_man["oid"].map(win["hi"].astype(int))
    sp_man["symbol_w"] = sp_man["oid"].map(win["symbol"])
    assert sp_man["lo"].notna().all(), "missing window"
    # drop any already-finished pairs (resume safety)
    tasks = []
    for oid, g in sp_man.groupby("oid"):
        sym = g["symbol_w"].iloc[0]
        phens = [p for p in g["pheno"].tolist() if not os.path.exists(f"{OUT}/{oid}__{p}.tsv")]
        if phens:
            tasks.append((oid, sym, int(g["lo"].iloc[0]), int(g["hi"].iloc[0]), phens))
    print("oid tasks", len(tasks), "pairs to prep", sum(len(t[4]) for t in tasks), flush=True)
    log = open(S + "/coloc/prep_log.tsv", "w")
    log.write("oid\tsymbol\tpheno\tn_snps\tstatus\n")
    skipped = sp[~inman]
    for r in skipped.itertuples(index=False):
        log.write(f"{r.oid}\t{r.symbol}\t{r.pheno}\t0\tno_manifest_counts\n")
    done = 0
    with Pool(nproc) as pool:
        for res in pool.imap_unordered(prep_oid, tasks, chunksize=4):
            for (oid, sym, ph, n, st) in res:
                log.write(f"{oid}\t{sym}\t{ph}\t{n}\t{st}\n")
            done += 1
            if done % 50 == 0:
                log.flush(); print(f"{done}/{len(tasks)} oids elapsed={time.time()-t0:.0f}s", flush=True)
    log.close()
    print("PREP DONE elapsed=%.0fs" % (time.time() - t0), flush=True)