# -*- coding: utf-8 -*-
"""UKB-PPP cis instruments (1,736 non-palindromic proteins) x 2,489 FinnGen R12 endpoints : IVW fixed-effect MR scan.

Input : outcome/<ENDPOINT>.tsv.gz (from extract_finngen.py: rsid chr pos ref alt beta se p af_alt)
        instruments: bbj_pqtl_scan/inst/instruments.tsv (hg38; same build as FinnGen R12)
Align : position-based (chrom, pos); alleles:
          alt == ea and ref == oa -> beta_out = +beta
          ref == ea and alt == oa -> beta_out = -beta
          else -> skipped
Stats : identical to bbj_pqtl_scan/scripts/scan.py
          w = beta_e^2 / se_o^2 ; ratio = beta_o / beta_e
          beta = sum(w*ratio)/sum(w) ; se = 1/sqrt(sum(w)) ; z = beta/se ; p = 2*Phi(-|z|)
          Q = sum(w*(ratio-beta)^2) ; Qdf = k-1 ; Qp = chi2.sf(Q, Qdf) if k>1 else NaN
BH    : global (all tests), per protein (oid), per phenotype (ep)  -- NaN excluded from family
Out   : res/parts/<ep>.tsv, then res/mr_scan_finngen.tsv.gz + res/hits_qglob005.tsv
"""
import os, sys, gzip, csv, math, glob, time
from collections import defaultdict
from multiprocessing import Pool
import numpy as np
from scipy.stats import chi2

S = "/home/user/Doubao/chats/20879626088568834/warehouse/99_work/finngen_pqtl_scan"
INST = "/home/user/Doubao/chats/20879626088568834/warehouse/99_work/bbj_pqtl_scan/inst/instruments.tsv"

inst = [r for r in csv.DictReader(open(INST), delimiter="\t")
        if r["palindromic"] == "0" and float(r["F"]) >= 10]
BY_POS = defaultdict(list)
for r in inst:
    r["beta"] = float(r["beta"]); r["se"] = float(r["se"])
    r["chrom"] = str(r["chrom"]).replace("chr", "")
    r["pos"] = int(r["pos"])
    BY_POS[(r["chrom"], r["pos"])].append(r)
PROTS = sorted(set(r["oid"] + "|" + r["symbol"] for r in inst))
K_INST = defaultdict(int)
for r in inst:
    K_INST[r["oid"] + "|" + r["symbol"]] += 1

COLS = ["oid", "symbol", "pheno", "k", "k_inst", "beta", "se", "p", "Q", "Qdf", "Qp", "sign_conc"]


def one_pheno(args):
    fpath, out_path = args
    ep = os.path.basename(fpath)[:-len(".tsv.gz")]
    acc = defaultdict(list)
    nrows = 0
    with gzip.open(fpath, "rt") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            p = line.rstrip("\n").split("\t")
            c = p[1]; pos = int(p[2])
            recs = BY_POS.get((c, pos))
            if not recs:
                continue
            nrows += 1
            ref = p[3].upper(); alt = p[4].upper()
            try:
                bo = float(p[5]); seo = float(p[6])
            except ValueError:
                continue
            if not (math.isfinite(bo) and math.isfinite(seo)) or seo <= 0:
                continue
            for r in recs:
                ea = r["ea"].upper(); oa = r["oa"].upper()
                if alt == ea and ref == oa:
                    bo_s = bo
                elif ref == ea and alt == oa:
                    bo_s = -bo
                else:
                    continue
                acc[r["oid"] + "|" + r["symbol"]].append((r["beta"], r["se"], bo_s, seo))
    with open(out_path, "w") as out:
        out.write("\t".join(COLS) + "\n")
        for prot, a in acc.items():
            ws = [(be ** 2) / (seo ** 2) for be, see, bo, seo in a]
            ratios = [bo / be for be, see, bo, seo in a]
            sw = sum(ws)
            if sw <= 0:
                continue
            b = sum(w * r for w, r in zip(ws, ratios)) / sw
            se = sw ** -0.5
            z = b / se
            pv = math.erfc(abs(z) / math.sqrt(2))
            k = len(a)
            Q = sum(w * (r - b) ** 2 for w, r in zip(ws, ratios))
            Qp = float(chi2.sf(Q, k - 1)) if k > 1 else float("nan")
            same = sum(1 for r in ratios if (r > 0) == (b > 0))
            oid, sym = prot.split("|")
            out.write("\t".join(map(str, [oid, sym, ep, k, K_INST[prot], round(b, 6), round(se, 6),
                                          repr(pv), round(Q, 3), k - 1, Qp, round(same / k, 3)])) + "\n")
    return ep, nrows, len(acc)


def bh(p):
    """BH-FDR on numpy array p (no NaN expected here); returns q array."""
    p = np.asarray(p, dtype=float)
    n = p.size
    q = np.empty(n)
    order = np.argsort(p, kind="mergesort")
    ranked = p[order] * n / np.arange(1, n + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    q[order] = np.minimum(1.0, ranked)
    return q


if __name__ == "__main__":
    files = sorted(glob.glob(S + "/outcome/*.tsv.gz"))
    partdir = S + "/res/parts"
    os.makedirs(partdir, exist_ok=True)
    nproc = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    t0 = time.time()
    args = [(f, os.path.join(partdir, os.path.basename(f).replace(".tsv.gz", ".tsv"))) for f in files]
    log = open(S + "/logs/scan_finngen.log", "wt")
    done = 0
    with Pool(nproc) as pool:
        for ep, nrows, nprot in pool.imap_unordered(one_pheno, args, chunksize=4):
            log.write(f"{ep}\t{nrows}\t{nprot}\n"); done += 1
            if done % 100 == 0:
                log.flush(); print(f"{done}/{len(args)} elapsed={time.time()-t0:.0f}s", flush=True)
    log.close()
    print("parts done", done, f"elapsed={time.time()-t0:.0f}s", flush=True)

    # combine for BH
    import pandas as pd
    dfs = [pd.read_csv(os.path.join(partdir, f), sep="\t", dtype={"oid": "str", "symbol": "str", "pheno": "str"})
           for f in sorted(os.listdir(partdir))]
    df = pd.concat(dfs, ignore_index=True)
    print("total rows", len(df), flush=True)
    df["q_glob"] = bh(df["p"].values)
    df["q_prot"] = df.groupby("oid", sort=False)["p"].transform(lambda x: pd.Series(bh(x.values), index=x.index))
    df["q_pheno"] = df.groupby("pheno", sort=False)["p"].transform(lambda x: pd.Series(bh(x.values), index=x.index))
    df = df.sort_values("p")
    df.to_csv(S + "/res/mr_scan_finngen.tsv.gz", sep="\t", index=False, compression="gzip")
    hits = df[df["q_glob"] < 0.05].copy()
    hits["ci_low"] = hits["beta"] - 1.959963984540054 * hits["se"]
    hits["ci_high"] = hits["beta"] + 1.959963984540054 * hits["se"]
    # add instrument info
    imap = {r["oid"]: r for r in inst}
    hits["inst_chrom"] = hits["oid"].map(lambda o: imap[o]["chrom"])
    hits["inst_pos"] = hits["oid"].map(lambda o: imap[o]["pos"])
    hits["inst_rsid"] = hits["oid"].map(lambda o: imap[o]["rsid"])
    hits.to_csv(S + "/res/hits_qglob005.tsv", sep="\t", index=False)
    print("tests", len(df), "proteins", df["oid"].nunique(), "phenos", df["pheno"].nunique(), flush=True)
    print("q_glob<0.05", len(hits), "q_prot<0.05", int((df["q_prot"] < 0.05).sum()),
          "q_pheno<0.05", int((df["q_pheno"] < 0.05).sum()), flush=True)
    print("DONE elapsed=%.0fs" % (time.time() - t0), flush=True)