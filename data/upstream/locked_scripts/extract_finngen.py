# -*- coding: utf-8 -*-
"""Extract UKB-PPP cis instrument positions (hg38) from all 2,489 FinnGen R12 endpoint files.

FinnGen R12 release format (tabix-indexed, GRCh38, chrom without 'chr'):
  #chrom pos ref alt rsids nearest_genes pval mlogp beta sebeta af_alt af_alt_cases af_alt_controls
Alignment: position-based (rsids column may contain comma-separated multiple IDs -> not reliable).
Output: outcome/<ENDPOINT>.tsv.gz  (one row per FinnGen variant overlapping an instrument position)
  rsid  chr  pos  ref  alt  beta  se  p  af_alt
"""
import os, csv, gzip, sys, time, glob
from collections import defaultdict
from multiprocessing import Pool
import pysam

S = "/home/user/Doubao/chats/20879626088568834/warehouse/99_work/finngen_pqtl_scan"
REL = "/home/user/Doubao/chats/20879626088568834/warehouse/01_gwas/outcomes/finngen_R12_full/release/"
INST = "/home/user/Doubao/chats/20879626088568834/warehouse/99_work/bbj_pqtl_scan/inst/instruments.tsv"

inst = [r for r in csv.DictReader(open(INST), delimiter="\t")
        if r["palindromic"] == "0" and float(r["F"]) >= 10]
selflog = []

pos_by_chr = defaultdict(list)
for r in inst:
    pos_by_chr[str(r["chrom"]).replace("chr", "")].append(int(r["pos"]))
for c in pos_by_chr:
    pos_by_chr[c] = sorted(set(pos_by_chr[c]))


def one_file(fname):
    ep = os.path.basename(fname)[len("finngen_R12_"):-len(".gz")]
    outp = os.path.join(S, "outcome", ep + ".tsv.gz")
    tb = pysam.TabixFile(fname)
    rows = []
    npos = 0
    for c, ps in pos_by_chr.items():
        for pos in ps:
            try:
                it = tb.fetch(c, pos - 1, pos)
            except (ValueError, KeyError):
                continue
            got = False
            for line in it:
                p = line.rstrip("\n").split("\t")
                if int(p[1]) != pos:
                    continue
                got = True
                rows.append((p[4], c, p[1], p[2], p[3], p[8], p[9], p[6], p[10]))
            if got:
                npos += 1
    tb.close()
    with gzip.open(outp, "wt") as fh:
        fh.write("rsid\tchr\tpos\tref\talt\tbeta\tse\tp\taf_alt\n")
        for x in rows:
            fh.write("\t".join(x) + "\n")
    return ep, len(rows), npos


if __name__ == "__main__":
    files = sorted(glob.glob(REL + "finngen_R12_*.gz"))
    files = [f for f in files if not f.endswith(".tbi")]
    # resume: skip endpoints whose outcome file already exists (validated non-empty gz)
    def _ok(f):
        ep = os.path.basename(f)[len("finngen_R12_"):-len(".gz")]
        p = os.path.join(S, "outcome", ep + ".tsv.gz")
        try:
            with gzip.open(p, "rt") as fh:
                return sum(1 for _ in fh) > 100
        except Exception:
            return False
    files = [f for f in files if not _ok(f)]
    print("remaining files:", len(files), flush=True)
    nproc = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    t0 = time.time()
    log = open(S + "/logs/extract_finngen.tsv", "at")
    if log.tell() == 0:
        log.write("pheno\tn_rows\tn_pos_matched\n")
    done = 0
    with Pool(nproc) as pool:
        for ep, nr, npos in pool.imap_unordered(one_file, files, chunksize=4):
            log.write(f"{ep}\t{nr}\t{npos}\n")
            done += 1
            if done % 50 == 0:
                log.flush()
                print(f"{done}/{len(files)} elapsed={time.time()-t0:.0f}s", flush=True)
    log.close()
    print("DONE", done, f"elapsed={time.time()-t0:.0f}s", flush=True)