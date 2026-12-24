# -*- coding: utf-8 -*-
"""Stream each UKB-PPP pQTL file (gzip, sorted by chrom then pos) and keep rows inside
the TSS +/-500kb cis window.  Early-exits as soon as pos > hi (zcat gets SIGPIPE).
usage: python3 extract_cis.py [nproc] [limit]
"""
import csv, os, sys, time, subprocess
from multiprocessing import Pool

OUT = "/home/user/Doubao/chats/20879626088568834/warehouse/99_work/bbj_pqtl_scan"
DEC = "/home/user/Doubao/chats/20879626088568834/warehouse/01_gwas/pqtl/decode/final_olink_ukb_bi"

rows = list(csv.DictReader(open(OUT + "/windows.tsv"), delimiter="\t"))


def run(r):
    out = f"{OUT}/cis/{r['oid']}_{r['symbol']}.tsv"
    if os.path.exists(out) and os.path.getsize(out) > 50:
        return (r["oid"], r["symbol"], "skip", os.path.getsize(out), 0.0)
    tmp = out + ".tmp"
    t0 = time.time()
    cmd = ("zcat '%s/%s' | mawk -F'\\t' 'NR==1{print; next} $1==\"%s\"{ if($2+0 < %s) next; if($2+0 > %s) exit; print }' > '%s'"
           % (DEC, r["file"], r["chrom"], r["lo"], r["hi"], tmp))
    rc = subprocess.call(["bash", "-c", cmd])
    if rc == 0 and os.path.exists(tmp):
        os.rename(tmp, out)
    return (r["oid"], r["symbol"], f"rc{rc}", os.path.getsize(tmp) if os.path.exists(tmp) else 0, round(time.time() - t0, 1))


if __name__ == "__main__":
    nproc = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    limit = int(sys.argv[2]) if len(sys.argv) > 2 else 0
    todo = rows[:limit] if limit else rows
    t0 = time.time()
    done = 0
    with Pool(nproc) as p:
        for res in p.imap_unordered(run, todo, chunksize=4):
            done += 1
            if done % 20 == 0 or res[2] != "skip" and res[2] != "rc0":
                print(done, res, "elapsed", round(time.time() - t0), flush=True)
    print("DONE", done, "in", round(time.time() - t0), "s", flush=True)