# -*- coding: utf-8 -*-
"""Extract instrument-SNP rows from the 220 BBJ v3 phenotype zips (hg19; two formats).

Format A (binary traits, SAIGE): v CHR POS SNPID Allele1 Allele2 AC_Allele2 AF_Allele2 imputationInfo N BETA SE Tstat p.value ...
   -> effect allele = Allele2 (ALT); eaf = AF_Allele2; p = p.value (SPA)
Format B (quantitative, BOLT):  v SNP CHR BP GENPOS ALLELE1 ALLELE0 A1FREQ INFO CHISQ_LINREG P_LINREG BETA SE CHISQ_BOLT_LMM_INF P_BOLT_LMM_INF
   -> effect allele = ALLELE1; eaf = A1FREQ; p = P_BOLT_LMM_INF (also keep P_LINREG as p_alt)

usage: python3 extract_bbj.py [nproc] [limit]
out: outcome/<PHENO>.tsv.gz ; logs/bbj_extract.tsv
"""
import os, sys, gzip, zipfile, subprocess, time, tempfile
from multiprocessing import Pool

S = "/home/user/Doubao/chats/20879626088568834/warehouse/99_work/bbj_pqtl_scan"
ZDIR = "/home/user/Doubao/chats/38461092562327810/BBJ_full/data/01_v3_BBJ_220pheno"
PAT = S + "/inst/inst_rsids.txt"
targets = set(x.strip() for x in open(PAT) if x.strip())


def process(zpath):
    ph = os.path.basename(zpath).split(".")[3]
    out = f"{S}/outcome/{ph}.tsv.gz"
    if os.path.exists(out) and os.path.getsize(out) > 50:
        return (ph, "skip", 0, 0)
    t0 = time.time()
    z = zipfile.ZipFile(zpath)
    inner = [n for n in z.namelist() if n.endswith("auto.txt.gz")]
    if not inner:
        z.close(); return (ph, "no_auto", 0, 0)
    inner = inner[0]
    with z.open(inner) as raw, gzip.open(raw, "rt") as gz:
        hdr = gz.readline().rstrip("\n").split("\t")
    z.close()
    ix = {h: i for i, h in enumerate(hdr)}
    if "SNPID" in ix:
        fmt = "A"; c_rs, c_chr, c_pos, c_ea, c_oa, c_eaf, c_b, c_se, c_p, c_n, c_palt = (
            ix["SNPID"], ix["CHR"], ix["POS"], ix["Allele2"], ix["Allele1"], ix["AF_Allele2"],
            ix["BETA"], ix["SE"], ix["p.value"], ix["N"], ix["p.value.NA"])
    elif "SNP" in ix and "P_BOLT_LMM_INF" in ix:
        fmt = "B"; c_rs, c_chr, c_pos, c_ea, c_oa, c_eaf, c_b, c_se, c_p, c_n, c_palt = (
            ix["SNP"], ix["CHR"], ix["BP"], ix["ALLELE1"], ix["ALLELE0"], ix["A1FREQ"],
            ix["BETA"], ix["SE"], ix["P_BOLT_LMM_INF"], None, ix["P_LINREG"])
    else:
        return (ph, "unknown_fmt:" + ",".join(hdr[:4]), 0, 0)

    tmp = tempfile.NamedTemporaryFile(prefix="bbj_", suffix=".txt", dir=S + "/tmp", delete=False)
    tmp.close()
    cmd = f"unzip -p '{zpath}' '{inner}' | gzip -dc | grep -F -w -f {PAT} > '{tmp.name}'"
    subprocess.call(["bash", "-c", cmd])

    n = 0
    with open(tmp.name) as fh, gzip.open(out + ".tmp", "wt") as outf:
        outf.write("rsid\tchr\tpos\tea\toa\teaf\tbeta\tse\tp\tn\tp_alt\n")
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 15: continue
            rs = p[c_rs]
            if rs not in targets: continue
            try:
                beta = float(p[c_b]); se = float(p[c_se]); pv = float(p[c_p]); eaf = float(p[c_eaf])
                if c_n is not None: nn = p[c_n]
                else: nn = "NA"
                palt = p[c_palt]
            except ValueError:
                continue
            outf.write(f"{rs}\t{p[c_chr]}\t{p[c_pos]}\t{p[c_ea]}\t{p[c_oa]}\t{eaf}\t{beta}\t{se}\t{pv}\t{nn}\t{palt}\n")
            n += 1
    try: os.remove(tmp.name)
    except OSError: pass
    if n > 0:
        os.replace(out + ".tmp", out)
    else:
        os.remove(out + ".tmp")
    return (ph, fmt, n, round(time.time() - t0, 1))


if __name__ == "__main__":
    os.makedirs(S + "/tmp", exist_ok=True)
    nproc = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    limit = int(sys.argv[2]) if len(sys.argv) > 2 else 0
    zips = sorted(z for z in (os.path.join(ZDIR, x) for x in os.listdir(ZDIR)) if z.endswith(".zip"))
    if limit: zips = zips[:limit]
    t0 = time.time()
    with Pool(nproc) as pool, open(S + "/logs/bbj_extract.tsv", "a") as lg:
        for i, r in enumerate(pool.imap_unordered(process, zips, chunksize=1)):
            lg.write("\t".join(map(str, r)) + "\n"); lg.flush()
            if i % 10 == 0: print(i + 1, r, round(time.time() - t0), flush=True)
    print("DONE", round(time.time() - t0), flush=True)