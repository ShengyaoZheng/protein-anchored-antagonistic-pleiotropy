# -*- coding: utf-8 -*-
"""cis-pQTL (UKB-PPP, 2,833 proteins) x 220 BBJ phenotypes : IVW fixed-effect MR scan.

Harmonisation by rsID (BBJ is hg19; UKB-PPP is hg38 -> position match impossible, rsID used).
  ea/oa equal      -> beta_out = +beta
  ea/oa swapped    -> beta_out = -beta
  else             -> SNP skipped (allele mismatch)
Palindromic instruments (A/T, C/G) are excluded (exposure file has only ImpMAF -> cannot orient safely).
Per protein x phenotype:
  w_i = beta_e^2 / se_o^2 ; ratio_i = beta_o / beta_e
  beta = sum(w*ratio)/sum(w) ; se = 1/sqrt(sum(w)) ; z = beta/se ; p = 2*Phi(-|z|)
  Q = sum(w*(ratio-beta)^2), df = k-1
Also: sign concordance (share of instruments sharing the pooled direction).
BH-FDR: per protein (220 phenotypes), per phenotype (proteins), global.

out: res/mr_scan.tsv.gz
"""
import os, sys, gzip, csv, math, glob
from collections import defaultdict
from multiprocessing import Pool
from scipy.stats import chi2, norm

S = "/home/user/Doubao/chats/20879626088568834/warehouse/99_work/bbj_pqtl_scan"

inst = list(csv.DictReader(open(S + "/inst/instruments.tsv"), delimiter="\t"))
for r in inst:
    r["beta"] = float(r["beta"]); r["se"] = float(r["se"]); r["pos"] = int(r["pos"])

# drop palindromic + F<10 (none expected) ; keep map rsid -> list of (protein) records
by_rs = defaultdict(list)
dropped_pal = 0
for r in inst:
    if r["palindromic"] == "1":
        dropped_pal += 1; continue
    by_rs[r["rsid"]].append(r)

props = sorted(set(r["oid"] + "|" + r["symbol"] for r in inst))
inst_by_prot = defaultdict(list)
for r in inst:
    if r["palindromic"] == "0":
        inst_by_prot[r["oid"] + "|" + r["symbol"]].append(r)


def one_pheno(pfile):
    ph = os.path.basename(pfile).split(".")[0]
    acc = defaultdict(list)   # prot -> [(beta_e, se_e, beta_o, se_o, rsid, eaf_o)]
    with gzip.open(pfile, "rt") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        ix = {h: i for i, h in enumerate(hdr)}
        for line in fh:
            p = line.rstrip("\n").split("\t")
            rs = p[ix["rsid"]]
            recs = by_rs.get(rs)
            if not recs: continue
            try:
                bo = float(p[ix["beta"]]); seo = float(p[ix["se"]]); eaf = float(p[ix["eaf"]])
            except ValueError:
                continue
            if not (math.isfinite(bo) and math.isfinite(seo)) or seo <= 0: continue   # BBJ SAIGE garbage rows (se=nan, beta~1e11)
            a1 = p[ix["ea"]].upper(); a2 = p[ix["oa"]].upper()
            for r in recs:
                ea, oa = r["ea"].upper(), r["oa"].upper()
                if a1 == ea and a2 == oa: bo_s = bo
                elif a1 == oa and a2 == ea: bo_s = -bo
                else: continue
                acc[r["oid"] + "|" + r["symbol"]].append((r["beta"], r["se"], bo_s, seo, rs, eaf, r["maf"]))
    out = []
    for prot in inst_by_prot:
        a = acc.get(prot)
        if not a: continue
        ws, ratios = [], []
        for be, see, bo, seo, rs, eaf, maf in a:
            w = (be ** 2) / (seo ** 2)
            ws.append(w); ratios.append(bo / be)
        sw = sum(ws)
        if sw <= 0: continue
        b = sum(w * r for w, r in zip(ws, ratios)) / sw
        se = sw ** -0.5
        z = b / se
        pv = math.erfc(abs(z) / math.sqrt(2))
        k = len(a)
        Q = sum(w * (r - b) ** 2 for w, r in zip(ws, ratios))
        Qp = float(chi2.sf(Q, k - 1)) if k > 1 else float("nan")
        same = sum(1 for r in ratios if (r > 0) == (b > 0))
        oid, sym = prot.split("|")
        out.append(dict(oid=oid, symbol=sym, pheno=ph, k=k, k_inst=len(inst_by_prot[prot]),
                        beta=round(b, 6), se=round(se, 6), p=pv, Q=round(Q, 3), Qdf=k - 1, Qp=Qp,
                        sign_conc=round(same / k, 3)))
    return out


def bh(pvals):
    """BH-FDR; NaN p-values are excluded from the family and get q=NaN."""
    ok = [i for i, p in enumerate(pvals) if p == p]
    n = len(ok)
    q = [float("nan")] * len(pvals)
    order = sorted(ok, key=lambda i: pvals[i])
    prev = 1.0
    for rank in range(n, 0, -1):
        i = order[rank - 1]
        v = pvals[i] * n / rank
        prev = min(prev, v)
        q[i] = min(1.0, prev)
    return q


if __name__ == "__main__":
    files = sorted(glob.glob(S + "/outcome/*.tsv.gz"))
    nproc = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    rows = []
    with Pool(nproc) as pool:
        for i, out in enumerate(pool.imap_unordered(one_pheno, files, chunksize=1)):
            rows.extend(out)
            if i % 10 == 0: print(i + 1, len(files), len(rows), flush=True)
    # FDR
    qs = bh([r["p"] for r in rows])
    for r, q in zip(rows, qs): r["q_glob"] = q
    byp = defaultdict(list)
    for i, r in enumerate(rows): byp[r["oid"]].append(i)
    for oid, idxs in byp.items():
        q = bh([rows[i]["p"] for i in idxs])
        for i, qq in zip(idxs, q): rows[i]["q_prot"] = qq
    byph = defaultdict(list)
    for i, r in enumerate(rows): byph[r["pheno"]].append(i)
    for ph, idxs in byph.items():
        q = bh([rows[i]["p"] for i in idxs])
        for i, qq in zip(idxs, q): rows[i]["q_pheno"] = qq
    cols = ["oid", "symbol", "pheno", "k", "k_inst", "beta", "se", "p", "Q", "Qdf", "Qp", "sign_conc", "q_prot", "q_pheno", "q_glob"]
    with gzip.open(S + "/res/mr_scan.tsv.gz", "wt") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in sorted(rows, key=lambda x: x["p"]):
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")
    print("total tests", len(rows), "proteins tested", len(byp), "phenos", len(byph), flush=True)
    print("q_glob<0.05:", sum(1 for r in rows if r["q_glob"] < 0.05),
          "q_prot<0.05:", sum(1 for r in rows if r["q_prot"] < 0.05),
          "q_pheno<0.05:", sum(1 for r in rows if r["q_pheno"] < 0.05), flush=True)