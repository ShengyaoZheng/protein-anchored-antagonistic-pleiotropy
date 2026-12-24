# -*- coding: utf-8 -*-
"""Build cis instruments for all UKB-PPP proteins (same filter as prior FinnGen PheWAS rounds).

Filter: P<5e-8, biallelic SNV, rsID present, ImpMAF>=0.01, SE>0
Clumping: position cluster 1 Mb, lead = min P
Output: inst/instruments.tsv  (oid, symbol, chrom, pos, rsid, ea, oa, beta, se, p, maf, n, F, palindromic)
        logs/instruments_summary.tsv (oid, symbol, nrow, nsig, nlead, minp)
"""
import csv, os, glob

BASE = "/home/user/Doubao/chats/20879626088568834/warehouse/99_work/bbj_pqtl_scan"
P_THRESH = 5e-8
CLUSTER = 1_000_000
MAF_MIN = 0.01

win = list(csv.DictReader(open(BASE + "/windows.tsv"), delimiter="\t"))
out_rows, stats = [], []
for w in win:
    oid, sym = w["oid"], w["symbol"]
    f = f"{BASE}/cis/{oid}_{sym}.tsv"
    if not os.path.exists(f):
        stats.append((oid, sym, "MISSING_CIS", 0, 0, 0, "")); continue
    sig, nrow, minp = [], 0, 1.0
    with open(f) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        ix = {h: i for i, h in enumerate(hdr)}
        for line in fh:
            p = line.rstrip("\n").split("\t")
            nrow += 1
            if len(p) < 12: continue
            try:
                pv = float(p[ix["Pval"]]); beta = float(p[ix["Beta"]]); se = float(p[ix["SE"]])
                maf = float(p[ix["ImpMAF"]]); pos = int(p[ix["Pos"]])
            except ValueError:
                continue
            if pv < minp: minp = pv
            if pv >= P_THRESH: continue
            ea, oa = p[ix["effectAllele"]].strip(), p[ix["otherAllele"]].strip()
            rs_all = p[ix["rsids"]].strip()
            rs_list = [x for x in rs_all.split(",") if x.startswith("rs")]
            if not rs_list: continue
            if len(ea) != 1 or len(oa) != 1 or ea == oa: continue
            if maf < MAF_MIN: continue
            if se <= 0: continue
            rs = rs_list[0]
            dup_rs = (len(rs_list) > 1)
            sig.append(dict(sym=sym, chrom=p[ix["Chrom"]], pos=pos, rsid=rs, ea=ea, oa=oa,
                            beta=beta, se=se, p=pv, maf=maf,
                            n=float(p[ix["N"]]) if p[ix["N"]] not in (".", "") else float("nan")))
    sig.sort(key=lambda x: x["pos"])
    clusters = []
    for s in sig:
        if clusters and s["pos"] - clusters[-1][-1]["pos"] < CLUSTER: clusters[-1].append(s)
        else: clusters.append([s])
    leads = [min(c, key=lambda x: x["p"]) for c in clusters]
    for s in leads:
        F = (s["beta"] / s["se"]) ** 2
        pal = (s["ea"] + s["oa"]).upper() in ("AT", "TA", "CG", "GC")
        out_rows.append(dict(oid=oid, symbol=sym, chrom=s["chrom"].replace("chr", ""), pos=s["pos"], rsid=s["rsid"],
                             ea=s["ea"], oa=s["oa"], beta=s["beta"], se=s["se"], p=s["p"], maf=s["maf"], n=s["n"],
                             F=round(F, 1), palindromic=int(pal)))
    stats.append((oid, sym, "ok", nrow, len(sig), len(leads), f"{minp:.3g}"))

with open(BASE + "/inst/instruments.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=["oid", "symbol", "chrom", "pos", "rsid", "ea", "oa", "beta", "se", "p", "maf", "n", "F", "palindromic"], delimiter="\t")
    w.writeheader(); w.writerows(out_rows)
with open(BASE + "/logs/instruments_summary.tsv", "w") as fh:
    fh.write("oid\tsymbol\tstatus\tnrow\tnsig\tnlead\tminp\n")
    for s in stats: fh.write("\t".join(map(str, s)) + "\n")

from collections import Counter
ok = [s for s in stats if s[2] == "ok"]
print("proteins:", len(stats), "ok:", len(ok), "missing:", sum(1 for s in stats if s[2] != "ok"))
print("proteins with >=1 lead:", sum(1 for s in ok if s[5] > 0), " with 0 lead:", sum(1 for s in ok if s[5] == 0))
print("leads total:", len(out_rows), "unique rsid:", len(set(r["rsid"] for r in out_rows)))
print("leads per protein:", Counter(s[5] for s in ok).most_common(12))
print("palindromic leads:", sum(r["palindromic"] for r in out_rows), " F<10:", sum(1 for r in out_rows if r["F"] < 10))
print("max leads protein:", sorted([(s[5], s[1]) for s in ok])[-5:])