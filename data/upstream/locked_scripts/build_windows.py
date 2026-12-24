# -*- coding: utf-8 -*-
"""Build TSS +/-500kb cis windows (GRCh38) for the 2,931 UKB-PPP Olink proteins.

Outputs: windows.tsv  (oid, symbol, chrom, tss, strand, lo, hi, file, coord_src)
Notes
- symbols come from deCODE file names: GBR_UKB_OLINK2_<OID>_<SYMBOL>_...
- coords: GRCh38_genes.tsv primary; renamed symbols via Ensembl REST alias lookup;
  old symbols present only in GRCh37_genes.tsv lifted hg19->hg38 via Ensembl REST
  map/human/GRCh37 ; chrX/Y & unresolved dropped (logged).
"""
import csv, os, json, time, urllib.request, urllib.parse

DEC = "/home/user/Doubao/chats/20879626088568834/warehouse/01_gwas/pqtl/decode/final_olink_ukb_bi"
REF = "/home/user/Doubao/chats/20879626088568834/warehouse/00_reference/annotation"
OUT = "/home/user/Doubao/chats/20879626088568834/warehouse/99_work/bbj_pqtl_scan"
WIN = 500_000

ALIAS = {"SKIV2L": "SKIC2", "ARNTL": "BMAL1", "FAM172A": "ARB2A", "SLC9A3R1": "NHERF1", "GBA": "GBA1",
         "SLC9A3R2": "NHERF2", "NTproBNP": "NPPB", "TDGF1": "CFC1", "CENPJ": "CEP120", "HLA": "HLA-A",
         "GPR15L": "GPR15LG", "BAP18": "KANSL1-AS1"}


def load_genes(path):
    g = {}
    with open(path) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        ix = {h: i for i, h in enumerate(hdr)}
        for line in fh:
            p = line.rstrip("\n").split("\t")
            g.setdefault(p[ix["symbol"]], []).append(
                (p[ix["chr"]].replace("chr", ""), int(p[ix["start"]]), int(p[ix["end"]]), p[ix["strand"]], p[ix["biotype"]]))
    return g


def rest(url, tries=3):
    for i in range(tries):
        try:
            r = urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "cis-window-builder"}), timeout=20)
            return json.loads(r.read())
        except Exception as e:
            time.sleep(1.2)
    return None


def ens_lookup(sym):
    d = rest("https://rest.ensembl.org/lookup/symbol/homo_sapiens/" + urllib.parse.quote(sym) + "?content-type=application/json")
    if d and str(d.get("seq_region_name", "")).replace("chr", "").isdigit():
        return (str(d["seq_region_name"]), int(d["start"]), int(d["end"]), "+" if d["strand"] == 1 else "-", d.get("biotype", ""))
    return None


def ens_map37(chrom, pos):
    d = rest(f"https://rest.ensembl.org/map/human/GRCh37/{chrom}:{pos}..{pos}:1/GRCh38?content-type=application/json")
    if d and d.get("mappings"):
        m = d["mappings"][0]["mapped"]
        return (m["seq_region_name"], int(m["start"]), m["strand"])
    return None


g38 = load_genes(REF + "/GRCh38_genes.tsv")
g37 = load_genes(REF + "/GRCh37_genes.tsv")

rows, dropped, cache = [], [], {}
seen_oid = set()
for f in sorted(os.listdir(DEC)):
    if not f.endswith(".txt.gz"):
        continue
    parts = f.split("_")
    oid, sym = parts[3], parts[4]
    assert oid not in seen_oid
    seen_oid.add(oid)
    src, cand = None, None
    if sym in g38:
        cand = g38[sym]; src = "GRCh38_genes"
    elif sym in ALIAS and ALIAS[sym] in cache:
        cand = cache[ALIAS[sym]]; src = "alias:" + ALIAS[sym]
    elif sym in ALIAS:
        c = ens_lookup(ALIAS[sym]); cache[ALIAS[sym]] = [c] if c else None
        if c: cand = [c]; src = "alias:" + ALIAS[sym]
    if not cand and sym in g37:
        c37 = sorted(g37[sym], key=lambda x: 0 if x[4] == "protein_coding" else 1)[0]
        ch = c37[0]
        if len(ch) <= 2 and ch not in ("X", "Y"):
            tss37 = c37[1] if c37[3] == "+" else c37[2]
            mp = ens_map37(ch, tss37)
            if mp:
                cand = [(mp[0], mp[1], mp[1], c37[3], c37[4])]; src = "lift37"
    if not cand:
        dropped.append((oid, sym, f, "no_coords")); continue
    cand = sorted(cand, key=lambda x: 0 if x[4] == "protein_coding" else 1)
    chrom, start, end, strand, biotype = cand[0]
    chrom = str(chrom).replace("chr", "")
    if chrom in ("X", "Y", "MT", "M"):
        dropped.append((oid, sym, f, "sex_or_mito_chr:" + chrom)); continue
    if not chrom.isdigit():
        dropped.append((oid, sym, f, "non_canonical_chr:" + chrom)); continue
    tss = start if strand == "+" else end
    rows.append(dict(oid=oid, symbol=sym, chrom="chr" + chrom, tss=tss, strand=strand,
                     lo=max(1, tss - WIN), hi=tss + WIN, file=f, coord_src=src))

with open(OUT + "/windows.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=["oid", "symbol", "chrom", "tss", "strand", "lo", "hi", "file", "coord_src"], delimiter="\t")
    w.writeheader(); w.writerows(rows)
with open(OUT + "/logs/windows_dropped.tsv", "w") as fh:
    fh.write("oid\tsymbol\tfile\treason\n")
    for r in dropped: fh.write("\t".join(r) + "\n")

from collections import Counter
print("total files:", len(seen_oid), "kept:", len(rows), "dropped:", len(dropped))
print("coord_src:", Counter(r["coord_src"].split(":")[0] for r in rows))
print("drop:", Counter(d[3].split(":")[0] for d in dropped))
print("dropped symbols:", [d[1] for d in dropped if d[3] == "no_coords"])