# -*- coding: utf-8 -*-
"""Step 3 novelty screen (Part 1: PubMed E-utilities) for every coloc_pos pair (SAP v1.0 §2 Step 3).

v2: one combined query per unique (symbol, cleaned disease term) + 3 threads with 0.35 s token-bucket pacing (<=3 req/s).
  q_all : (SYMBOL[tiab]) AND ("term"[tiab]) AND (
            "mendelian randomization"[tiab] OR "mendelian randomisation"[tiab] OR colocalization[tiab] OR colocalisation[tiab]
            OR "cis-pQTL"[tiab] OR "pQTL"[tiab] OR "protein quantitative trait"[tiab] OR "proteome-wide"[tiab]
            OR "genome-wide association"[tiab] OR GWAS[tiab] OR "genetic association"[tiab] OR "genetic variant"[tiab]
            OR polymorphism[tiab] )
Cache : coloc/novelty_pubmed_cache.json  (key = symbol||term)
Out   : coloc/novelty_pubmed.tsv
"""
import os, sys, json, time, urllib.parse, urllib.request, threading
from concurrent.futures import ThreadPoolExecutor
import pandas as pd

S = "/home/user/Doubao/chats/20879626088568834/warehouse/99_work/finngen_pqtl_scan"
CACHE = S + "/coloc/novelty_pubmed_cache_v2.json"
OUT = S + "/coloc/novelty_pubmed.tsv"
_lock = threading.Lock()
_last = [0.0]

def esearch(q, retmax=5):
    # token bucket: >=0.36 s between request starts globally
    with _lock:
        now = time.time()
        wait = _last[0] + 0.36 - now
        if wait > 0:
            time.sleep(wait)
        _last[0] = time.time()
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?" + urllib.parse.urlencode(
        {"db": "pubmed", "retmode": "json", "retmax": retmax, "term": q, "tool": "finngen_coloc_novelty"})
    for attempt in range(4):
        try:
            with urllib.request.urlopen(url, timeout=45) as r:
                d = json.load(r)
            es = d["esearchresult"]
            return int(es["count"]), es.get("idlist", [])
        except Exception as e:
            if attempt == 3:
                return -1, [str(e)[:60]]
            time.sleep(2 + attempt * 2)

def q_all(gene, term):
    return (f'({gene}[tiab]) AND ("{term}"[tiab]) AND ('
            f'"mendelian randomization"[tiab] OR "mendelian randomisation"[tiab] OR colocalization[tiab] OR colocalisation[tiab] '
            f'OR "cis-pQTL"[tiab] OR "pQTL"[tiab] OR "protein quantitative trait"[tiab] OR "proteome-wide"[tiab] '
            f'OR "genome-wide association"[tiab] OR GWAS[tiab] OR "genetic association"[tiab] OR "genetic variant"[tiab] '
            f'OR polymorphism[tiab])')

def main():
    df = pd.read_csv(S + "/coloc/hits_with_coloc.tsv", sep="\t")
    po = df[df["coloc_class"] == "coloc_pos"].copy()
    terms = pd.read_csv(S + "/coloc/novelty_terms.tsv", sep="\t").set_index("pheno")["term"].to_dict()
    terms["CURRENT_SMOKER"] = "smoking"; terms["EVER_SMOKER"] = "smoking"
    cache = json.load(open(CACHE)) if os.path.exists(CACHE) else {}
    recs = []
    for r in po.itertuples(index=False):
        term = str(terms.get(r.pheno, r.pheno)).strip()
        recs.append((r.oid, r.symbol, r.pheno, term, r.symbol + "||" + term))
    uniq = list(dict.fromkeys([x[4] for x in recs]))
    todo = [k for k in uniq if k not in cache]
    print("pairs", len(recs), "unique gene-term", len(uniq), "todo", len(todo), flush=True)
    t0 = time.time(); n_done = [0]
    def worker(key):
        gene, term = key.split("||", 1)
        q = q_all(gene, term)
        c, ids = esearch(q)
        cache[key] = {"term": term, "q": q, "n": c, "pmids": ids, "ts": time.strftime("%Y-%m-%d %H:%M:%S")}
        with _lock:
            n_done[0] += 1
            if n_done[0] % 50 == 0:
                json.dump(cache, open(CACHE, "w"))
                print(f"{n_done[0]}/{len(todo)} elapsed={time.time()-t0:.0f}s", flush=True)
    with ThreadPoolExecutor(max_workers=3) as ex:
        list(ex.map(worker, todo))
    json.dump(cache, open(CACHE, "w"))
    rows = []
    for oid, sym, ph, term, key in recs:
        c = cache.get(key, {})
        rows.append({"oid": oid, "symbol": sym, "pheno": ph, "term": term,
                     "pubmed_n": c.get("n"), "pubmed_pmids": ",".join(str(x) for x in c.get("pmids", [])[:5]),
                     "pubmed_query": c.get("q", "")})
    pd.DataFrame(rows).to_csv(OUT, sep="\t", index=False)
    print("saved", OUT, "elapsed", round(time.time() - t0), flush=True)

if __name__ == "__main__":
    main()