# -*- coding: utf-8 -*-
"""Step 3 novelty screen refinement: broadened PubMed re-screen of strict-zero pairs.

Strict screen (novelty_pubmed.tsv) used exact quoted phrase + 11 genetic terms -> 1,073/1,296 pairs 0 hits.
Here every unique (symbol, term) with strict count == 0 gets:
  q_broad : (SYMBOL[tiab]) AND ("term"[tiab]) AND (generic genetics vocabulary)
  q_loose : if broad == 0 -> (SYMBOL[tiab]) AND ("term"[tiab])  (no genetics words; titles fetched for manual triage)
Outputs:
  coloc/novelty_pubmed_broad.tsv   one row per unique (symbol, term)
  coloc/novelty_pubmed_broad_cache.json
  coloc/novelty_loose_titles.tsv   pmid <-> title for loose hits
"""
import os, re, json, time, urllib.parse, urllib.request, threading
from concurrent.futures import ThreadPoolExecutor
import pandas as pd

S = "/home/user/Doubao/chats/20879626088568834/warehouse/99_work/finngen_pqtl_scan"
CACHE = S + "/coloc/novelty_pubmed_broad_cache.json"
OUT = S + "/coloc/novelty_pubmed_broad.tsv"
TITLES = S + "/coloc/novelty_loose_titles.tsv"

GENES = ('("genetic"[tiab] OR "genetics"[tiab] OR "genome-wide"[tiab] OR GWAS[tiab] OR mendelian[tiab] OR pQTL[tiab] '
         'OR "quantitative trait loci"[tiab] OR "quantitative trait locus"[tiab] OR variant[tiab] OR variants[tiab] '
         'OR polymorphism[tiab] OR polymorphic[tiab] OR allele[tiab] OR alleles[tiab] OR SNP[tiab] OR SNPs[tiab] '
         'OR heritability[tiab] OR locus[tiab] OR loci[tiab] OR causal[tiab] OR "genetic correlation"[tiab] '
         'OR "polygenic"[tiab] OR "locus"[tiab])')

_lock = threading.Lock()
_last = [0.0]


def _tick():
    with _lock:
        now = time.time()
        wait = _last[0] + 0.36 - now
        if wait > 0:
            time.sleep(wait)
        _last[0] = time.time()


def eutil(endpoint, params, retmax=5):
    _tick()
    params = dict(params)
    params.setdefault("tool", "finngen_coloc_novelty")
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/%s?%s" % (endpoint, urllib.parse.urlencode(params))
    for attempt in range(4):
        try:
            with urllib.request.urlopen(url, timeout=45) as r:
                return json.load(r)
        except Exception as e:
            if attempt == 3:
                return {"_error": str(e)[:80]}
            time.sleep(2 + attempt * 2)


def esearch(q, retmax=5):
    d = eutil("esearch.fcgi", {"db": "pubmed", "retmode": "json", "retmax": retmax, "term": q})
    if "_error" in d:
        return -1, []
    es = d.get("esearchresult", {})
    return int(es.get("count", -1)), es.get("idlist", [])


def sanitize(term):
    t = str(term).replace('"', " ").replace("[", " ").replace("]", " ").replace(":", " ")
    t = re.sub(r"\s+", " ", t).strip()
    return t


def q_broad(gene, term):
    return f'({gene}[tiab]) AND ("{term}"[tiab]) AND {GENES}'


def q_loose(gene, term):
    return f'({gene}[tiab]) AND ("{term}"[tiab])'


def main():
    n = pd.read_csv(S + "/coloc/novelty_pubmed.tsv", sep="\t")
    z = n[n["pubmed_n"] == 0][["symbol", "term"]].drop_duplicates()
    keys = [(r.symbol, sanitize(r.term)) for r in z.itertuples(index=False)]
    keys = list(dict.fromkeys(keys))
    cache = json.load(open(CACHE)) if os.path.exists(CACHE) else {}
    todo = [k for k in keys if (k[0] + "||" + k[1]) not in cache]
    print("unique strict-zero keys", len(keys), "todo", len(todo), flush=True)

    t0 = time.time()
    done = [0]

    def worker(k):
        gene, term = k
        key = gene + "||" + term
        qb = q_broad(gene, term)
        cb, idsb = esearch(qb, retmax=5)
        rec = {"gene": gene, "term": term, "q_broad": qb, "n_broad": cb, "pmids_broad": idsb}
        if cb == 0:
            ql = q_loose(gene, term)
            cl, idsl = esearch(ql, retmax=20)
            rec.update({"q_loose": ql, "n_loose": cl, "pmids_loose": idsl})
        else:
            rec.update({"q_loose": "", "n_loose": None, "pmids_loose": []})
        rec["ts"] = time.strftime("%Y-%m-%d %H:%M:%S")
        with _lock:
            cache[key] = rec
            done[0] += 1
            if done[0] % 50 == 0:
                json.dump(dict(cache), open(CACHE, "w"))
                print(f"{done[0]}/{len(todo)} elapsed={time.time()-t0:.0f}s", flush=True)

    with ThreadPoolExecutor(max_workers=3) as ex:
        list(ex.map(worker, todo))
    json.dump(dict(cache), open(CACHE, "w"))

    rows = []
    pmids = set()
    for gene, term in keys:
        rec = cache.get(gene + "||" + term, {})
        rows.append({"symbol": gene, "term": term,
                     "n_broad": rec.get("n_broad"), "pmids_broad": ",".join(str(x) for x in rec.get("pmids_broad", [])[:5]),
                     "n_loose": rec.get("n_loose"), "pmids_loose": ",".join(str(x) for x in rec.get("pmids_loose", [])[:20]),
                     "q_broad": rec.get("q_broad", ""), "q_loose": rec.get("q_loose", "")})
        if (rec.get("n_broad") == 0) and rec.get("n_loose", 0) and rec.get("n_loose", 0) > 0:
            pmids.update(str(x) for x in rec.get("pmids_loose", []))
    pd.DataFrame(rows).to_csv(OUT, sep="\t", index=False)
    print("saved", OUT, "n rows", len(rows), "loose pmids", len(pmids), "elapsed", round(time.time() - t0), flush=True)

    # fetch titles for loose-hit PMIDs in batches of 150
    pmids = sorted(pmids)
    trow = []
    for i in range(0, len(pmids), 150):
        batch = pmids[i:i + 150]
        d = eutil("esummary.fcgi", {"db": "pubmed", "retmode": "json", "id": ",".join(batch)})
        res = d.get("result", {})
        for p in batch:
            r = res.get(p, {})
            trow.append({"pmid": p, "pubdate": r.get("pubdate", ""), "title": r.get("title", ""),
                         "journal": r.get("source", ""), "first_author": (r.get("authors") or [{}])[0].get("name", "") if r.get("authors") else ""})
        if i % 1500 == 0:
            print("titles", i, "/", len(pmids), flush=True)
    pd.DataFrame(trow).to_csv(TITLES, sep="\t", index=False)
    print("saved", TITLES, len(trow), "elapsed", round(time.time() - t0), flush=True)


if __name__ == "__main__":
    main()