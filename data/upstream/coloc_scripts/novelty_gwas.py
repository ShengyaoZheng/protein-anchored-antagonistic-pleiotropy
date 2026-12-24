# -*- coding: utf-8 -*-
"""Step 3 novelty screen Part 3: GWAS Catalog v2 by rsID (lead instrument rsID + coloc top SNP rsID).

API: https://www.ebi.ac.uk/gwas/rest/api/v2/associations?rs_id=<rs>&page=<p>&size=100
  response._embedded.associations[*] : efo_traits[{efo_id,efo_trait}], reported_trait[], p_value,
                                       pubmed_id, accession_id, mapped_genes[], locations[]
Cache: coloc/gwas_catalog_cache.json  {rsid: {n_total, status, traits:{efo_trait:[min_p, pmid]}, pmids:[...], genes:[...]}}
Out  : coloc/gwas_catalog_by_rsid.tsv
"""
import os, sys, json, time, urllib.parse, urllib.request, threading
from concurrent.futures import ThreadPoolExecutor
import pandas as pd

S = "/home/user/Doubao/chats/20879626088568834/warehouse/99_work/finngen_pqtl_scan"
CACHE = S + "/coloc/gwas_catalog_cache.json"
OUT = S + "/coloc/gwas_catalog_by_rsid.tsv"
BASE = "https://www.ebi.ac.uk/gwas/rest/api/v2/associations"
_lock = threading.Lock()
_last = [0.0]


def _pace():
    with _lock:
        now = time.time()
        wait = _last[0] + 0.25 - now
        if wait > 0:
            time.sleep(wait)
        _last[0] = time.time()


def fetch(rsid, page, size=100, tries=5):
    _pace()
    url = BASE + "?" + urllib.parse.urlencode({"rs_id": rsid, "page": page, "size": size})
    for i in range(tries):
        try:
            req = urllib.request.Request(url, headers={"Accept": "application/json",
                                                       "User-Agent": "finngen-coloc-novelty/1.0"})
            with urllib.request.urlopen(req, timeout=180) as r:
                return json.load(r)
        except Exception as e:
            if i == tries - 1:
                return {"_error": "%s: %s" % (type(e).__name__, str(e)[:80])}
            time.sleep(3 + 3 * i)


def do_rsid(rsid):
    traits = {}
    pmids = set(); genes = set(); n_total = None; status = "ok"; pages = 0
    for p in range(15):  # cap at 1,500 associations per rsID
        d = fetch(rsid, p)
        if "_error" in d:
            status = "failed" if p == 0 else "partial"
            break
        pg = d.get("page", {})
        n_total = pg.get("totalElements", n_total)
        ass = d.get("_embedded", {}).get("associations", [])
        pages += 1
        for a in ass:
            pv = a.get("p_value")
            pm = a.get("pubmed_id")
            for ef in (a.get("efo_traits") or []):
                t = ef.get("efo_trait")
                if not t:
                    continue
                cur = traits.get(t)
                if cur is None or (pv is not None and (cur[0] is None or pv < cur[0])):
                    traits[t] = [pv, pm]
            if pm:
                pmids.add(str(pm))
            for g in (a.get("mapped_genes") or []):
                if g:
                    genes.add(g)
        if n_total is not None and (p + 1) * 100 >= n_total:
            break
        if not ass:
            break
    return rsid, {"n_total": n_total, "status": status, "pages_fetched": pages,
                  "traits": {k: [v[0], v[1]] for k, v in list(traits.items())[:400]},
                  "n_traits": len(traits), "pmids": sorted(pmids)[:200], "genes": sorted(genes)[:20],
                  "ts": time.strftime("%Y-%m-%d %H:%M:%S")}


def main():
    df = pd.read_csv(S + "/coloc/hits_with_coloc.tsv", sep="\t")
    po = df[df["coloc_class"] == "coloc_pos"]
    rs = set(po["inst_rsid"].dropna().astype(str)) | set(po["top_rsid"].dropna().astype(str))
    rs = sorted(x for x in rs if x.startswith("rs"))
    cache = json.load(open(CACHE)) if os.path.exists(CACHE) else {}
    todo = [r for r in rs if cache.get(r, {}).get("status") != "ok"]
    print("unique rsIDs", len(rs), "cached ok", len(rs) - len(todo), "todo", len(todo), flush=True)
    t0 = time.time(); done = [0]

    def worker(r):
        rid, rec = do_rsid(r)
        with _lock:
            if rec["status"] == "ok" or cache.get(rid, {}).get("status") != "ok":
                cache[rid] = rec
            done[0] += 1
            if done[0] % 20 == 0:
                json.dump(dict(cache), open(CACHE, "w"))
                print(f"{done[0]}/{len(todo)} elapsed={time.time()-t0:.0f}s last={rid} n={rec.get('n_total')} {rec.get('status')}", flush=True)

    with ThreadPoolExecutor(max_workers=4) as ex:
        list(ex.map(worker, todo))
    json.dump(dict(cache), open(CACHE, "w"))
    rows = []
    for r in rs:
        c = cache.get(r, {})
        tr = c.get("traits", {})
        top = sorted(tr.items(), key=lambda kv: (kv[1][0] if kv[1][0] is not None else 1))[:15]
        rows.append({"rsid": r, "status": c.get("status"), "n_total": c.get("n_total"), "n_traits": c.get("n_traits"),
                     "n_pages": c.get("pages_fetched"),
                     "top_traits": "; ".join("%s(p=%s)" % (k, v[0]) for k, v in top),
                     "n_pmids": len(c.get("pmids", [])), "genes": ",".join(c.get("genes", [])[:8])})
    pd.DataFrame(rows).to_csv(OUT, sep="\t", index=False)
    print("saved", OUT, "elapsed", round(time.time() - t0), flush=True)


if __name__ == "__main__":
    main()