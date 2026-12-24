# -*- coding: utf-8 -*-
"""Step 3 novelty screen (Part 2: Open Targets Platform GraphQL) for coloc_pos proteins.

For each unique protein symbol among coloc_pos pairs (n=387):
  search(queryString=symbol, entityNames=["target"]) -> ensemblId
  target(ensemblId).associatedDiseases(page index 0..1, size 500) -> disease name + score
Output: coloc/ot_target_diseases.json  {symbol: {ensembl, count, diseases:[[name, score], ...]}}
"""
import os, json, time, urllib.request
from concurrent.futures import ThreadPoolExecutor
import pandas as pd

S = "/home/user/Doubao/chats/20879626088568834/warehouse/99_work/finngen_pqtl_scan"
OUT = S + "/coloc/ot_target_diseases.json"

def gql(q):
    req = urllib.request.Request("https://api.platform.opentargets.org/api/v4/graphql",
                                 data=json.dumps({"query": q}).encode(),
                                 headers={"Content-Type": "application/json"})
    for attempt in range(3):
        try:
            with urllib.request.urlopen(req, timeout=45) as r:
                return json.load(r)
        except Exception as e:
            if attempt == 2:
                return {"error": str(e)[:100]}
            time.sleep(2)

def do_symbol(sym):
    q = '{ search(queryString:"%s", entityNames:["target"], page:{index:0,size:3}) { hits { id name entity } } }' % sym
    d = gql(q)
    try:
        hits = d["data"]["search"]["hits"]
        hits = [h for h in hits if h["name"].upper() == sym.upper()]
        tid = hits[0]["id"] if hits else (d["data"]["search"]["hits"][0]["id"] if d["data"]["search"]["hits"] else None)
    except Exception:
        tid = None
    if not tid:
        return sym, {"ensembl": None, "count": 0, "diseases": []}
    dis = []; cnt = None
    for page in range(3):
        q2 = ('{ target(ensemblId:"%s") { associatedDiseases(page:{index:%d,size:500}) { count rows { disease { name } score } } } }'
              % (tid, page))
        d2 = gql(q2)
        try:
            ad = d2["data"]["target"]["associatedDiseases"]
        except Exception:
            break
        cnt = ad["count"]
        rows = ad["rows"]
        dis += [[r["disease"]["name"], round(r["score"], 4)] for r in rows]
        if len(dis) >= min(cnt, 1500) or not rows:
            break
    return sym, {"ensembl": tid, "count": cnt, "diseases": dis}

if __name__ == "__main__":
    df = pd.read_csv(S + "/coloc/hits_with_coloc.tsv", sep="\t")
    po = df[df["coloc_class"] == "coloc_pos"]
    syms = sorted(po["symbol"].dropna().unique())
    res = json.load(open(OUT)) if os.path.exists(OUT) else {}
    todo = [s for s in syms if s not in res]
    print("symbols", len(syms), "todo", len(todo), flush=True)
    t0 = time.time(); done = 0
    def work(s):
        return do_symbol(s)
    with ThreadPoolExecutor(max_workers=4) as ex:
        for sym, v in ex.map(work, todo):
            res[sym] = v; done += 1
            if done % 25 == 0:
                json.dump(res, open(OUT, "w"))
                print(f"{done}/{len(todo)} elapsed={time.time()-t0:.0f}s", flush=True)
    json.dump(res, open(OUT, "w"))
    print("saved", OUT, flush=True)