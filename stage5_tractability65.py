import os, sys, json, time, urllib.request
from pathlib import Path
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent / "lib"))
from panel_spec import DATA_DIR, OUT_DIR

OUT_DIR.mkdir(parents=True, exist_ok=True)
SNAP = DATA_DIR / "tractability65.tsv"
DEST = OUT_DIR / "stage5_tractability65.tsv"

if os.environ.get("HG_LIVE_API", "0") != "1" and SNAP.exists():
    d = pd.read_csv(SNAP, sep="\t")
    d.to_csv(DEST, sep="\t", index=False)
    print("Open Targets loaded from frozen snapshot:", len(d), "proteins;", int(d.n_drugs.gt(0).sum()), "with drug candidates;",
          int(d.strong_tractability.sum()), "strong tractability", flush=True)
    sys.exit(0)

URL = "https://api.platform.opentargets.org/api/v4/graphql"
SEARCH = 'query($s:String!){ search(queryString:$s, entityNames:["target"], page:{index:0,size:5}){ hits{ id entity name } } }'
TARGET = 'query($id:String!){ target(ensemblId:$id){ id approvedSymbol approvedName biotype tractability { modality label value } drugAndClinicalCandidates { count rows { maxClinicalStage drug { id name drugType maximumClinicalStage } } } } }'
STRONG_LABELS = {"High-Quality Ligand", "High-Quality Pocket", "Druggable Family", "Advanced Clinical", "Approved Drug"}


def q(query, variables=None):
    data = json.dumps({"query": query, "variables": variables or {}}).encode()
    req = urllib.request.Request(URL, data=data, headers={"Content-Type": "application/json", "User-Agent": "Mozilla/5.0"})
    for i in range(4):
        try:
            with urllib.request.urlopen(req, timeout=60) as r:
                return json.loads(r.read())
        except Exception:
            time.sleep(3)
    return None


def strong_flags(s):
    items = [x.strip() for x in str(s).split(";") if x.strip()]
    hit = [x for x in items if x.split(":", 1)[-1] in STRONG_LABELS]
    if not hit:
        return 0, ""
    modality = "SM/AB" if any(x.startswith(("SM:", "AB:")) for x in hit) else "other"
    return 1, modality


tb = pd.read_csv(OUT_DIR / "stage1_coloc_pair_table.tsv", sep="\t")[["oid", "symbol"]]
rows = []
for oid, sym in tb.itertuples(index=False):
    r = q(SEARCH, {"s": sym})
    hits = [h for h in r["data"]["search"]["hits"] if h["entity"] == "target"] if r and r.get("data") else []
    exact = [h for h in hits if h["name"].upper() == str(sym).upper()]
    pick = (exact or hits[:1])
    if not pick:
        rows.append(dict(oid=oid, symbol=sym, ensembl_id="", matched_symbol="", biotype="", n_drugs=0, max_stage="", n_tract_true=0, tract_detail=""))
        continue
    tid, mname = pick[0]["id"], pick[0]["name"]
    t = q(TARGET, {"id": tid})
    d = (t or {}).get("data", {}).get("target") or {}
    tr = d.get("tractability", [])
    true = [f"{x['modality']}:{x['label']}" for x in tr if x["value"]]
    dcc = d.get("drugAndClinicalCandidates", {}) or {}
    stages = sorted({str(x.get("maxClinicalStage")) for x in dcc.get("rows", []) if x.get("maxClinicalStage")})
    rows.append(dict(oid=oid, symbol=sym, ensembl_id=tid, matched_symbol=mname, biotype=d.get("biotype", ""),
                     n_drugs=dcc.get("count", 0), max_stage=",".join(stages), n_tract_true=len(true), tract_detail="; ".join(true)))
    time.sleep(0.35)

out = pd.DataFrame(rows)
flags = pd.DataFrame([strong_flags(x) for x in out.tract_detail], columns=["strong_tractability", "strong_modality"], index=out.index)
out = pd.concat([out, flags], axis=1)
out.to_csv(DEST, sep="\t", index=False)
print("Open Targets live:", len(out), "with drugs:", int(out.n_drugs.gt(0).sum()), "strong:", int(out.strong_tractability.sum()), flush=True)
