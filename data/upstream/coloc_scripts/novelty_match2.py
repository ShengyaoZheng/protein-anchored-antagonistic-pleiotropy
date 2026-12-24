# -*- coding: utf-8 -*-
"""GWAS Catalog matching v2: relaxed core-token matching with numeric-conflict guard + small synonym expansion.
Output: coloc/novelty_gwas_pairs_v2.tsv
"""
import os, re, json, difflib
import pandas as pd

S = "/home/user/Doubao/chats/20879626088568834/warehouse/99_work/finngen_pqtl_scan"
STOP = {"of", "the", "and", "or", "in", "to", "a", "an", "with", "without", "due", "other", "unspecified",
        "not", "elsewhere", "classified", "mode", "wide", "strict", "more", "less", "controls", "excluding",
        "including", "all", "for", "on", "by", "as", "at", "from", "measurement", "measurements", "levels",
        "level", "among", "associated", "related", "event", "events", "major", "hard", "use", "used", "drugs",
        "status", "post", "disease", "diseases", "disorder", "disorders", "syndrome", "syndromes", "condition",
        "conditions", "unspecified", "other", "other/unspecified"}
GENERIC = {"disease", "diseases", "disorder", "disorders", "syndrome", "cancer", "death", "pain", "infection",
           "neoplasm", "tumor", "medication", "treatment", "diagnosis", "illness", "condition", "type", "types",
           "primary", "secondary", "benign", "malignant", "acute", "chronic", "family", "risk", "score"}


def toks(s):
    s = str(s).lower()
    s = re.sub(r"\([^)]*\)", " ", s)
    s = s.replace("–", "-").replace("—", "-")
    t = re.findall(r"[a-z0-9]+", s)
    return [x for x in t if x not in STOP and len(x) > 1]


def match2(term, trait):
    a = set(toks(term)); b = set(toks(trait))
    if not a or not b:
        return 0.0
    if a == b:
        return 1.0
    # small synonym expansion on the FinnGen term side
    a2 = set(a)
    if "statin" in a:
        a2 |= {"hmg", "reductase", "inhibitor"}
    if "antihypertensive" in a:
        a2 |= {"antihypertensive"}
    if "hypertension" in a:
        a2 |= {"hypertensive"}
    if "coronary" in a:
        a2 |= {"coronary"}
    if "alzheimer" in a:
        a2 |= {"alzheimer"}
    # numeric conflict guard (type 1 vs type 2, etc.)
    na = {x for x in a2 if x.isdigit()}; nb = {x for x in b if x.isdigit()}
    if na and nb and na != nb:
        # allow if both number sets overlap
        if not (na & nb):
            return 0.0
    inter = a2 & b
    if inter:
        spec = {x for x in inter if x not in GENERIC and len(x) >= 4}
        if spec:
            return 0.7
        return 0.5
    # subtle variants (hypertension vs hypertensive etc.)
    xa = " ".join(sorted(a)); xb = " ".join(sorted(b))
    if min(len(a), len(b)) == 1 and difflib.SequenceMatcher(None, xa, xb).ratio() >= 0.85:
        return 0.6
    return 0.0


def main():
    pairs = pd.read_csv(S + "/coloc/coloc_pos_pairs.tsv", sep="\t")
    terms = pd.read_csv(S + "/coloc/novelty_terms.tsv", sep="\t").set_index("pheno")["term"].to_dict()
    terms["CURRENT_SMOKER"] = "smoking"; terms["EVER_SMOKER"] = "smoking"
    gwas = json.load(open(S + "/coloc/gwas_catalog_cache.json"))
    out = []
    for r in pairs.itertuples(index=False):
        term = terms.get(r.pheno, r.pheno)
        traits = {}
        for rs in [str(r.inst_rsid), str(r.top_rsid)]:
            for t, v in (gwas.get(rs, {}).get("traits") or {}).items():
                if t not in traits or (v[0] is not None and (traits[t][0] is None or v[0] < traits[t][0])):
                    traits[t] = v
        hits = []
        for t, v in traits.items():
            sc = match2(term, t)
            if sc > 0:
                hits.append((t, v[0], sc))
        hits.sort(key=lambda x: (x[1] is None, x[1]))
        out.append({"oid": r.oid, "symbol": r.symbol, "pheno": r.pheno, "term": term,
                    "inst_rsid": r.inst_rsid, "top_rsid": r.top_rsid,
                    "gwas_n_traits_checked": len(traits), "gwas_n_match_v2": len(hits),
                    "gwas_matched_traits_v2": "; ".join("%s [p=%s;sc=%.1f]" % (h[0], h[1], h[2]) for h in hits[:6]),
                    "gwas_locus_known_v2": int(len(hits) > 0)})
    df = pd.DataFrame(out)
    df.to_csv(S + "/coloc/novelty_gwas_pairs_v2.tsv", sep="\t", index=False)
    print("pairs", len(df), "gwas_locus_known_v2", int(df.gwas_locus_known_v2.sum()))
    print(df[df.gwas_locus_known_v2 == 1].head(12)[["symbol", "pheno", "term", "gwas_matched_traits_v2"]].to_string()[:2500])


if __name__ == "__main__":
    main()