# -*- coding: utf-8 -*-
"""Step 3 novelty matching: GWAS Catalog (by rsID) + Open Targets (supplementary) against coloc_pos pairs.

Outputs
  coloc/novelty_gwas_pairs.tsv : oid,symbol,pheno,term,inst_rsid,top_rsid,gwas_n_match,gwas_matched_traits,gwas_locus_known,ot_match,ot_matched
Matching rule (term vs GWAS Catalog EFO trait name):
  - normalized equality
  - stopword-removed token subset (either direction), short side must have >=1 specific token
  - difflib ratio >= 0.85 on normalized strings (spelling variants; only for short terms)
"""
import os, re, json, difflib
import pandas as pd

S = "/home/user/Doubao/chats/20879626088568834/warehouse/99_work/finngen_pqtl_scan"
STOP = {"of", "the", "and", "or", "in", "to", "a", "an", "with", "without", "due", "other", "unspecified",
        "not", "elsewhere", "classified", "mode", "wide", "strict", "more", "less", "controls", "excluding",
        "including", "all", "for", "on", "by", "as", "at", "from", "measurement", "measurements", "levels",
        "level", "in", "among", "associated", "related"}
GENERIC = {"disease", "cancer", "death", "pain", "infection", "disorder", "syndrome", "neoplasm", "tumor",
           "medication", "medications", "treatment", "diagnosis", "illness", "condition"}


def norm_tokens(s):
    s = str(s).lower()
    s = re.sub(r"\([^)]*\)", " ", s)
    s = s.replace("–", "-").replace("—", "-")
    toks = re.findall(r"[a-z0-9]+", s)
    return [t for t in toks if t not in STOP and len(t) > 1]


def match(term, trait):
    """returns score 1.0/0.9/0.85/0 else 0"""
    if not isinstance(term, str) or not isinstance(trait, str) or not term.strip() or not trait.strip():
        return 0.0
    a = norm_tokens(term); b = norm_tokens(trait)
    if not a or not b:
        return 0.0
    if a == b:
        return 1.0
    sa, sb = set(a), set(b)
    short, long_ = (sa, sb) if len(sa) <= len(sb) else (sb, sa)
    if short <= long_:
        if len(short & GENERIC) and len(short) == 1:
            return 0.0
        return 0.9 if len(short) >= 2 or len(a) >= 1 else 0.0
    # spelling variant (single-token or equal-length)
    x = " ".join(a); y = " ".join(b)
    r = difflib.SequenceMatcher(None, x, y).ratio()
    if r >= 0.85 and min(len(a), len(b)) == 1:
        return 0.85
    return 0.0


def main():
    pairs = pd.read_csv(S + "/coloc/coloc_pos_pairs.tsv", sep="\t")
    terms = pd.read_csv(S + "/coloc/novelty_terms.tsv", sep="\t")
    tmap = terms.set_index("pheno")["term"].to_dict()
    tmap["CURRENT_SMOKER"] = "smoking"; tmap["EVER_SMOKER"] = "smoking"
    gwas = json.load(open(S + "/coloc/gwas_catalog_cache.json"))
    ot = json.load(open(S + "/coloc/ot_target_diseases.json"))

    out = []
    for r in pairs.itertuples(index=False):
        term = tmap.get(r.pheno, r.pheno)
        traits = {}
        for rs in [str(r.inst_rsid), str(r.top_rsid)]:
            c = gwas.get(rs, {})
            for t, v in (c.get("traits") or {}).items():
                if t not in traits or (v[0] is not None and (traits[t][0] is None or v[0] < traits[t][0])):
                    traits[t] = v
        hits = []
        for t, v in traits.items():
            sc = match(term, t)
            if sc > 0:
                hits.append((t, v[0], v[1], sc))
        hits.sort(key=lambda x: (x[1] is None, x[1]))
        ot_hits = []
        for dn, dsc in (ot.get(r.symbol, {}).get("diseases") or []):
            sc = match(term, dn)
            if sc > 0:
                ot_hits.append((dn, dsc, sc))
        ot_hits.sort(key=lambda x: -x[1])
        out.append({"oid": r.oid, "symbol": r.symbol, "pheno": r.pheno, "term": term,
                    "inst_rsid": r.inst_rsid, "top_rsid": r.top_rsid,
                    "gwas_n_traits_checked": len(traits), "gwas_n_match": len(hits),
                    "gwas_matched_traits": "; ".join("%s [p=%s;ppm=%s;sc=%.2f]" % (h[0], h[1], h[2], h[3]) for h in hits[:6]),
                    "gwas_locus_known": int(len(hits) > 0),
                    "ot_n_match": len(ot_hits),
                    "ot_matched": "; ".join("%s [score=%.3f;sc=%.2f]" % (h[0], h[1], h[2]) for h in ot_hits[:4])})
    df = pd.DataFrame(out)
    df.to_csv(S + "/coloc/novelty_gwas_pairs.tsv", sep="\t", index=False)
    print("pairs", len(df), "gwas_locus_known", int(df.gwas_locus_known.sum()), "ot_n_match>0", int((df.ot_n_match > 0).sum()))
    print(df[df.gwas_locus_known == 1].head(15)[["symbol", "pheno", "term", "gwas_n_match", "gwas_matched_traits"]].to_string())


if __name__ == "__main__":
    main()