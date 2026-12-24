# -*- coding: utf-8 -*-
"""Build long-format coloc/novelty_log.tsv (Amendment 1 §A1.2 fields).
Columns: oid, symbol, pheno, database, query, query_date, n_hits, hit_type, pmids, manual_conclusion, note
"""
import json
import pandas as pd

S = "/home/user/Doubao/chats/20879626088568834/warehouse/99_work/finngen_pqtl_scan"
DATE = "2026-12-22"


def main():
    nf = pd.read_csv(S + "/coloc/novelty_final.tsv", sep="\t")
    gw = pd.read_csv(S + "/coloc/novelty_gwas_pairs_v2.tsv", sep="\t")
    tri = pd.read_csv(S + "/coloc/novelty_triage.tsv", sep="\t")
    tri["key"] = tri["symbol"].astype(str) + "||" + tri["term"].astype(str)
    trid = tri.set_index("key")[["verdict", "note"]].to_dict("index")
    rows = []
    for r in nf.itertuples(index=False):
        term = r.term if isinstance(r.term, str) and r.term.strip() else r.pheno
        key = "%s||%s" % (r.symbol, term)
        concl = r.novelty_class
        if r.novelty_class == "known":
            concl = "known"
        elif r.novelty_class == "uncertain":
            concl = "uncertain"
        else:
            # manual triage overrides
            if key in trid:
                v = trid[key]["verdict"]
                concl = {"known_genetic": "known", "uncertain": "uncertain"}.get(v, "novel")
        # 1) PubMed strict
        rows.append(dict(oid=r.oid, symbol=r.symbol, pheno=r.pheno, database="PubMed(strict)",
                         query='(%s[tiab]) AND ("%s"[tiab]) AND (MR/coloc/pQTL/GWAS/polymorphism terms)' % (r.symbol, term),
                         query_date=DATE, n_hits=int(r.pm_strict_n) if pd.notna(r.pm_strict_n) else -1,
                         hit_type="protein/gene-disease genetic study",
                         pmids=str(r.pm_strict_pmids) if isinstance(r.pm_strict_pmids, str) else "",
                         manual_conclusion=concl, note=trid.get(key, {}).get("note", "") if key in trid else ""))
        # 2) PubMed broad
        rows.append(dict(oid=r.oid, symbol=r.symbol, pheno=r.pheno, database="PubMed(broad)",
                         query='%s[tiab] AND (%s genetics synonyms)' % (r.symbol, term[:30]),
                         query_date=DATE, n_hits=int(r.n_broad) if pd.notna(r.n_broad) else 0,
                         hit_type="title-screen (broad)", pmids=str(r.pmids_broad) if isinstance(r.pmids_broad, str) else "",
                         manual_conclusion=concl, note="broad recall; only 29 keys triaged manually (see novelty_triage.tsv)"))
        # 3) PubMed loose
        rows.append(dict(oid=r.oid, symbol=r.symbol, pheno=r.pheno, database="PubMed(loose)",
                         query='%s[tiab] AND "%s"[tiab]' % (r.symbol, term),
                         query_date=DATE, n_hits=int(r.n_loose) if pd.notna(r.n_loose) else 0,
                         hit_type="any observational/genetic (title screen)", pmids=str(r.pmids_loose) if isinstance(r.pmids_loose, str) else "",
                         manual_conclusion=concl, note="loose; titles reviewed (novelty_loose_titles.tsv)"))
        # 4) GWAS Catalog (rsID)
        g = gw[(gw.oid == r.oid) & (gw.pheno == r.pheno)]
        gm = g.iloc[0] if len(g) else None
        rows.append(dict(oid=r.oid, symbol=r.symbol, pheno=r.pheno, database="GWAS Catalog v2",
                         query="rs_id=%s;rs_id=%s (EFO trait term match v2: core-token + synonym)" % (r.inst_rsid, r.top_rsid),
                         query_date="2026-12-22",
                         n_hits=int(gm["gwas_n_match_v2"]) if gm is not None else -1,
                         hit_type="rsID same-disease/spectrum" if (gm is not None and gm["gwas_n_match_v2"] > 0) else "rsID no matching trait",
                         pmids="", manual_conclusion=concl,
                         note=(str(gm["gwas_matched_traits_v2"])[:300] if gm is not None else "")))
        # 5) Open Targets (gene-level, supporting only)
        rows.append(dict(oid=r.oid, symbol=r.symbol, pheno=r.pheno, database="OpenTargets(gene-level, supporting only)",
                         query="associatedDiseases(%s)" % r.symbol, query_date="2026-12-22",
                         n_hits=int(r.ot_n_match) if pd.notna(r.ot_n_match) else 0,
                         hit_type="gene-disease (not locus-specific)", pmids="",
                         manual_conclusion="not_used_for_calling",
                         note=(str(r.ot_matched)[:200] if isinstance(r.ot_matched, str) else "")))
        if (r.known_inherited == 1) or (str(r.known_inherited) == "True"):
            rows.append(dict(oid=r.oid, symbol=r.symbol, pheno=r.pheno, database="disease_spectrum_inheritance",
                             query=str(r.inherited_from), query_date="2026-12-22", n_hits=1,
                             hit_type="same disease spectrum (prefix/substring)", pmids="",
                             manual_conclusion="known", note="inherited from %s" % r.inherited_from))
    df = pd.DataFrame(rows)
    df.to_csv(S + "/coloc/novelty_log.tsv", sep="\t", index=False)
    print(len(df), df.database.value_counts().to_dict())
    print(df.manual_conclusion.value_counts().to_dict())


if __name__ == "__main__":
    main()