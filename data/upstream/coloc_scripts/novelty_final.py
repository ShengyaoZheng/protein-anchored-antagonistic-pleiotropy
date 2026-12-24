# -*- coding: utf-8 -*-
"""Fuse Step 3 novelty evidence into one per-pair table (SAP v1.0 §2 Step 3 + Amendment 1 §A1.2/1.3).

Inputs
  coloc/coloc_pos_pairs.tsv          (1296 coloc_pos pairs)
  coloc/novelty_terms.tsv            (pheno -> cleaned term)
  coloc/novelty_pubmed.tsv           (strict screen)
  coloc/novelty_pubmed_broad.tsv     (broad / loose screen)
  coloc/novelty_triage.tsv           (manual verdicts on broad-hit keys)
  coloc/novelty_gwas_pairs.tsv       (GWAS Catalog by rsID + OT match)
Outputs
  coloc/novelty_final.tsv
  coloc/novelty_log.tsv              (long format query log)
"""
import os, re
import pandas as pd

S = "/home/user/Doubao/chats/20879626088568834/warehouse/99_work/finngen_pqtl_scan"


def norm_term(x):
    return re.sub(r"\s+", " ", str(x).lower()).strip()


def related_pheno(a_pheno, a_term, b_pheno, b_term):
    """True if b belongs to same disease spectrum as a (code-prefix or term-substring)."""
    pa, pb = str(a_pheno), str(b_pheno)
    if pa != pb and (pb.startswith(pa + "_") or pa.startswith(pb + "_")):
        return True
    ta, tb = norm_term(a_term), norm_term(b_term)
    if ta and tb and ta != tb and len(ta) >= 4 and len(tb) >= 4:
        if ta in tb or tb in ta:
            return True
    return False


def main():
    pairs = pd.read_csv(S + "/coloc/coloc_pos_pairs.tsv", sep="\t")
    terms = pd.read_csv(S + "/coloc/novelty_terms.tsv", sep="\t").set_index("pheno")["term"].to_dict()
    terms["CURRENT_SMOKER"] = "smoking"; terms["EVER_SMOKER"] = "smoking"
    pairs["term"] = pairs["pheno"].map(lambda p: terms.get(p, p))

    strict = pd.read_csv(S + "/coloc/novelty_pubmed.tsv", sep="\t")
    strict = strict[["oid", "pheno", "pubmed_n", "pubmed_pmids"]].rename(columns={"pubmed_n": "pm_strict_n", "pubmed_pmids": "pm_strict_pmids"})
    broad = pd.read_csv(S + "/coloc/novelty_pubmed_broad.tsv", sep="\t")
    broad = broad.rename(columns={"symbol": "symbol"})
    triage = pd.read_csv(S + "/coloc/novelty_triage.tsv", sep="\t")
    gwas = pd.read_csv(S + "/coloc/novelty_gwas_pairs_v2.tsv", sep="\t")
    gwas = gwas.rename(columns={"gwas_n_match_v2": "gwas_n_match", "gwas_matched_traits_v2": "gwas_matched_traits", "gwas_locus_known_v2": "gwas_locus_known"})
    ot1 = pd.read_csv(S + "/coloc/novelty_gwas_pairs.tsv", sep="\t")[["oid", "pheno", "ot_n_match", "ot_matched"]]
    gwas = gwas.merge(ot1, on=["oid", "pheno"], how="left")
    gwas = gwas[["oid", "pheno", "gwas_n_match", "gwas_matched_traits", "gwas_locus_known", "ot_n_match", "ot_matched"]]

    # normalise term for broad merge
    broad["term_key"] = broad["term"].map(norm_term)
    triage["term_key"] = triage["term"].map(norm_term)
    pairs["term_key"] = pairs["term"].map(norm_term)
    df = pairs.merge(strict, on=["oid", "pheno"], how="left")
    df = df.merge(broad[["symbol", "term_key", "n_broad", "pmids_broad", "n_loose", "pmids_loose"]],
                  on=["symbol", "term_key"], how="left")
    df = df.merge(triage[["symbol", "term_key", "verdict", "note"]], on=["symbol", "term_key"], how="left")
    df = df.merge(gwas, on=["oid", "pheno"], how="left")

    # initial known (before inheritance)
    df["known_strict"] = (df["pm_strict_n"].fillna(0) > 0).astype(int)
    df["known_broad"] = (df["verdict"] == "known_genetic").astype(int)
    df["uncertain_broad"] = (df["verdict"] == "uncertain").astype(int)
    df["known_gwas"] = (df["gwas_locus_known"].fillna(0) == 1).astype(int)
    df["known_direct"] = ((df["known_strict"] + df["known_broad"] + df["known_gwas"]) > 0).astype(int)

    # inheritance within the same symbol
    known_by_sym = {}
    for r in df.itertuples(index=False):
        if r.known_direct == 1:
            known_by_sym.setdefault(r.symbol, []).append((r.pheno, r.term, "strict" if r.known_strict else ("broad" if r.known_broad else "gwas")))
    inh_flag = []; inh_src = []
    for r in df.itertuples(index=False):
        f = 0; src = ""
        if r.known_direct == 0:
            for kp, kt, ksrc in known_by_sym.get(r.symbol, []):
                if related_pheno(kp, kt, r.pheno, r.term):
                    f = 1; src = kp + "(" + ksrc + ")"; break
        inh_flag.append(f); inh_src.append(src)
    df["known_inherited"] = inh_flag
    df["inherited_from"] = inh_src

    # final class
    cls = []
    for r in df.itertuples(index=False):
        if r.known_direct == 1:
            cls.append("known")
        elif r.known_inherited == 1:
            cls.append("known")
        elif r.uncertain_broad == 1:
            cls.append("uncertain")
        else:
            cls.append("novel_screen")
    df["novelty_class"] = cls
    df["known_reason"] = ""
    df.loc[(df["novelty_class"] == "known") & (df["known_strict"] == 1), "known_reason"] = "pubmed_strict"
    df.loc[(df["novelty_class"] == "known") & (df["known_broad"] == 1), "known_reason"] = "pubmed_broad_genetic"
    df.loc[(df["novelty_class"] == "known") & (df["known_gwas"] == 1), "known_reason"] = "gwas_catalog"
    df.loc[(df["novelty_class"] == "known") & (df["known_reason"] == "") & (df["known_inherited"] == 1), "known_reason"] = "inherited:" + df["inherited_from"]
    df.loc[df["novelty_class"] == "uncertain", "known_reason"] = "uncertain_broad:" + df["note"].fillna("")

    keep = ["oid", "symbol", "pheno", "term", "inst_rsid", "top_rsid", "beta_main", "H4", "q_glob", "nsnps",
            "pm_strict_n", "pm_strict_pmids", "n_broad", "n_loose", "pmids_broad", "pmids_loose", "verdict", "note",
            "gwas_n_match", "gwas_matched_traits", "gwas_locus_known", "ot_n_match", "ot_matched",
            "known_strict", "known_broad", "known_gwas", "known_inherited", "inherited_from",
            "novelty_class", "known_reason"]
    out = df[keep].copy()
    out.to_csv(S + "/coloc/novelty_final.tsv", sep="\t", index=False)
    print(out["novelty_class"].value_counts())
    print("\nknown_reason:")
    print(out.loc[out["novelty_class"] == "known", "known_reason"].str.split(":").str[0].value_counts())
    print("\nnovel_screen by protein (top 15):")
    print(out[out["novelty_class"] == "novel_screen"]["symbol"].value_counts().head(15))
    print("\npairs:", len(out), "unique symbols novel:", out.loc[out["novelty_class"] == "novel_screen", "symbol"].nunique())


if __name__ == "__main__":
    main()