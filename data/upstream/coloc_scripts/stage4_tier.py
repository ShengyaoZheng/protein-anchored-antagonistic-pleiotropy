# -*- coding: utf-8 -*-
"""Stage A' / Stage 4: merge ±100 kb sensitivity, novelty, cluster, Tier 1/2/3 (potential / conservative).
Outputs:
  sens/sens100_all.tsv
  res/tier_table.tsv
  res/signal_clusters.tsv
"""
import os, json
import numpy as np
import pandas as pd

S = "/home/user/Doubao/chats/20879626088568834/warehouse/99_work/finngen_pqtl_scan"


def classify_sens(r):
    note = str(r["note"]) if pd.notna(r["note"]) else ""
    if note == "no_sig_in_window":
        return "no_sig_in_100kb"
    if note:
        return note
    if bool(r["pass_p"]):
        return "pass_p"
    if r["dir_consistent"] is True or str(r["dir_consistent"]) == "True":
        return "dir_only"
    return "fail"


def main():
    parts = [pd.read_csv(f"{S}/sens/sens100_part{k}.tsv", sep="\t") for k in range(3)]
    parts += [pd.read_csv(f"{S}/sens/sens100_retry.tsv", sep="\t"), pd.read_csv(f"{S}/sens/sens100_retry2.tsv", sep="\t")]
    sens = pd.concat(parts, ignore_index=True).drop_duplicates(["oid", "pheno"])
    sens["sens_result"] = sens.apply(classify_sens, axis=1)
    sens["sens_pass"] = sens["sens_result"].isin(["pass_p", "dir_only"])
    sens.to_csv(f"{S}/sens/sens100_all.tsv", sep="\t", index=False)
    print("sens rows", len(sens))
    print(sens.sens_result.value_counts())
    print("k==0:", int((sens.k == 0).sum()), "median k (k>0):", sens.loc[sens.k > 0, "k"].median())

    nf = pd.read_csv(f"{S}/coloc/novelty_final.tsv", sep="\t")
    print("novelty_final cols", nf.columns.tolist())
    print(nf.novelty_class.value_counts())
    cp = pd.read_csv(f"{S}/coloc/coloc_pos_pairs.tsv", sep="\t")
    cr = pd.read_csv(f"{S}/coloc/coloc_results.tsv", sep="\t")
    cr["oid"] = cr["pair"].str.split("__").str[0]; cr["pheno"] = cr["pair"].str.split("__", n=1).str[1]
    cp = cp.merge(cr[["oid", "pheno", "top_pos", "top_pp"]], on=["oid", "pheno"], how="left")
    sens2 = sens[["oid", "pheno", "k", "beta", "se", "p", "dir_consistent", "pass_p", "sens_result", "sens_pass"]].rename(
        columns={"k": "k_sens", "beta": "beta_sens", "se": "se_sens", "p": "p_sens", "dir_consistent": "dir_sens", "pass_p": "pass_p_sens"})
    df = cp.merge(nf.drop(columns=[c for c in ["symbol", "inst_rsid", "top_rsid", "beta_main", "H4", "q_glob", "nsnps"] if c in nf.columns]),
                  on=["oid", "pheno"], how="left").merge(sens2, on=["oid", "pheno"], how="left")
    print("merged", len(df), "missing sens:", int(df.sens_result.isna().sum()), "missing novelty:", int(df.novelty_class.isna().sum()))
    assert len(df) == 1296 and df.sens_result.notna().all() and df.novelty_class.notna().all()
    # back-compat names expected downstream
    df["k"] = df["k_sens"]; df["beta"] = df["beta_sens"]; df["p_sens"] = df["p_sens"]
    df["dir_consistent"] = df["dir_sens"]; df["pass_p"] = df["pass_p_sens"]

    df["chrom_i"] = df["inst_chrom"].astype(str).str.replace("chr", "", regex=False).astype(int)
    df["mhc"] = (df.chrom_i == 6) & (df.inst_pos >= 25e6) & (df.inst_pos <= 34e6)
    df["h4_band"] = pd.cut(df.H4, [0, 0.5, 0.8, 0.9, 0.99, 1.00001], labels=["<0.5", "0.5-0.8", "0.8-0.9", "0.9-0.99", ">=0.99"])

    # ---- signal clusters (A1.5): same chrom & (same top_rsid OR |top_pos diff| <= 1 Mb) ----
    d = df.sort_values("top_pos").reset_index(drop=True)
    parent = list(range(len(d)))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    def union(i, j):
        a, b = find(i), find(j)
        if a != b:
            parent[b] = a

    for chrom, g in d.groupby("inst_chrom"):
        idx = g.index.tolist()
        for a_i in range(len(idx)):
            i = idx[a_i]
            for b_i in range(a_i + 1, len(idx)):
                j = idx[b_i]
                if d.top_pos[j] - d.top_pos[i] <= 1_000_000 or d.top_rsid[i] == d.top_rsid[j]:
                    union(i, j)
                elif d.top_pos[j] - d.top_pos[i] > 1_000_000:
                    break
    d["cluster_id"] = ["CL" + str(find(i)) for i in range(len(d))]
    gnames = {}
    for cid, g in d.groupby("cluster_id"):
        g2 = g.sort_values("top_pos")
        top_sym = g2.symbol.value_counts().idxmax()
        gnames[cid] = "%s:%s_%s_%s" % (g2.inst_chrom.iloc[0], int(g2.top_pos.iloc[0]), g2.top_rsid.iloc[0], top_sym)
    d["cluster_name"] = d.cluster_id.map(gnames)
    d["cluster_n_proteins"] = d.groupby("cluster_id")["symbol"].transform("nunique")
    d["cluster_n_pairs"] = d.groupby("cluster_id")["symbol"].transform("size")
    df = d

    # ---- Tier ----
    base = (~df.mhc) & (df.q_glob < 0.05)
    colpos = df.H4 >= 0.80
    colsu = (df.H4 >= 0.5) & (df.H4 < 0.8)
    novel = df.novelty_class == "novel_screen"
    known = df.novelty_class == "known"

    t1 = base & colpos & novel & df.sens_pass.fillna(False)
    t1_strict = t1 & (df.k >= 2)
    t2 = base & (colsu | (colpos & known)) & (~t1)
    df["tier_pot"] = np.where(t1, "Tier1_pot", np.where(t2, "Tier2", "Tier3"))
    # reasons for Tier3 / demotions
    reason = []
    for r in df.itertuples(index=False):
        if r.tier_pot == "Tier1_pot":
            reason.append("pass")
        elif r.mhc:
            reason.append("MHC")
        elif r.q_glob >= 0.05:
            reason.append("q_glob>=0.05")
        elif r.H4 >= 0.8:
            if r.novelty_class == "known":
                reason.append("known_colpos")
            elif r.novelty_class == "uncertain":
                reason.append("novelty_uncertain")
            elif not bool(r.sens_pass):
                reason.append("sens_fail:" + str(r.sens_result))
            else:
                reason.append("other")
        elif r.H4 >= 0.5:
            reason.append("coloc_suggest")
        else:
            reason.append("coloc_no")
    df["tier_reason"] = reason

    cols = ["oid", "symbol", "pheno", "beta_main", "se", "p", "q_glob", "H4", "nsnps", "inst_chrom", "inst_pos", "inst_rsid",
            "top_rsid", "top_pos", "novelty_class", "known_reason", "h4_band", "mhc", "sens_result", "k", "beta", "p_sens",
            "dir_consistent", "pass_p", "sens_pass", "cluster_id", "cluster_name", "cluster_n_proteins", "cluster_n_pairs",
            "tier_pot", "tier_reason"]
    df = df.loc[:, ~df.columns.duplicated()]
    keep = [c for c in cols if c in df.columns]
    df[keep].to_csv(f"{S}/res/tier_table.tsv", sep="\t", index=False)

    print("\n=== tier_pot ===")
    print(df.tier_pot.value_counts())
    print("\n=== tier_reason (Tier3/2) ===")
    print(df.loc[df.tier_pot != "Tier1_pot", "tier_reason"].value_counts().head(20))
    print("\nbaseline (non-MHC q<0.05 H4>=0.8 novel) w/o sens:", int((base & colpos & novel).sum()))
    print("Tier1_pot pairs:", int(t1.sum()), "proteins:", df.loc[t1, "symbol"].nunique(), "clusters:", df.loc[t1, "cluster_id"].nunique())
    print("Tier1_pot & k>=2:", int(t1_strict.sum()))
    print("\nTier1_pot by cluster (top 25):")
    g = df[t1].groupby(["cluster_name", "symbol"]).agg(n_pairs=("pheno", "size"), h4max=("H4", "max"), h4med=("H4", "median"),
                                                          kmed=("k", "median")).reset_index().sort_values("n_pairs", ascending=False)
    print(g.head(25).to_string())
    print("\nTier1_pot pairs (all, sorted by H4) sample:")
    print(df[t1].sort_values(["H4"], ascending=False)[["symbol", "pheno", "H4", "beta_main", "p", "top_rsid", "k", "sens_result", "cluster_name"]].head(50).to_string())
    df[t1].sort_values(["H4"], ascending=False).to_csv(f"{S}/res/tier1_pot_candidates.tsv", sep="\t", index=False)

    # clusters summary
    cs = df.groupby(["cluster_id", "cluster_name", "inst_chrom"]).agg(
        top_pos=("top_pos", "min"), n_pairs=("symbol", "size"), n_proteins=("symbol", "nunique"),
        n_t1pot=("tier_pot", lambda s: int((s == "Tier1_pot").sum())),
        symbols=("symbol", lambda s: ",".join(sorted(set(s)))), max_h4=("H4", "max")).reset_index().sort_values("n_pairs", ascending=False)
    cs.to_csv(f"{S}/res/signal_clusters.tsv", sep="\t", index=False)
    print("\n=== clusters with n_pairs>=5 ===")
    print(cs.head(15).to_string()[:3000])


if __name__ == "__main__":
    main()