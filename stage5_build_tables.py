import sys
from pathlib import Path
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent / "lib"))
from panel_spec import OUT_DIR, CONTROLS
from rep_maps import ICD_PANUKB

def as_bool(x):
    if x is None:
        return False
    if isinstance(x, float) and np.isnan(x):
        return False
    if isinstance(x, str):
        return x.strip().lower() in ("true", "1")
    return bool(x)


s3 = pd.read_csv(OUT_DIR / "stage3_summary.tsv", sep="\t")
nov = pd.read_csv(OUT_DIR / "stage3a_novelty_matrix.tsv", sep="\t").set_index("symbol")
tr = pd.read_csv(OUT_DIR / "stage5_tractability65.tsv", sep="\t").set_index("symbol")
p4b = pd.read_csv(OUT_DIR / "stage4b_panukb_replication.tsv", sep="\t")
p4b = p4b.set_index(["symbol", "role"])
p4c = pd.read_csv(OUT_DIR / "stage4c_efemp1_labour_summary.tsv", sep="\t").iloc[0]
pair = pd.read_csv(OUT_DIR / "stage1_coloc_pair_table.tsv", sep="\t").set_index("symbol")

def bh_qvals(p):
    p = np.asarray(p, dtype=float)
    n = len(p)
    order = np.argsort(p)
    ranked = p[order] * n / np.arange(1, n + 1, dtype=float)
    q = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(n, dtype=float)
    out[order] = np.clip(q, 0.0, 1.0)
    return out

if "q_bh" not in p4b.columns:
    p4b = p4b.copy()
    p4b["q_bh"] = bh_qvals(p4b["p_panukb"].to_numpy(dtype=float))

panukb_edge = {}
for key, q in p4b.iterrows():
    panukb_edge[key] = dict(file=q.panukb, ep=q.endpoint, k=int(q.k), beta=q.beta_panukb, se=q.se_panukb, p=q.p_panukb, same_dir=as_bool(q.same_dir), rep=as_bool(q.rep_sig), q_bh=(float(q.q_bh) if pd.notna(q.q_bh) else None))
# Plan A (reviewer-driven): only the initial 17 ICD-10 proxy mappings enter primary stratification.
# O63 is retained separately in stage4c_efemp1_labour_summary.tsv (Table S5b) as a post hoc exploratory mapping.

syms = sorted(s3.symbol.unique(), key=lambda s: (s not in CONTROLS, s))
protein_records = []
edge_rows_all = []

for sym in syms:
    sub = s3[s3.symbol == sym]
    edges = []
    for _, r in sub.iterrows():
        role = r.role
        pe = panukb_edge.get((sym, role))
        edges.append(dict(
            sym=sym, role=role, pheno=r.pheno, abf_h4=r.abf_h4, p12min_h4=r.p12min_h4,
            susie_h4=r.susie_h4, susie_note=r.susie_note, k=int(r.k),
            beta_uni=r.beta_univariate, se_uni=r.se_uni, p_uni=r.p_uni,
            steiger_dir=as_bool(r.steiger_dir), steiger_p=r.steiger_p,
            pk=pe, novel=as_bool(nov.loc[sym, f"{role}_novel"]),
        ))

    st_fail = [e for e in edges if (not e["steiger_dir"]) and (e["steiger_p"] < 0.05)]
    mapped_edges = [e for e in edges if e["pk"] is not None]
    pk_fail = (len(mapped_edges) >= 1) and (not any(e["pk"]["rep"] for e in mapped_edges))
    excluded = bool(st_fail or pk_fail)

    if excluded:
        tier = "excluded"
    elif sym in CONTROLS:
        tier = "control"
    elif any(e["novel"] and e["pk"] and e["pk"]["rep"] for e in edges):
        tier = "anchor"
    else:
        tier = "secondary"

    for e in edges:
        pk = e["pk"]
        row = dict(
            symbol=sym, tier=tier, role=e["role"], pheno_r12=e["pheno"],
            abf_h4=e["abf_h4"], susie_h4=e["susie_h4"], susie_note=e["susie_note"], p12min_h4=e["p12min_h4"],
            k=e["k"], beta_r12=e["beta_uni"], se_r12=e["se_uni"], p_r12=e["p_uni"],
            steiger_dir=e["steiger_dir"], steiger_p=e["steiger_p"],
            panukb_mapped=pk is not None,
            panukb_file=pk["file"] if pk else "",
            panukb_endpoint=pk["ep"] if pk else "",
            panukb_k=pk["k"] if pk else None,
            panukb_beta=pk["beta"] if pk else None,
            panukb_se=pk["se"] if pk else None,
            panukb_p=pk["p"] if pk else None,
            panukb_same_dir=pk["same_dir"] if pk else None,
            panukb_rep=(pk["rep"] if pk else None),
            panukb_q_bh=(pk.get("q_bh") if pk is not None else None),
        )
        er = r13_row = None
        edge_rows_all.append((row, sym, e["role"]))
    protein_records.append((sym, tier, st_fail, pk_fail, edges))

r13 = pd.read_csv(OUT_DIR / "stage4d_r13_replication.tsv", sep="\t").set_index(["symbol", "role"])
final_rows = []
for row, sym, role in edge_rows_all:
    rr = r13.loc[(sym, role)] if (sym, role) in r13.index else None
    row.update(
        r13_k=int(rr.k) if rr is not None else None,
        r13_beta=rr.beta_r13 if rr is not None else None,
        r13_se=rr.se_r13 if rr is not None else None,
        r13_p=rr.p_r13 if rr is not None else None,
        r13_same_dir=as_bool(rr.same_dir) if rr is not None and pd.notna(rr.same_dir) else None,
        novel_pos=as_bool(nov.loc[sym, "novel_pos"]),
        novel_neg=as_bool(nov.loc[sym, "novel_neg"]),
        novel_this_side=as_bool(nov.loc[sym, "novel_pos"] if role == "pos" else nov.loc[sym, "novel_neg"]),
        novelty_class_this_side=str(nov.loc[sym, f"{role}_novelty_class"]),
        ot_drugs=int(tr.loc[sym, "n_drugs"]) if sym in tr.index else None,
        ot_max_stage=(str(tr.loc[sym, "max_stage"]) if sym in tr.index and pd.notna(tr.loc[sym, "max_stage"]) else ""),
    )
    final_rows.append(row)

tab = pd.DataFrame(final_rows)
tier_ord_map = {"anchor": 0, "control": 1, "secondary": 2, "excluded": 3}
tab["tier_ord"] = tab.tier.map(tier_ord_map)
tab["role_ord"] = tab.role.map({"pos": 0, "neg": 1})
tab = tab.sort_values(["tier_ord", "p_r12", "symbol", "role_ord"]).drop(columns=["tier_ord", "role_ord"]).reset_index(drop=True)

main = tab[tab.tier.isin(["anchor", "control"])].copy()
sec = tab[tab.tier == "secondary"].copy()
ex = tab[tab.tier == "excluded"].copy()


def reason_for(sym):
    pr = protein_records_map[sym]
    st_fail, pk_fail, edges = pr
    parts = []
    for e in edges:
        if (not e["steiger_dir"]) and (e["steiger_p"] < 0.05):
            parts.append(f"{e['role']} edge ({e['pheno']}) shows reverse Steiger orientation (P={e['steiger_p']:.2e})")
        pk = e["pk"]
        if pk is not None and not pk["rep"]:
            if not pk["same_dir"]:
                parts.append(f"Pan-UKB {pk['ep']} proxy has opposite direction ({e['role']} edge, k={pk['k']}, P={pk['p']:.3g})")
            else:
                parts.append(f"Pan-UKB {pk['ep']} proxy not replicated ({e['role']} edge, k={pk['k']}, P={pk['p']:.3g})")
        elif pk is None:
            parts.append(f"{e['role']} endpoint ({e['pheno']}) has no initial ICD-10 proxy mapping")
    triggers = []
    if st_fail:
        trig_st = [e["role"] + " (" + e["pheno"] + ", Steiger P=" + f"{e['steiger_p']:.2e}" + ")" for e in edges if (not e["steiger_dir"]) and (e["steiger_p"] < 0.05)]
        triggers.append("Steiger gate failed: significant reverse outcome-to-protein orientation on " + ", ".join(trig_st))
    if pk_fail:
        triggers.append("Pan-UK Biobank replication gate failed: none of the mapped proxy edges replicated (concordant sign and P < 0.05)")
    return "; ".join(triggers) + (" | Per-edge details: " + "; ".join(parts) if parts else "")


protein_records_map = {sym: (st_fail, pk_fail, edges) for sym, tier, st_fail, pk_fail, edges in protein_records}
ex["reason"] = [reason_for(s) for s in ex.symbol]
ex_cols = ["symbol", "role", "pheno_r12", "abf_h4", "susie_h4", "p12min_h4", "k", "beta_r12", "se_r12", "p_r12", "susie_note", "steiger_dir", "steiger_p",
           "panukb_mapped", "panukb_endpoint", "panukb_k", "panukb_beta", "panukb_p", "tier", "reason"]
ex = ex[ex_cols]

main.to_csv(OUT_DIR / "stage5_main_table.tsv", sep="\t", index=False)
sec.to_csv(OUT_DIR / "stage5_secondary_table.tsv", sep="\t", index=False)
ex.to_csv(OUT_DIR / "stage5_exclusions.tsv", sep="\t", index=False)

s10 = pd.read_csv(OUT_DIR / "stage1_coloc_pair_table.tsv", sep="\t")
s10["min_H4"] = np.minimum(s10.pos_H4, s10.neg_H4)
s10["cov_assumption"] = "descriptive_only_no_pairwise_covariance_test"
s10 = s10.merge(tr[["n_drugs", "max_stage", "strong_tractability", "strong_modality"]], left_on="symbol", right_index=True, how="left")
s10 = s10.sort_values(["n_drugs", "K", "symbol"], ascending=[False, False, True])
s10.to_csv(OUT_DIR / "stage5_s10_65_proteins.tsv", sep="\t", index=False)

print("Objective tiers -> main:", len(main), main.symbol.unique().tolist(),
      "| secondary:", len(sec), sec.symbol.unique().tolist(),
      "| excluded:", ex.symbol.nunique(), sorted(ex.symbol.unique().tolist()), flush=True)
print(ex[["symbol", "role", "steiger_p", "panukb_p"]].round(4).to_string(index=False), flush=True)
