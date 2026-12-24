import sys, time
from pathlib import Path
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent / "lib"))
from panel_spec import DATA_DIR, OUT_DIR, CANDS
from align_utils import is_palindromic, align_sign
import ld_1000g as L

CONFS = ["BMI_IRN", "HEIGHT_IRN", "CURRENT_SMOKER"]

ci = pd.read_csv(DATA_DIR / "conf_instruments.tsv.gz", sep="\t")
ci["chrom"] = ci.chrom.astype(str).str.replace("chr", "", regex=False)
ci["pos"] = ci.pos.astype(int)

pp = pd.read_csv(DATA_DIR / "prot_at_conf_snps.tsv.gz", sep="\t")
pp["chrom"] = pp.chrom.astype(str).str.replace("chr", "", regex=False)
pp["pos"] = pp.pos.astype(int)
prot_map = {}
for r in pp.itertuples(index=False):
    prot_map[(str(r.chrom), int(r.pos))] = (str(r.effectAllele), str(r.otherAllele), float(r.Beta), float(r.SE), float(r.Pval))

fg = pd.read_csv(DATA_DIR / "mvmr_r12_effects.tsv.gz", sep="\t")
fg["chrom"] = fg.chrom.astype(str).str.replace("chr", "", regex=False)
fg["pos"] = fg.pos.astype(int)
fg_map = {(str(r.pheno), str(r.chrom), int(r.pos)): (str(r.ref), str(r.alt), float(r.beta), float(r.se)) for r in fg.itertuples(index=False)}

hd = pd.read_csv(OUT_DIR / "stage2_harmonised.tsv", sep="\t")
hd = hd[hd.set == "P5e8_r205"].copy()
hd["chrom"] = hd.chrom.astype(str).str.replace("chr", "", regex=False)
hd["pos"] = hd.pos.astype(int)

cis_p = pd.read_csv(DATA_DIR / "cis_candidates.tsv.gz", sep="\t")
cis_p["first_rs"] = cis_p.rsids.astype(str).str.split(",").str[0]
cis_pval = dict(zip(cis_p.first_rs, cis_p.Pval.astype(float)))

pair = pd.read_csv(OUT_DIR / "stage1_coloc_pair_table.tsv", sep="\t").set_index("symbol")

ld_memo = {}


def get_cluster_ld(chrom, s, e, ids):
    key = (str(chrom), int(s), int(e), tuple(sorted(ids)))
    if key in ld_memo:
        return ld_memo[key]
    present, X, _ = None, None, None
    for att in range(4):
        try:
            present, X, _ = L.ld_for_ids(str(chrom), int(s), int(e), list(ids), flank=0)
            if present is not None:
                break
        except Exception:
            time.sleep(2 + att * 2)
    if present is None:
        raise RuntimeError(f"LD fetch failed on chr{chrom}:{s}-{e}")
    R = L.ld_matrix(X) if len(present) > 1 else np.eye(len(present))
    out = (set(present), {rs: i for i, rs in enumerate(present)}, R)
    ld_memo[key] = out
    return out


out_rows = []
for sym in CANDS:
    cis_rows = hd[(hd.symbol == sym)].copy()
    for role in ["pos", "neg"]:
        ph = str(pair.loc[sym, f"{role}_pheno"])
        pc = hd[(hd.symbol == sym) & (hd.role == role)].copy()
        cand = {}
        for r in pc.itertuples(index=False):
            key = (str(r.chrom), int(r.pos))
            cand[key] = dict(chrom=key[0], pos=key[1], rsid=str(r.rsid), src="cis", ea=str(r.ea), oa=str(r.oa),
                             beta_exp=float(r.beta_exp), se_exp=float(r.se_exp), prio=(0, float(cis_pval.get(str(r.rsid), 1e-4))))
        for cf in CONFS:
            cc = {k: dict(v) for k, v in cand.items()}
            sub_ci = ci[ci.conf == cf]
            for r in sub_ci.itertuples(index=False):
                key = (str(r.chrom), int(r.pos))
                if key in cc:
                    cc[key]["src"] = "both"
                    cc[key]["prio"] = (0, min(cc[key]["prio"][1], float(cis_pval.get(str(r.rsid), 1e-4))))
                else:
                    cc[key] = dict(chrom=key[0], pos=key[1], rsid=str(r.rsid), src="conf", ea=None, oa=None,
                                   beta_exp=np.nan, se_exp=np.nan, prio=(1, float(r.pval)))
            items = sorted(cc.values(), key=lambda d: (d["chrom"], d["pos"]))
            by_ch = {}
            for it in items:
                by_ch.setdefault(it["chrom"], []).append(it)

            keep_list = []
            for ch, lst in by_ch.items():
                clusters = []
                cur = [lst[0]]
                for it in lst[1:]:
                    if it["pos"] - cur[-1]["pos"] > 1_000_000:
                        clusters.append(cur)
                        cur = [it]
                    else:
                        cur.append(it)
                clusters.append(cur)
                for cl in clusters:
                    if len(cl) == 1:
                        keep_list.append(cl[0])
                        continue
                    s0 = min(x["pos"] for x in cl) - 10000
                    e0 = max(x["pos"] for x in cl) + 10000
                    in1000, idxm, R = get_cluster_ld(ch, s0, e0, [x["rsid"] for x in cl])
                    ordered = sorted([x for x in cl if x["rsid"] in in1000], key=lambda d: d["prio"])
                    kept_rs = []
                    for it in ordered:
                        i = idxm[it["rsid"]]
                        if all(R[i, idxm[k]] ** 2 < 0.05 for k in kept_rs):
                            kept_rs.append(it["rsid"])
                            keep_list.append(it)

            for it in keep_list:
                key = (it["chrom"], it["pos"])
                fy = fg_map.get((ph, key[0], key[1]))
                fc = fg_map.get((cf, key[0], key[1]))
                if fy is None or fc is None:
                    continue
                ref_y, alt_y, by, se_y = fy
                ref_c, alt_c, bc, se_c = fc
                if ref_c == ref_y and alt_c == alt_y:
                    sg_c = 1.0
                elif ref_c == alt_y and alt_c == ref_y:
                    sg_c = -1.0
                else:
                    continue
                if it["src"] in ("cis", "both"):
                    ea, oa, be, se_e = it["ea"], it["oa"], it["beta_exp"], it["se_exp"]
                else:
                    pr = prot_map.get(key)
                    if pr is None:
                        continue
                    ea, oa, be, se_e = pr[0], pr[1], pr[2], pr[3]
                if is_palindromic(ea, oa):
                    continue
                sg_p = align_sign(ea, oa, ref_y, alt_y)
                if sg_p == 0 or se_e <= 0 or se_y <= 0 or se_c <= 0:
                    continue
                out_rows.append(dict(
                    symbol=sym, role=role, pheno=ph, conf=cf, chrom=key[0], pos=key[1], rsid=it["rsid"], src=it["src"],
                    ref=ref_y, alt=alt_y,
                    beta_exp=sg_p * be, se_exp=se_e,
                    beta_conf=sg_c * bc, se_conf=se_c,
                    beta_out=by, se_out=se_y,
                ))

df = pd.DataFrame(out_rows)
df.to_csv(OUT_DIR / "stage3c_mvmr_data.tsv", sep="\t", index=False)
print("MVMR prep rows:", len(df), "groups:", df.groupby(["symbol", "role", "conf"]).ngroups, flush=True)
print(df.groupby(["symbol", "role", "conf"]).size().describe(), flush=True)
