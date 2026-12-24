# -*- coding: utf-8 -*-
"""BBJ v3 supportive mapping for Tier1_pot / Tier2 pairs (SAP: BBJ only supportive, never part of tiering).
Direction consistency is checked on same-sign beta; p from BBJ full scan (244,591 tests).
Output: res/bbj_support.tsv
"""
import numpy as np
import pandas as pd

S = "/home/user/Doubao/chats/20879626088568834/warehouse/99_work/finngen_pqtl_scan"
BBJ = "/home/user/Doubao/chats/20879626088568834/warehouse/99_work/bbj_pqtl_scan/res/mr_scan.tsv.gz"

MAP = {}
for p in ["T2D", "T2D_WIDE", "KELA_DIAB_INSUL_EXMORE"]:
    MAP[p] = ["T2D", "A10"]
MAP["T1D"] = ["T1D"]
MAP["HEIGHT_IRN"] = ["Hei"]
MAP["BMI_IRN"] = ["BMI"]
for p in ["I9_HYPTENS", "I9_HYPTENSESS"]:
    MAP[p] = ["Hype", "SBP", "DBP", "MAP"]
MAP["SBP"] = ["SBP"]; MAP["DBP"] = ["DBP"]
MAP["RX_STATIN"] = ["C10AA"]
MAP["RX_ANTIHYP"] = ["C07", "C08", "C09"]
for p in ["I9_CHD", "I9_IHD", "I9_CORATHER", "I9_ATHSCLE", "I9_CVD_HARD"]:
    MAP[p] = ["MI", "CVD"]
MAP["I9_MI_STRICT"] = ["MI"]
MAP["I9_ANGINA"] = ["Ang"]; MAP["I9_UAP"] = ["UAP"]
MAP["I9_AF"] = ["AF"]; MAP["I9_AF_REIMB"] = ["AF"]
MAP["C_STROKE"] = ["IS"]
MAP["I9_VTE"] = ["PE"]
for p in ["E4_LIPOPROT", "E4_HYPERCHOL", "E4_HYPERLIPNAS"]:
    MAP[p] = ["HDLC", "LDLC", "TC", "TG", "ApA", "Cho"]
MAP["K11_IBD_STRICT"] = ["UC", "CD"]; MAP["RX_CROHN_1STLINE"] = ["UC", "CD"]
MAP["J10_ASTHMACOPDKELA"] = ["As", "COPD"]
MAP["E4_HYTHY_AI_STRICT"] = ["Hypo"]


def main():
    d = pd.read_csv(S + "/res/tier_table.tsv", sep="\t")
    d = d[d.tier_pot.isin(["Tier1_pot", "Tier2"])].copy()
    b = pd.read_csv(BBJ, sep="\t", usecols=["oid", "pheno", "beta", "se", "p", "q_glob"])
    b = b.rename(columns={"pheno": "bbj_pheno", "beta": "bbj_beta", "se": "bbj_se", "p": "bbj_p", "q_glob": "bbj_q_glob"})
    rows = []
    for r in d.itertuples(index=False):
        tgt = MAP.get(r.pheno, [])
        if not tgt:
            rows.append(dict(oid=r.oid, symbol=r.symbol, pheno=r.pheno, tier=r.tier_pot, bbj_pheno="",
                             bbj_beta=np.nan, bbj_se=np.nan, bbj_p=np.nan, bbj_q_glob=np.nan,
                             bbj_dir="not_mappable", bbj_note="no BBJ equivalent"))
            continue
        sub = b[(b.oid == r.oid) & (b.bbj_pheno.isin(tgt))]
        if len(sub) == 0:
            rows.append(dict(oid=r.oid, symbol=r.symbol, pheno=r.pheno, tier=r.tier_pot, bbj_pheno="|".join(tgt),
                             bbj_beta=np.nan, bbj_se=np.nan, bbj_p=np.nan, bbj_q_glob=np.nan,
                             bbj_dir="not_tested", bbj_note="BBJ instrument/outcome unavailable"))
            continue
        for s in sub.itertuples(index=False):
            same = (np.sign(s.bbj_beta) == np.sign(r.beta_main)) if (np.isfinite(s.bbj_beta) and np.isfinite(r.beta_main)) else False
            if same and s.bbj_q_glob < 0.05:
                dr = "supportive(q<0.05)"
            elif same and s.bbj_p < 0.05:
                dr = "supportive(p<0.05)"
            elif same:
                dr = "same_dir_ns"
            elif s.bbj_p < 0.05:
                dr = "opposite_sig"
            else:
                dr = "opposite_ns"
            rows.append(dict(oid=r.oid, symbol=r.symbol, pheno=r.pheno, tier=r.tier_pot, bbj_pheno=s.bbj_pheno,
                             bbj_beta=round(float(s.bbj_beta), 4), bbj_se=round(float(s.bbj_se), 4), bbj_p=s.bbj_p,
                             bbj_q_glob=s.bbj_q_glob, bbj_dir=dr, bbj_note=""))
    out = pd.DataFrame(rows)
    out.to_csv(S + "/res/bbj_support.tsv", sep="\t", index=False)
    print("rows", len(out), "unique pairs", out.groupby(["oid", "pheno"]).ngroups)
    print(out.bbj_dir.value_counts())
    print(out[out.bbj_dir.str.startswith("supportive")].groupby("tier").size())


if __name__ == "__main__":
    main()