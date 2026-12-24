import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent / "lib"))
from panel_spec import DATA_DIR, OUT_DIR, CAND_OIDS
from align_utils import is_palindromic, align_sign
from gwas_lookup import get_r12, fetch_fg_row, align_outcome_row
import ld_1000g as L

sym = "EFEMP1"
oid = CAND_OIDS[sym]
win = pd.read_csv(DATA_DIR / "windows.tsv", sep="\t").set_index("oid")
chrom = str(win.loc[oid, "chrom"]).replace("chr", "")

ins_all = pd.read_csv(OUT_DIR / "stage2_instruments" / f"{sym}.tsv", sep="\t")
ins = ins_all[ins_all.set == "P5e8_r205"].drop_duplicates("rsid").copy()
lead_rs = ins.loc[ins.Pval.idxmin(), "rsid"]

pool = pd.read_csv(DATA_DIR / "cis_candidates.tsv.gz", sep="\t")
pr = pool[(pool.symbol == sym) & pool.rsids.astype(str).str.contains("rs17278665")]
pr["P"] = pr.Pval.astype(float)
sec_row = pr.sort_values("P").iloc[0]
sec_rs = "rs17278665"
sec_ea, sec_oa = str(sec_row.effectAllele).upper(), str(sec_row.otherAllele).upper()
sec_be, sec_se = float(sec_row.Beta), float(sec_row.SE)
sec_pos = int(sec_row.Pos)

pair = pd.read_csv(OUT_DIR / "stage1_coloc_pair_table.tsv", sep="\t")
prow = pair[pair.symbol == sym].iloc[0]

all_pos = list(ins.Pos.astype(int)) + [sec_pos]
pmin, pmax = min(all_pos) - 50000, max(all_pos) + 50000
lr = L.lift_region(chrom, pmin, pmax, flank=0)
reg = L.fetch_region_hg19(chrom, lr[1], lr[2], keep_ids={str(lead_rs), sec_rs})

lead_c = ins[ins.rsid == lead_rs].iloc[0]


def get_1000g_dos_ea(rs, ea, oa):
    if rs not in reg:
        raise RuntimeError(f"{rs} not found in 1000G fetch")
    pos37, ref, alt, dos = reg[rs]
    sg = align_sign(ea, oa, ref, alt)
    if sg == 0:
        if is_palindromic(ea, oa):
            raise ValueError(f"palindromic LD variant {rs}")
        raise ValueError(f"allele mismatch with 1000G for {rs}")
    return dos if sg == 1 else (2.0 - dos)


d_lead = get_1000g_dos_ea(str(lead_rs), str(lead_c.effectAllele), str(lead_c.otherAllele))
d_sec = get_1000g_dos_ea(sec_rs, sec_ea, sec_oa)
r_ld = float(np.corrcoef(d_lead, d_sec)[0, 1])
R2 = r_ld ** 2

rows = []
for role, ph in [("pos", prow.pos_pheno), ("neg", prow.neg_pheno)]:
    reader = get_r12(ph, chrom)
    lead_o = align_outcome_row(fetch_fg_row(reader, ph, chrom, int(lead_c.Pos)), lead_c.effectAllele, lead_c.otherAllele)
    sec_o = align_outcome_row(fetch_fg_row(reader, ph, chrom, sec_pos), sec_ea, sec_oa)
    if lead_o is None or sec_o is None:
        raise RuntimeError(f"Outcome lookup failed for {ph}")

    merged = ins.copy()
    if sec_rs not in set(merged.rsid):
        newrow = pd.DataFrame([dict(set="P5e8_r205", rsid=sec_rs, Chrom=chrom, Pos=sec_pos, effectAllele=sec_ea, otherAllele=sec_oa,
                                   Beta=sec_be, SE=sec_se, Pval=float(sec_row.Pval), F=(sec_be / sec_se) ** 2, ImpMAF=sec_row.ImpMAF,
                                   MAF=min(sec_row.ImpMAF, 1 - sec_row.ImpMAF))])
        merged = pd.concat([merged, newrow], ignore_index=True)
    merged = merged.drop_duplicates("rsid")
    bx, by, sby = [], [], []
    for rr in merged.itertuples(index=False):
        o = align_outcome_row(fetch_fg_row(reader, ph, chrom, int(rr.Pos)), rr.effectAllele, rr.otherAllele)
        if o is None:
            continue
        bx.append(float(rr.Beta))
        by.append(o["beta_out"])
        sby.append(o["se_out"])
    bx = np.array(bx)
    by = np.array(by)
    sby = np.array(sby)
    w = (bx ** 2) / (sby ** 2)
    ratios = by / bx
    b21 = float(np.sum(w * ratios) / np.sum(w))
    se21 = float(np.sqrt(1.0 / np.sum(w)))
    bx0 = [b for b, rr in zip(bx, merged.itertuples(index=False)) if str(rr.rsid) != sec_rs or sec_rs in set(ins.rsid)]
    # recompute exact original-instrument IVW (set == P5e8_r205)
    bx_orig, by_orig, sby_orig = [], [], []
    for rr in ins.itertuples(index=False):
        o0 = align_outcome_row(fetch_fg_row(reader, ph, chrom, int(rr.Pos)), rr.effectAllele, rr.otherAllele)
        if o0 is not None:
            bx_orig.append(float(rr.Beta))
            by_orig.append(float(o0["beta_out"]))
            sby_orig.append(float(o0["se_out"]))
    bx_orig, by_orig, sby_orig = map(np.array, (bx_orig, by_orig, sby_orig))
    w0 = (bx_orig ** 2) / (sby_orig ** 2)
    b_ivw0 = float(np.sum(w0 * (by_orig / bx_orig)) / np.sum(w0))
    se_ivw0 = float(np.sqrt(1.0 / np.sum(w0)))


    b2_e = sec_be
    se2_e = sec_se
    b1_e = float(lead_c.Beta)
    se1_e = float(lead_c.SE)
    z1 = b1_e / se1_e
    z2 = b2_e / se2_e
    zc = (z2 - r_ld * z1) / np.sqrt(1.0 - R2)
    bc_e = zc * se2_e * np.sqrt(1.0 - R2)
    se_c_e = se2_e * np.sqrt(1.0 - R2)

    z1o = lead_o["beta_out"] / lead_o["se_out"]
    z2o = sec_o["beta_out"] / sec_o["se_out"]
    zco = (z2o - r_ld * z1o) / np.sqrt(1.0 - R2)
    bc_o = zco * sec_o["se_out"] * np.sqrt(1.0 - R2)
    se_c_o = sec_o["se_out"] * np.sqrt(1.0 - R2)

    b_cond = bc_o / bc_e
    se_cond = se_c_o / abs(bc_e)
    b_sec = sec_o["beta_out"] / b2_e
    se_sec = sec_o["se_out"] / abs(b2_e)

    rows.append(dict(
        side=role, pheno=ph, lead=lead_rs, second=sec_rs, r_ld=r_ld, R2=R2,
        n_ivw=int(len(bx)), beta_ivw21=b21, se_ivw21=se21, p_ivw21=float(2 * stats.norm.sf(abs(b21 / se21))),
        sec_ratio=b_sec, sec_se=se_sec, sec_p=float(2 * stats.norm.sf(abs(b_sec / se_sec))),
        cond_ratio=b_cond, cond_ratio_se=se_cond, cond_p=float(2 * stats.norm.sf(abs(b_cond / se_cond))),
        lead_ratio=float(lead_o["beta_out"]) / b1_e,
        lead_ratio_se=float(lead_o["se_out"]) / abs(b1_e),
        lead_ratio_p=float(2 * stats.norm.sf(abs((lead_o["beta_out"] / b1_e) / (lead_o["se_out"] / abs(b1_e))))),
        lead_ratio_role="lead_only_wald_ratio",
        exposure_beta_lead=b1_e, exposure_se_lead=se1_e, exposure_p_lead=float(2 * stats.norm.sf(abs(z1))),
        exposure_beta_sec=b2_e, exposure_se_sec=se2_e, exposure_p_sec=float(2 * stats.norm.sf(abs(z2))),
        outcome_beta_lead_marginal=float(lead_o["beta_out"]), outcome_se_lead_marginal=float(lead_o["se_out"]),
        outcome_p_lead_marginal=float(2 * stats.norm.sf(abs(z1o))),
        outcome_beta_sec_marginal=float(sec_o["beta_out"]), outcome_se_sec_marginal=float(sec_o["se_out"]),
        outcome_p_sec_marginal=float(2 * stats.norm.sf(abs(z2o))),
        exposure_beta_sec_conditional=float(bc_e), exposure_se_sec_conditional=float(se_c_e),
        outcome_beta_sec_conditional=float(bc_o), outcome_se_sec_conditional=float(se_c_o),
        combined_ivw_n_instruments=int(len(bx)),
        ivw_main_set_beta=b_ivw0, ivw_main_set_se=se_ivw0, ivw_main_set_p=float(2 * stats.norm.sf(abs(b_ivw0 / se_ivw0))), ivw_main_set_k=int(len(bx_orig)),
    ))

out = pd.DataFrame(rows)
out.to_csv(OUT_DIR / "stage3d_efemp1_second_signal.tsv", sep="\t", index=False)
print(out.to_string(index=False), flush=True)
