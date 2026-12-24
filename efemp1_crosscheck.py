import numpy as np
import pandas as pd
from scipy import stats
from pathlib import Path

Z975 = stats.norm.ppf(0.975)


def _base_char(x):
    if isinstance(x, (int, np.integer)):
        return chr(int(x))
    s = str(x)
    if s.isdigit():
        return chr(int(s))
    return s


def compute_r_prot(dos_npz_path):
    npz = np.load(dos_npz_path, allow_pickle=True)
    rids = npz["rsid"].astype(str)

    def dos_for_allele(rsid, allele):
        idx = np.where(rids == rsid)[0]
        assert len(idx) == 1, f"Expected exactly one LD snapshot row for {rsid}, got {len(idx)}"
        i = int(idx[0])
        ref = _base_char(npz["ref"][i])
        alt = _base_char(npz["alt"][i])
        d = np.asarray(npz["dos"][i], dtype=float)
        assert allele in (ref, alt), f"Allele {allele} not in VCF {ref}/{alt} for {rsid}"
        return d if allele == alt else (2.0 - d)

    d_lead = dos_for_allele("rs3791679", "G")
    d_sec = dos_for_allele("rs17278665", "C")
    return float(np.corrcoef(d_lead, d_sec)[0, 1]), d_lead, d_sec


def run(DATA_DIR, OUT_DIR):
    s11_main = pd.read_csv(OUT_DIR / "stage3d_efemp1_second_signal.tsv", sep="\t")
    r_ld_ea = float(s11_main.r_ld.iloc[0])
    r_prot, d_lead_p, d_sec_p = compute_r_prot(Path(DATA_DIR) / "ld_snapshot" / "dos_snapshot.npz")
    assert len(d_lead_p) == 503, f"Expected 503 1000G EUR samples, got {len(d_lead_p)}"
    assert abs(r_prot - 0.24588032969508386) < 1e-9, f"Unexpected protein-allele LD r: {r_prot}"
    assert abs(r_prot + r_ld_ea) < 1e-9, f"LD sign orientation cross-check failed: r_prot={r_prot}, r_ld_ea={r_ld_ea}"

    sn = pd.read_csv(Path(DATA_DIR) / "snapshots" / "efemp1_wang_crosscheck_snapshot.tsv", sep="\t")
    order = ["R12_K11_HERING", "R13_K11_HERING", "PanUKB_K40", "R12_HERING_UNILATERAL", "R12_O15_LABOUR_LONG"]
    assert sorted(sn.dataset.unique().tolist()) == sorted(order)

    s11_pheno_key_map = {
        "R12_K11_HERING": "",
        "R13_K11_HERING": "",
        "PanUKB_K40": "",
        "R12_HERING_UNILATERAL": "HERING_UNILATERAL",
        "R12_O15_LABOUR_LONG": "O15_LABOUR_LONG",
    }
    rows = []
    for ds in order:
        g = sn[sn.dataset == ds].set_index("rsid")
        assert set(g.index) == {"rs3791679", "rs17278665"}
        L = g.loc["rs3791679"]
        S = g.loc["rs17278665"]
        bx = np.array([float(L.bx_prot), float(S.bx_prot)], dtype=float)
        bo = np.array([float(L.bo_prot), float(S.bo_prot)], dtype=float)
        seo = np.array([float(L.se_out), float(S.se_out)], dtype=float)

        bl = bo[0] / bx[0]; sel = seo[0] / abs(bx[0])
        bs = bo[1] / bx[1]; ses = seo[1] / abs(bx[1])

        b_rat = bo / bx
        se_rat = seo / np.abs(bx)
        w_ind = 1.0 / (se_rat ** 2)
        b_ind = float((w_ind * b_rat).sum() / w_ind.sum())
        se_ind = float(np.sqrt(1.0 / w_ind.sum()))
        Q_ind = float((w_ind * (b_rat - b_ind) ** 2).sum())

        R = np.array([[1.0, r_prot], [r_prot, 1.0]], dtype=float)
        V = R * np.outer(seo, seo)
        W = np.linalg.inv(V)
        b_gls = float((bx @ W @ bo) / (bx @ W @ bx))
        se_gls = float(np.sqrt(1.0 / (bx @ W @ bx)))
        res = bo - bx * b_gls
        Q_gls = float(res @ W @ res)
        Qp_gls = float(stats.chi2.sf(Q_gls, 1))

        low_conf = bool(str(L.low_conf_EUR).strip().lower() in ("true", "1", "yes")) or bool(
            str(S.low_conf_EUR).strip().lower() in ("true", "1", "yes"))

        rows.append(dict(
            dataset=ds, pheno_code=str(L.pheno_code), pheno_description=str(L.pheno_description),
            s11_pheno_key=s11_pheno_key_map[ds], n_cases=int(L.n_cases), n_controls=int(L.n_controls),
            total_n=int(L.n_cases) + int(L.n_controls), low_conf_EUR=low_conf,
            r_prot=r_prot, R2_prot=r_prot ** 2, n_eur_ld_samples=503,
            lead_beta=float(bl), lead_se=float(sel), lead_or=float(np.exp(bl)),
            lead_lo=float(np.exp(bl - Z975 * sel)), lead_hi=float(np.exp(bl + Z975 * sel)),
            lead_p=float(2 * stats.norm.sf(abs(bl / sel))),
            second_beta=float(bs), second_se=float(ses), second_or=float(np.exp(bs)),
            second_lo=float(np.exp(bs - Z975 * ses)), second_hi=float(np.exp(bs + Z975 * ses)),
            second_p=float(2 * stats.norm.sf(abs(bs / ses))),
            indep_ivw_beta=b_ind, indep_ivw_se=se_ind, indep_ivw_or=float(np.exp(b_ind)),
            indep_ivw_lo=float(np.exp(b_ind - Z975 * se_ind)), indep_ivw_hi=float(np.exp(b_ind + Z975 * se_ind)),
            indep_ivw_p=float(2 * stats.norm.sf(abs(b_ind / se_ind))), indep_ivw_Q=Q_ind, indep_ivw_Qp=float(stats.chi2.sf(Q_ind, 1)),
            gls_beta=b_gls, gls_se=se_gls, gls_or=float(np.exp(b_gls)),
            gls_lo=float(np.exp(b_gls - Z975 * se_gls)), gls_hi=float(np.exp(b_gls + Z975 * se_gls)),
            gls_p=float(2 * stats.norm.sf(abs(b_gls / se_gls))), gls_Q=Q_gls, gls_Qp=Qp_gls,
        ))

    out = pd.DataFrame(rows)
    assert len(out) == 5 and out.s11_pheno_key[out.s11_pheno_key != ""].nunique() == 2
    out.to_csv(OUT_DIR / "stage3d_efemp1_gls_crosscheck.tsv", sep="\t", index=False)
    print("EFEMP1 cross-cohort GLS cross-check written:", len(out), "datasets; r_prot =", round(r_prot, 6), flush=True)


if __name__ == "__main__":
    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parent / "lib"))
    from panel_spec import DATA_DIR as _DATA_DIR, OUT_DIR as _OUT_DIR
    run(_DATA_DIR, _OUT_DIR)
