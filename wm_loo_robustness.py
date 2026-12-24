import hashlib
import numpy as np
import pandas as pd
from scipy import stats

SETS = [("P5e8_r205", "main"), ("P5e8_r2_01", "ld_r2_01"), ("P1e4_r205", "p_1e4"), ("P1e4_r2_01", "p_1e4_r2_01")]
B_BOOT = 10000


def wmedian(b, se):
    order = np.argsort(b)
    b = b[order]
    w = (1.0 / se ** 2)[order]
    s = np.cumsum(w) / w.sum()
    p = s - 0.5 * w / w.sum()
    i = np.searchsorted(p, 0.5)
    if i <= 0:
        return float(b[0])
    if i >= len(b):
        return float(b[-1])
    return float(np.interp(0.5, p[i - 1:i + 1], [b[i - 1], b[i]]))


def _wmedian_boot_idx(b, se, idx):
    k = b.shape[0]
    bmat = b[idx]
    wmat = (1.0 / (se ** 2))[idx]
    order = np.argsort(bmat, axis=1)
    bs = np.take_along_axis(bmat, order, axis=1)
    ws = np.take_along_axis(wmat, order, axis=1)
    tot = ws.sum(axis=1, keepdims=True)
    cum = np.cumsum(ws, axis=1) / tot
    p = cum - 0.5 * ws / tot
    i = (p < 0.5).sum(axis=1)
    i_hi = np.clip(i, 1, k - 1)
    rows = np.arange(idx.shape[0])
    p0, p1 = p[rows, i_hi - 1], p[rows, i_hi]
    b0, b1 = bs[rows, i_hi - 1], bs[rows, i_hi]
    out = np.where(p1 == p0, b0, b0 + (0.5 - p0) * (b1 - b0) / (p1 - p0))
    out = np.where(i <= 0, bs[:, 0], np.where(i >= k, bs[:, -1], out))
    return out


def wmedian_boot(b, se, n_boot, seed):
    k = len(b)
    if k == 1:
        return np.full(n_boot, float(b[0]))
    rng = np.random.default_rng(int(seed))
    idx = rng.integers(0, k, size=(n_boot, k))
    return _wmedian_boot_idx(b, se, idx)

def run(OUT_DIR):
    ir = pd.read_csv(OUT_DIR / "stage6_instrument_robustness.tsv", sep="\t")
    mr = pd.read_csv(OUT_DIR / "stage2_mr_results.tsv", sep="\t")
    hd_all = pd.read_csv(OUT_DIR / "stage2_harmonised.tsv", sep="\t")
    mrs = {(r.symbol, r.role, r.endpoint, r.set): r for r in mr.itertuples(index=False)}

    rng_check = np.random.default_rng(12345)
    for kk in (2, 3, 5, 11, 23):
        b_test = rng_check.normal(size=kk)
        se_test = rng_check.uniform(0.05, 0.5, size=kk)
        idx_test = rng_check.integers(0, kk, size=(200, kk))
        vec = _wmedian_boot_idx(b_test, se_test, idx_test)
        scal = np.array([wmedian(b_test[ix], se_test[ix]) for ix in idx_test])
        assert np.max(np.abs(vec - scal)) < 1e-12
    assert float(np.max(np.abs(wmedian_boot(b_test, se_test, 50, 1) - wmedian_boot(b_test, se_test, 50, 1)))) < 1e-15
    rows = []
    max_wm_err = 0.0
    max_loo_err = 0.0
    for r in ir.itertuples(index=False):
        sym, role, ep = r.symbol, r.role, r.pheno
        rec = dict(symbol=sym, role=role, pheno=ep)
        for st, tag in SETS:
            ro = hd_all[(hd_all.symbol == sym) & (hd_all.role == role) & (hd_all.pheno == ep) & (hd_all.set == st)]
            ro = ro.drop_duplicates("rsid")
            k = len(ro)
            q = mrs.get((sym, role, ep, st))
            if k == 0:
                for sfx in ["beta", "se", "p", "ci_low", "ci_high"]:
                    rec[f"wm_{tag}_{sfx}"] = np.nan
                rec[f"loo_ivw_{tag}_min"] = np.nan
                rec[f"loo_ivw_{tag}_max"] = np.nan
                rec[f"k_{tag}_wm"] = 0
                continue
            b = ro.ratio.to_numpy(dtype=float)
            se = ro.se_ratio.to_numpy(dtype=float)
            wm = wmedian(b, se)
            if q is not None:
                err = abs(wm - float(q.beta_wm))
                max_wm_err = max(max_wm_err, err)
                assert err < 1e-12, f"WM mismatch {sym} {role} {st}: {wm} vs {q.beta_wm}"
            seed = int(hashlib.sha256(f"{sym}|{role}|{ep}|{st}|v9wm".encode("utf-8")).hexdigest()[:16], 16)
            if k >= 2:
                boots = wmedian_boot(b, se, B_BOOT, seed)
                se_wm = float(np.std(boots, ddof=1))
                loo = []
                w_full = 1.0 / (se ** 2)
                for j in range(k):
                    wj = w_full.copy()
                    wj[j] = 0.0
                    wj = wj / wj.sum()
                    loo.append(float((b * wj).sum()))
                lo_min, lo_max = min(loo), max(loo)
                if q is not None and pd.notna(q.loo_min):
                    lerr = max(abs(lo_min - float(q.loo_min)), abs(lo_max - float(q.loo_max)))
                    max_loo_err = max(max_loo_err, lerr)
                    assert lerr < 1e-12, f"LOO IVW mismatch {sym} {role} {st}: {lerr}"
            else:
                se_wm = float(se[0])
                lo_min, lo_max = np.nan, np.nan
            p_wm = float(2 * stats.norm.sf(abs(wm / se_wm)))
            rec[f"k_{tag}_wm"] = int(k)
            rec[f"wm_{tag}_beta"] = float(wm)
            rec[f"wm_{tag}_se"] = float(se_wm)
            rec[f"wm_{tag}_p"] = p_wm
            rec[f"wm_{tag}_ci_low"] = float(wm - 1.96 * se_wm)
            rec[f"wm_{tag}_ci_high"] = float(wm + 1.96 * se_wm)
            rec[f"loo_ivw_{tag}_min"] = lo_min
            rec[f"loo_ivw_{tag}_max"] = lo_max
        rows.append(rec)

    df = pd.DataFrame(rows)
    assert len(df) == len(ir) == 24
    out_path = OUT_DIR / "stage6_wm_loo.tsv"
    df.to_csv(out_path, sep="\t", index=False)
    print(f"WM/LOO robustness table written: {df.shape}; max|wm diff vs stage2_mr_results|={max_wm_err:.2e}; max LOO IVW err={max_loo_err:.2e}", flush=True)


if __name__ == "__main__":
    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parent / "lib"))
    from panel_spec import OUT_DIR as _OUT_DIR
    run(_OUT_DIR)
