import os, sys, time, threading, urllib.request, zlib
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent / "lib"))
from panel_spec import DATA_DIR, OUT_DIR
from rep_maps import ICD_PANUKB

S3 = "https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_flat_files/"
O63_ITEM = (("EFEMP1", "pos"), ("icd10-O63-both_sexes", "O63 prolonged labour (long labour proxy)"))


def bh(p):
    p = np.asarray(p, dtype=float)
    n = p.size
    order = np.argsort(p, kind="mergesort")
    q = np.empty(n)
    ranked = p[order] * n / np.arange(1, n + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    q[order] = np.minimum(1.0, ranked)
    return q


def summarise_rows(recs, sym, role, stem, desc, r12):
    b12 = r12.loc[(sym, role), "beta"] if (sym, role) in r12.index else np.nan
    p12 = r12.loc[(sym, role), "p"] if (sym, role) in r12.index else np.nan
    d = pd.DataFrame(recs)
    if len(d) == 0:
        return dict(symbol=sym, role=role, panukb=stem, endpoint=desc, k=0, beta_r12=b12, p_r12=p12)
    be = d.beta_exp.to_numpy(dtype=float)
    bo = d.beta_eur.to_numpy(dtype=float)
    seo = d.se_eur.to_numpy(dtype=float)
    w = 1.0 / seo ** 2
    beta = float(np.sum(w * be * bo) / np.sum(w * be ** 2))
    se = float(np.sqrt(1.0 / np.sum(w * be ** 2)))
    z = beta / se
    p = float(2 * stats.norm.sf(abs(z)))
    Q = float(np.sum(w * (bo - beta * be) ** 2))
    Qp = float(stats.chi2.sf(Q, len(d) - 1)) if len(d) > 1 else np.nan
    return dict(symbol=sym, role=role, panukb=stem, endpoint=desc, k=len(d),
                beta_r12=b12, p_r12=p12, beta_panukb=beta, se_panukb=se, p_panukb=p, z_panukb=z,
                Q=Q, Qp=Qp, same_dir=bool(np.sign(beta) == np.sign(b12)),
                sign_conc=float(np.mean(np.sign(bo) == np.sign(be))))


def finalize(r):
    r = pd.DataFrame(r)
    r["rep_sig"] = (r.same_dir == True) & (r.p_panukb < 0.05)
    mask = r.p_panukb.notna()
    r["q_bh"] = np.nan
    if mask.sum() > 0:
        r.loc[mask, "q_bh"] = bh(r.loc[mask, "p_panukb"].values)
    return r


def run_offline():
    snap = pd.read_csv(DATA_DIR / "snapshots/panukb_snp_estimates.tsv.gz", sep="\t")
    r12 = pd.read_csv(OUT_DIR / "stage2_mr_results.tsv", sep="\t")
    r12 = r12[r12.set == "P5e8_r205"].set_index(["symbol", "role"])

    def one(items):
        out = []
        for (sym, role), (stem, desc) in items:
            sub = snap[(snap.symbol == sym) & (snap.role == role) & (snap.panukb == stem)]
            recs = sub[["rsid", "beta_exp", "se_exp", "beta_eur", "se_eur"]].to_dict("records")
            out.append(summarise_rows(recs, sym, role, stem, desc, r12))
        return finalize(out)

    r17 = one(list(ICD_PANUKB.items()))
    r17.to_csv(OUT_DIR / "stage4b_panukb_replication.tsv", sep="\t", index=False)
    o63 = one([O63_ITEM])
    o63.to_csv(OUT_DIR / "stage4c_efemp1_labour_summary.tsv", sep="\t", index=False)
    n_bh = int((r17.q_bh < 0.05).sum())
    print(f"Pan-UKB (offline SNP snapshot) initial 17 mappings: {len(r17)} rows, nominal rep_sig {int(r17.rep_sig.sum())}, BH q<0.05 {n_bh}; O63 exploratory rep_sig={bool(o63.rep_sig.iloc[0])} (not used in gating)", flush=True)


def run_live():
    from pyliftover import LiftOver
    from remote_tabix import RemoteTabix
    lo = LiftOver(str(DATA_DIR / "ref/GRCh38_to_GRCh37.chain.gz"))
    _tb, _hdr, _lock = {}, {}, threading.Lock()

    def get_header(stem):
        with _lock:
            if stem in _hdr:
                return _hdr[stem]
        for attempt in range(6):
            try:
                req = urllib.request.Request(S3 + stem + ".tsv.bgz", headers={"Range": "bytes=0-150000", "Accept-Encoding": "identity"})
                raw = urllib.request.urlopen(req, timeout=60).read()
                d = zlib.decompressobj(16 + zlib.MAX_WBITS)
                out = d.decompress(raw)
                cols = out.split(b"\n")[0].decode().split("\t")
                hmap = {c: i for i, c in enumerate(cols)}
                with _lock:
                    _hdr[stem] = hmap
                return hmap
            except Exception:
                time.sleep(3)
        raise RuntimeError("header fetch failed: " + stem)

    def get_tb(stem):
        with _lock:
            if stem not in _tb:
                _tb[stem] = RemoteTabix(S3 + stem + ".tsv.bgz", cache_dir=str(OUT_DIR / "cache_tbi"))
            return _tb[stem]

    def fetch(stem, chrom37, pos37):
        for attempt in range(5):
            try:
                it = get_tb(stem).fetch(str(chrom37), int(pos37) - 1, int(pos37))
                for line in it:
                    f = line.rstrip("\n").split("\t")
                    if len(f) > 3 and int(f[1]) == int(pos37):
                        return f
                return None
            except Exception:
                with _lock:
                    _tb.pop(stem, None)
                time.sleep(2 + attempt * 2)
        return None

    sm_r12 = pd.read_csv(OUT_DIR / "stage2_mr_results.tsv", sep="\t")
    sm_r12 = sm_r12[sm_r12.set == "P5e8_r205"].set_index(["symbol", "role"])

    def run_mapping(items):
        rows = []
        for (sym, role), meta_icd in items:
            stem, desc = meta_icd
            ins = pd.read_csv(OUT_DIR / "stage2_instruments" / f"{sym}.tsv", sep="\t")
            ins = ins[ins.set == "P5e8_r205"]
            h = get_header(stem)
            get_tb(stem)
            recs = []
            for r in ins.itertuples(index=False):
                lr = lo.convert_coordinate("chr" + str(r.Chrom).replace("chr", ""), int(r.Pos))
                if not lr:
                    continue
                lc = (lr[0][0].replace("chr", ""), int(lr[0][1]))
                f = fetch(stem, lc[0], lc[1])
                if f is None:
                    continue
                ref, alt = f[2].upper(), f[3].upper()
                ea, oa = str(r.effectAllele).upper(), str(r.otherAllele).upper()
                if alt == ea and ref == oa:
                    sg = 1.0
                elif ref == ea and alt == oa:
                    sg = -1.0
                else:
                    continue
                try:
                    b_eur = float(f[h["beta_EUR"]]); se_eur = float(f[h["se_EUR"]])
                except Exception:
                    continue
                if not (np.isfinite(b_eur) and np.isfinite(se_eur)) or se_eur <= 0:
                    continue
                recs.append(dict(rsid=r.rsid, beta_exp=float(r.Beta), beta_eur=sg * b_eur, se_eur=se_eur))
            rows.append(summarise_rows(recs, sym, role, stem, desc, sm_r12))
        return finalize(rows)

    run_mapping(list(ICD_PANUKB.items())).to_csv(OUT_DIR / "stage4b_panukb_replication.tsv", sep="\t", index=False)
    run_mapping([O63_ITEM]).to_csv(OUT_DIR / "stage4c_efemp1_labour_summary.tsv", sep="\t", index=False)


if os.environ.get("HG_LIVE_FETCH", "0") == "1":
    run_live()
else:
    run_offline()
