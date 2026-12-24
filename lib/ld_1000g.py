import os, time, atexit
from pathlib import Path
import numpy as np
import pandas as pd
from pyliftover import LiftOver

from remote_tabix import RemoteTabix, remote_header

PKG = Path(__file__).resolve().parents[1]
DATA_REF = PKG / "data/ref"
VCF_URL = "https://1000genomes.s3.amazonaws.com/release/20130502/ALL.chr%s.phase3_shapeit2_mvncall_integrated_v5a.20130502.genotypes.vcf.gz"

_tb = {}
_lo = None
_eur = None
_eur_idx = {}


def _liftover():
    global _lo
    if _lo is None:
        chain = os.environ.get("HG_LIFTOVER_CHAIN", str(DATA_REF / "GRCh38_to_GRCh37.chain.gz"))
        _lo = LiftOver(chain)
    return _lo


def lift_region(chrom, start38, end38, flank=10000):
    lo = _liftover()
    c = str(chrom).replace("chr", "")
    s = lo.convert_coordinate(f"chr{c}", int(start38) - int(flank)) or []
    e = lo.convert_coordinate(f"chr{c}", int(end38) + int(flank)) or []
    sm = [x for x in s if str(x[0]).replace("chr", "") == c]
    em = [x for x in e if str(x[0]).replace("chr", "") == c]
    if not sm or not em:
        return None
    s0 = min(sm, key=lambda x: abs(int(x[1]) - (int(start38) - int(flank))))
    em_same = [x for x in em if str(x[0]) == str(s0[0])]
    if not em_same:
        return None
    span_expect = int(end38) - int(start38) + 2 * int(flank)
    e0 = min(em_same, key=lambda x: abs(abs(int(x[1]) - int(s0[1])) - span_expect))
    a, b = int(s0[1]), int(e0[1])
    lo_c, hi_c = min(a, b), max(a, b)
    if hi_c - lo_c > max(5 * span_expect, 25000000) or hi_c - lo_c < 0:
        return None
    return c, lo_c, hi_c


def get_tb(chrom, cache_dir=None):
    c = str(chrom).replace("chr", "")
    if c not in _tb:
        cd = cache_dir or os.environ.get("HG_CACHE_DIR")
        _tb[c] = RemoteTabix(VCF_URL % c, cache_dir=cd)
    return _tb[c]


def get_eur(chrom, cache_dir=None):
    global _eur
    if _eur is None:
        panel = pd.read_csv(DATA_REF / "1000G_phase3.panel", sep="\t")
        _eur = set(panel.loc[panel.super_pop == "EUR", "sample"].astype(str))
    c = str(chrom).replace("chr", "")
    if c not in _eur_idx:
        cd = cache_dir or os.environ.get("HG_CACHE_DIR")
        cached_idx = None
        if cd:
            hp = Path(cd) / f"eur_sample_idx_chr{c}.json"
            if hp.exists():
                import json as _json
                cached_idx = _json.loads(hp.read_text())
        if cached_idx is not None:
            _eur_idx[c] = cached_idx
        else:
            tb = get_tb(c, cache_dir)
            cols = remote_header(tb.url)
            samples = cols[9:]
            _eur_idx[c] = [i for i, s in enumerate(samples) if s in _eur]
            if cd:
                import json as _json
                Path(cd).mkdir(parents=True, exist_ok=True)
                (Path(cd) / f"eur_sample_idx_chr{c}.json").write_text(_json.dumps(_eur_idx[c]))
    return _eur_idx[c]


_DOS_CACHE = {}
_COVERED_IV = {}

_OFFLINE_LOADED = False
_QUERIED_SNAPSHOT_RIDS = set()
_REQUESTED_KEEP = set()
_SNAP_META = {"pos37": {}, "ref": {}, "alt": {}}


def _ld_parts_dir():
    d = os.environ.get("HG_LD_PARTS_DIR")
    if d:
        p = Path(d)
        p.mkdir(parents=True, exist_ok=True)
        return p
    return None


def _load_offline_ld():
    global _OFFLINE_LOADED
    if _OFFLINE_LOADED:
        return
    npz_path = Path(os.environ.get("HG_DATA_DIR", str(PKG / "data"))) / "ld_snapshot/dos_snapshot.npz"
    q_path = Path(os.environ.get("HG_DATA_DIR", str(PKG / "data"))) / "ld_snapshot/queried_rids.txt"
    if npz_path.exists() and q_path.exists():
        z = np.load(npz_path, allow_pickle=False)
        rids = z["rsid"]
        pos = z["pos37"]
        ref = z["ref"]
        alt = z["alt"]
        dos = z["dos"]
        for i in range(len(rids)):
            rid = str(rids[i])
            _DOS_CACHE[rid] = (int(pos[i]), chr(int(ref[i])), chr(int(alt[i])), dos[i].astype(np.float64))
        _QUERIED_SNAPSHOT_RIDS.update(x.strip() for x in q_path.read_text().split() if x.strip())
    _OFFLINE_LOADED = True


def _dump_parts():
    pd_dir = _ld_parts_dir()
    if pd_dir is None:
        return
    pid = os.getpid()
    try:
        if _DOS_CACHE:
            keys = sorted(_DOS_CACHE.keys())
            arr_rs = np.array(keys, dtype="U64")
            arr_pos = np.array([_DOS_CACHE[k][0] for k in keys], dtype=np.int64)
            arr_ref = np.array([ord(_DOS_CACHE[k][1][0]) for k in keys], dtype=np.uint8)
            arr_alt = np.array([ord(_DOS_CACHE[k][2][0]) for k in keys], dtype=np.uint8)
            arr_dos = np.vstack([np.rint(_DOS_CACHE[k][3]).astype(np.int8) for k in keys])
            np.savez_compressed(pd_dir / f"part_{pid}.npz", rsid=arr_rs, pos37=arr_pos, ref=arr_ref, alt=arr_alt, dos=arr_dos)
        if _REQUESTED_KEEP:
            (pd_dir / f"queried_{pid}.txt").write_text("\n".join(sorted(_REQUESTED_KEEP)) + "\n")
    except Exception as e:
        print("LD parts dump warning:", repr(e)[:120])


atexit.register(_dump_parts)



def _add_covered(c, gs, ge):
    ivs = sorted(_COVERED_IV.get(c, []) + [[int(gs), int(ge)]])
    merged = []
    for s, e in ivs:
        if not merged or s > merged[-1][1]:
            merged.append([s, e])
        else:
            merged[-1][1] = max(merged[-1][1], e)
    _COVERED_IV[c] = merged


def _uncovered_gaps(c, s0, e0):
    gaps = []
    cur = s0
    for qs, qe in _COVERED_IV.get(c, []):
        if qe <= cur:
            continue
        if qs >= e0:
            break
        if qs > cur:
            gaps.append((cur, min(qs, e0)))
        cur = max(cur, qe)
        if cur >= e0:
            break
    if cur < e0:
        gaps.append((cur, e0))
    # merge adjacent gaps separated by short stretches (<150 kb) to reduce HTTP round trips
    merged_gaps = []
    for gs, ge in gaps:
        if merged_gaps and gs - merged_gaps[-1][1] < 150000:
            merged_gaps[-1] = (merged_gaps[-1][0], ge)
        else:
            merged_gaps.append((gs, ge))
    return merged_gaps


def _parse_vcf_rows_all(raw_lines, idxs):
    max_j = (max(idxs) + 1) if idxs else 0
    for line in raw_lines:
        p1 = line.find("\t")
        pos_t = line.find("\t", p1 + 1)
        id_e = line.find("\t", pos_t + 1)
        rid = line[pos_t + 1:id_e]
        if not rid or rid == "." or rid in _DOS_CACHE:
            continue
        f = line.split("\t")
        ref = f[3].upper()
        alt = f[4].upper()
        if len(ref) != 1 or len(alt) != 1 or "," in alt:
            continue
        sf = f[9:]
        if len(sf) < max_j:
            continue
        dos = np.empty(len(idxs), dtype=np.int8)
        ok = True
        for k, j in enumerate(idxs):
            g = sf[j]
            colon = g.find(":")
            gt = g[:colon] if colon >= 0 else g
            if len(gt) != 3 or (gt[1] != "|" and gt[1] != "/"):
                ok = False
                break
            a = ord(gt[0]) - 48
            b = ord(gt[2]) - 48
            if a < 0 or a > 1 or b < 0 or b > 1:
                ok = False
                break
            dos[k] = a + b
        if ok:
            df = dos.astype(np.float64)
            if float(np.std(df)) > 1e-8:
                _DOS_CACHE[rid] = (int(f[1]), ref, alt, df)


def fetch_region_hg19(chrom, s37, e37, keep_ids=None, cache_dir=None):
    if keep_ids is not None:
        _REQUESTED_KEEP.update(str(x) for x in keep_ids)
    if os.environ.get("HG_LIVE_LD", "0") != "1" and keep_ids is not None:
        npz_p = Path(os.environ.get("HG_DATA_DIR", str(PKG / "data"))) / "ld_snapshot/dos_snapshot.npz"
        q_p = Path(os.environ.get("HG_DATA_DIR", str(PKG / "data"))) / "ld_snapshot/queried_rids.txt"
        if npz_p.exists() and q_p.exists():
            _load_offline_ld()
            keep_s = set(str(x) for x in keep_ids)
            if keep_s and keep_s.issubset(_QUERIED_SNAPSHOT_RIDS):
                return {rid: _DOS_CACHE[rid] for rid in keep_s if rid in _DOS_CACHE}
    c = str(chrom).replace("chr", "")
    tb = get_tb(c, cache_dir)
    idxs = get_eur(c, cache_dir)
    if len(idxs) < 400:
        raise RuntimeError(f"Too few EUR samples in 1000G header for chr{c}: {len(idxs)}")
    keep = set(str(x) for x in keep_ids) if keep_ids is not None else None
    s0_all, e0_all = int(s37), int(e37)
    gaps = _uncovered_gaps(c, s0_all, e0_all)
    for gs, ge in gaps:
        rows = tb.fetch(c, int(gs), int(ge))
        if not rows:
            raise RuntimeError(f"Empty 1000G fetch result for non-empty interval chr{c}:{gs}-{ge}")
        _parse_vcf_rows_all(rows, idxs)
        _add_covered(c, gs, ge)
    if keep is not None:
        return {rid: _DOS_CACHE[rid] for rid in keep if rid in _DOS_CACHE}
    return {}


def ld_for_ids(chrom, start38, end38, ids, flank=20000, cache_dir=None):
    lr = lift_region(chrom, start38, end38, flank=flank)
    if lr is None:
        return [], None, {}
    c37, s37, e37 = lr
    if str(c37).replace("chr", "") != str(chrom).replace("chr", ""):
        raise RuntimeError(f"Liftover chromosome mismatch for chr{chrom}: mapped to {c37}")
    reg = fetch_region_hg19(chrom, s37, e37, keep_ids=set(ids), cache_dir=cache_dir)
    present = [i for i in ids if i in reg]
    if not present:
        return [], None, {}
    X = np.vstack([reg[i][3] for i in present])
    meta = {i: reg[i][:3] for i in present}
    return present, X, meta



def invalidate_region(chrom, s37, e37):
    c = str(chrom).replace("chr", "")
    ivs = _COVERED_IV.get(c, [])
    if not ivs:
        return
    kept = []
    s0, e0 = int(s37), int(e37)
    for qs, qe in ivs:
        if qe <= s0 or qs >= e0:
            kept.append([qs, qe])
        else:
            if qs < s0:
                kept.append([qs, s0])
            if qe > e0:
                kept.append([e0, qe])
    _COVERED_IV[c] = kept


def ld_matrix(X):
    if X is None or len(X) == 0:
        return np.zeros((0, 0), dtype=np.float64)
    X = np.asarray(X, dtype=np.float64)
    if X.ndim != 2 or X.shape[1] < 100:
        raise ValueError(f"Invalid genotype matrix shape for LD: {X.shape}")
    col_mean = np.nanmean(X, axis=1, keepdims=True)
    col_mean = np.where(np.isfinite(col_mean), col_mean, 0.0)
    inds = np.where(np.isnan(X))
    if inds[0].size:
        X[inds] = np.take(col_mean[:, 0], inds[0])
    R = np.corrcoef(X)
    R = np.nan_to_num(R, nan=0.0)
    R = np.clip(R, -1.0, 1.0)
    np.fill_diagonal(R, 1.0)
    if not np.all(np.isfinite(R)):
        raise ValueError("Non-finite entries in LD correlation matrix")
    return R
