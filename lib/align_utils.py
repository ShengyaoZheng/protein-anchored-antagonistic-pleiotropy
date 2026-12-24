import numpy as np
from scipy import stats

COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}
R12_BASE = "https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/"
R13_BASE = "https://storage.googleapis.com/finngen-public-data-r13/summary_stats/"


def is_palindromic(a, b):
    s = {str(a).upper(), str(b).upper()}
    return s == {"A", "T"} or s == {"C", "G"}


def align_sign(ea, oa, ref, alt):
    ea, oa, ref, alt = str(ea).upper(), str(oa).upper(), str(ref).upper(), str(alt).upper()
    if len(ea) != 1 or len(oa) != 1:
        return 0
    if alt == ea and ref == oa:
        return 1
    if ref == ea and alt == oa:
        return -1
    return 0


def sign_eq_a1(sign_allele):
    return 1 if sign_allele else -1


def ivw_estimate(be, bo, se_o):
    be = np.asarray(be, dtype=float)
    bo = np.asarray(bo, dtype=float)
    se_o = np.asarray(se_o, dtype=float)
    ok = np.isfinite(be) & np.isfinite(bo) & np.isfinite(se_o) & (se_o > 0) & (be != 0)
    be, bo, se_o = be[ok], bo[ok], se_o[ok]
    k = len(be)
    if k == 0:
        return dict(k=0)
    w = (be / se_o) ** 2
    ratio = bo / be
    b = float(np.sum(w * ratio) / np.sum(w))
    se_fe = float(np.sqrt(1.0 / np.sum(w)))
    Q = float(np.sum(w * (ratio - b) ** 2))
    df = k - 1
    Qp = float(stats.chi2.sf(Q, df)) if df > 0 else float("nan")
    I2 = float(max(0.0, (Q - df) / Q) * 100) if (k > 1 and Q > 0) else 0.0
    phi = max(1.0, Q / df) if df > 0 else 1.0
    se_re = float(se_fe * np.sqrt(phi))
    return dict(k=k, beta=b, se=se_fe, p=float(2 * stats.norm.sf(abs(b / se_fe))),
                se_re=se_re, p_re=float(2 * stats.norm.sf(abs(b / se_re))),
                ci_low=b - 1.959963984540054 * se_fe, ci_high=b + 1.959963984540054 * se_fe,
                Q=Q, Qdf=df, Qp=Qp, I2=I2, n_pos=int((ratio > 0).sum()))


def parse_bool(x):
    if isinstance(x, (bool, np.bool_)):
        return bool(x)
    return str(x).strip().upper() in ("TRUE", "1", "1.0", "T", "YES")
