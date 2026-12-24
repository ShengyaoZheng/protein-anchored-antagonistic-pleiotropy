import os
import threading
import numpy as np
import pandas as pd
from remote_tabix import TabixReader
from panel_spec import DATA_DIR, R12_RELEASE, R12_URL_BASE, R13_RELEASE, R13_URL_BASE, ANALYSIS_ROOT

_lock = threading.Lock()
_readers = {}
_snap_dfs = {}


class SnapshotReader:
    def __init__(self, df, fallback_reader=None, pheno=None):
        self.df = df
        self.fallback_reader = fallback_reader
        self.pheno = pheno
        self.header_map = {"#chrom": 0, "pos": 1, "ref": 2, "alt": 3, "beta": 4, "sebeta": 5, "pval": 6, "af_alt": 7}

    def fetch(self, chrom, start, end):
        if self.df is None or len(self.df) == 0:
            if self.fallback_reader is not None:
                return self.fallback_reader.fetch(chrom, start, end)
            return []
        sub = self.df[(self.df.pos >= int(start)) & (self.df.pos <= int(end) + 1)]
        if len(sub) == 0 and self.fallback_reader is not None:
            rows = self.fallback_reader.fetch(chrom, start, end)
            h = self.fallback_reader.header_map
            bcol = "beta" if "beta" in h else "sebeta"
            scol = "sebeta" if "sebeta" in h else "se"
            pcol = "pval" if "pval" in h else "p"
            out = []
            for line in rows:
                f = line.rstrip("\n").split("\t")
                af = f[h["af_alt"]] if "af_alt" in h and h["af_alt"] < len(f) else "nan"
                pv = f[h[pcol]] if pcol in h else "nan"
                out.append(f"{chrom}\t{f[1]}\t{f[2]}\t{f[3]}\t{f[h[bcol]]}\t{f[h[scol]]}\t{pv}\t{af}\n")
            return out
        return [f"{chrom}\t{r.pos}\t{r.ref}\t{r.alt}\t{r.beta}\t{r.se}\t{r.p}\t{r.af_alt}\n" for r in sub.itertuples(index=False)]


def _get_snap_reader(tag, pheno):
    key = (tag, pheno)
    if key not in _snap_dfs:
        path = DATA_DIR / "snapshots/r12_deep_outcomes.tsv.gz"
        df_all = pd.read_csv(path, sep="\t", dtype=str) if path.exists() else pd.DataFrame()
        df_all["pos"] = pd.to_numeric(df_all["pos"], errors="coerce")
        df_all = df_all.dropna(subset=["pos"])
        df_all["pos"] = df_all["pos"].astype(int)
        sub = df_all[df_all.pheno == pheno].copy()
        sub = sub.sort_values("pos").reset_index(drop=True)
        _snap_dfs[key] = sub
    return _snap_dfs[key]


def _get_reader(release, url_base, tag, pheno):
    key = (tag, pheno)
    with _lock:
        if key not in _readers:
            fn = f"finngen_{tag}_{pheno}.gz"
            lp = (release / fn) if str(release) else None
            url = url_base + fn
            _readers[key] = TabixReader(lp, remote_url=url, cache_dir=str(ANALYSIS_ROOT / "out/cache_tbi"))
        return _readers[key]


def get_r12(pheno, chrom):
    snap_path = DATA_DIR / "snapshots/r12_deep_outcomes.tsv.gz"
    if os.environ.get("HG_LIVE_R12", "0") != "1" and snap_path.exists():
        sub = _get_snap_reader("R12", pheno)
        fb = None
        if os.environ.get("HG_DISABLE_LIVE_FALLBACK", "0") != "1":
            fb = _get_reader(R12_RELEASE, R12_URL_BASE, "R12", pheno)
        return SnapshotReader(sub, fallback_reader=fb, pheno=pheno)
    return _get_reader(R12_RELEASE, R12_URL_BASE, "R12", pheno)


def get_r13(pheno):
    return _get_reader(R13_RELEASE, R13_URL_BASE, "R13", pheno)


def fetch_fg_row(reader, pheno, chrom, pos):
    h = reader.header_map
    lines = reader.fetch(str(chrom).replace("chr", ""), int(pos) - 1, int(pos))
    for line in lines:
        f = line.rstrip("\n").split("\t")
        if int(f[1]) != int(pos):
            continue
        ref, alt = f[2].upper(), f[3].upper()
        bcol = "beta" if "beta" in h else "sebeta"
        scol = "sebeta" if "sebeta" in h else "se"
        pcol = "pval" if "pval" in h else "p"
        try:
            bo = float(f[h[bcol]])
            seo = float(f[h[scol]])
            pv = float(f[h[pcol]]) if pcol in h else float("nan")
            af = float(f[h["af_alt"]]) if "af_alt" in h else float("nan")
        except (ValueError, KeyError, IndexError) as e:
            raise ValueError(f"Malformed FinnGen row at {chrom}:{pos}: {line[:80]}") from e
        if not np.isfinite(bo) or not np.isfinite(seo) or seo <= 0:
            continue
        return dict(ref=ref, alt=alt, beta_out=bo, se_out=seo, p_out=pv, af_alt=af)
    return None


def align_outcome_row(row, ea, oa):
    if row is None:
        return None
    ea, oa = str(ea).upper(), str(oa).upper()
    ref, alt = row["ref"], row["alt"]
    if alt == ea and ref == oa:
        sg = 1.0
        eaf = row["af_alt"]
    elif ref == ea and alt == oa:
        sg = -1.0
        eaf = 1.0 - row["af_alt"]
    else:
        return None
    eaf = eaf if (eaf == eaf and 0.0 <= eaf <= 1.0) else float("nan")
    return dict(beta_out=sg * row["beta_out"], se_out=row["se_out"], p_out=row["p_out"], eaf_out=eaf)
