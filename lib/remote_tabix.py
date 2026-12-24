import os
import struct
import hashlib
import subprocess
import tempfile
import threading, time, urllib.request, zlib, signal, bisect
from pathlib import Path
from collections import OrderedDict
from contextlib import contextmanager
import pysam


def _parse_http_header_blocks(raw_text):
    blocks = []
    cur_status = None
    cur_hdrs = []
    for ln in raw_text.replace("\r\n", "\n").split("\n"):
        s_line = ln.rstrip("\r")
        if s_line.startswith("HTTP/"):
            if cur_status is not None:
                blocks.append((cur_status, cur_hdrs))
            parts = s_line.split()
            code = int(parts[1]) if len(parts) >= 2 and parts[1].isdigit() else None
            cur_status = code
            cur_hdrs = []
        elif ":" in s_line and cur_status is not None:
            k, v = s_line.split(":", 1)
            cur_hdrs.append((k.strip(), v.strip()))
        elif not s_line.strip():
            if cur_status is not None:
                blocks.append((cur_status, cur_hdrs))
                cur_status = None
                cur_hdrs = []
    if cur_status is not None:
        blocks.append((cur_status, cur_hdrs))
    return blocks

class _HardTimeout(Exception):
    pass


def _alarm_handler(signum, frame):
    raise _HardTimeout("hard wall-clock timeout")


@contextmanager
def _hard_wall(seconds):
    if threading.current_thread() is threading.main_thread() and hasattr(signal, "SIGALRM"):
        old_handler = signal.getsignal(signal.SIGALRM)
        signal.signal(signal.SIGALRM, _alarm_handler)
        signal.setitimer(signal.ITIMER_REAL, seconds)
        try:
            yield
        finally:
            signal.setitimer(signal.ITIMER_REAL, 0)
            signal.signal(signal.SIGALRM, old_handler)
    else:
        yield


class RemoteTabix:
    def __init__(self, url, cache_dir=None):
        self.url = url
        self.cache_dir = cache_dir
        self._lock = threading.RLock()
        self._loaded = False
        self._contigs = []
        self._ioff = {}
        self._c_col = 0
        self._p_col = 1
        self._file_bytes = None
        self._covers = []
        self._cache_bytes = 0

    def _index_path(self):
        cd = self.cache_dir or os.environ.get("HG_CACHE_DIR") or os.path.join(tempfile.gettempdir(), "hg_tabix_index")
        Path(cd).mkdir(parents=True, exist_ok=True)
        tag = hashlib.sha1(self.url.encode("utf-8")).hexdigest()[:16]
        base = self.url.rstrip("/").split("/")[-1] or "index"
        return Path(cd) / f"{tag}_{base}.tbi"

    def _remote_size(self):
        if self._file_bytes is not None and self._file_bytes > 1000000:
            return self._file_bytes
        self._load_index_locked()
        max_comp_off = 0
        for arr in self._ioff.values():
            nz = [x >> 16 for x in arr if x > 0]
            if nz:
                max_comp_off = max(max_comp_off, max(nz))
        last_err = "not attempted"
        for att in range(8):
            try:
                p = subprocess.run(
                    ["curl", "-sSL", "--range", "0-0", "-D", "-", "-o", os.devnull,
                     "--connect-timeout", "15", "--max-time", "60", self.url],
                    capture_output=True, text=True
                )
                if p.returncode != 0:
                    raise RuntimeError(f"curl rc={p.returncode} stderr={p.stderr[:120]!r}")
                raw_blocks = _parse_http_header_blocks(p.stdout)
                candidate_sizes = []
                for status_code, hdrs in raw_blocks:
                    if status_code not in (200, 206):
                        continue
                    found = None
                    for k, v in hdrs:
                        if k.lower() == "content-range" and "/" in v:
                            tail = v.rsplit("/", 1)[1].strip()
                            if tail.isdigit():
                                found = int(tail)
                        elif k.lower() == "content-length" and found is None and status_code == 200:
                            vv = v.strip()
                            if vv.isdigit():
                                found = int(vv)
                    if found is not None:
                        candidate_sizes.append(found)
                if not candidate_sizes:
                    raise RuntimeError(f"No 200/206 Content-Range size found in headers: {p.stdout[:200]!r}")
                fbytes = candidate_sizes[-1]
                if fbytes <= 1000000:
                    raise RuntimeError(f"Implausible remote size {fbytes} <= 1MB")
                if max_comp_off > 0 and fbytes <= max_comp_off:
                    raise RuntimeError(f"Remote size {fbytes} inconsistent with max index compressed offset {max_comp_off}")
                self._file_bytes = fbytes
                return fbytes
            except Exception as ex:
                last_err = str(ex)[:240]
                time.sleep(min(10.0, 1.0 + att * 1.5))
        raise RuntimeError(f"Could not determine remote file size for {self.url}: {last_err}")

    @staticmethod
    @staticmethod
    def _gunzip_all(buf):
        out = bytearray()
        while buf:
            d = zlib.decompressobj(16 + zlib.MAX_WBITS)
            out.extend(d.decompress(buf))
            if not d.eof:
                raise ValueError("Incomplete gzip stream: final block did not reach eof")
            buf = d.unused_data
        return bytes(out)

    def _download_tbi(self, idx_path):
        import uuid
        tmp = Path(str(idx_path) + f".{os.getpid()}.{uuid.uuid4().hex[:8]}.tmp")
        try:
            for att in range(5):
                r = subprocess.run(["curl", "-sS", "--fail", "--retry", "3", "--retry-all-errors", "--connect-timeout", "15", "--max-time", "180", "-o", str(tmp), self.url + ".tbi"], capture_output=True, text=True)
                if r.returncode == 0 and tmp.exists() and tmp.stat().st_size > 100:
                    os.replace(str(tmp), str(idx_path))
                    return
                time.sleep(1.5 + att * 2)
            raise RuntimeError(f"Failed to download tabix index for {self.url}: {r.stderr[:200]}")
        finally:
            if tmp.exists():
                try:
                    tmp.unlink()
                except Exception:
                    pass

    def _parse_tbi_bytes(self, raw):
        if raw[:4] != b"TBI\x01":
            raise ValueError("Invalid TBI magic")
        pos = 4
        n_ref, fmt, cs, cb, ce, meta, skip, l_nm = struct.unpack_from("<8i", raw, pos)
        pos += 32
        names_bytes = raw[pos:pos + l_nm]
        pos += l_nm
        names = [x.decode("utf-8", "replace") for x in names_bytes.rstrip(b"\x00").split(b"\x00") if x != b""]
        if len(names) != n_ref:
            raise ValueError(f"TBI contig count mismatch: {len(names)} vs {n_ref}")
        ioff_map = {}
        for r in range(n_ref):
            (n_bin,) = struct.unpack_from("<i", raw, pos)
            pos += 4
            if n_bin < 0 or n_bin > 5000000:
                raise ValueError(f"Invalid n_bin {n_bin}")
            for _ in range(n_bin):
                _, n_chunk = struct.unpack_from("<Ii", raw, pos)
                pos += 8 + 16 * n_chunk
            (n_intv,) = struct.unpack_from("<i", raw, pos)
            pos += 4
            arr = list(struct.unpack_from(f"<{n_intv}Q", raw, pos)) if n_intv else []
            pos += 8 * n_intv
            ioff_map[names[r]] = arr
        if pos != len(raw) and pos + 8 != len(raw):
            raise ValueError(f"TBI trailing byte mismatch: consumed {pos} of {len(raw)}")
        for nm, arr in ioff_map.items():
            for i in range(len(arr) - 1):
                if arr[i + 1] > 0 and arr[i] > arr[i + 1]:
                    raise ValueError("TBI linear index not monotonic")
        return names, (cs - 1), (cb - 1), ioff_map

    def _load_index_locked(self):
        if self._loaded:
            return
        idx_path = self._index_path()
        for attempt in range(2):
            if not idx_path.exists() or idx_path.stat().st_size < 100:
                self._download_tbi(idx_path)
            try:
                raw = self._gunzip_all(idx_path.read_bytes())
                contigs, c_col, p_col, ioff_map = self._parse_tbi_bytes(raw)
                self._contigs = contigs
                self._c_col = c_col
                self._p_col = p_col
                self._ioff = ioff_map
                self._loaded = True
                return
            except Exception:
                try:
                    idx_path.unlink()
                except Exception:
                    pass
        raise RuntimeError(f"Failed to parse tabix index for {self.url}")

    def _open_tbx(self):
        self._load_index_locked()
        return self

    def _close_tbx(self):
        pass

    def _resolve_name(self, chrom, tbx=None):
        self._load_index_locked()
        c = str(chrom)
        if c in self._ioff:
            return c
        c2 = c[3:] if c.startswith("chr") else "chr" + c
        if c2 in self._ioff:
            return c2
        return None

    @staticmethod
    def _filter_sort_rows(rows, beg0, end0):
        out = []
        seen = set()
        for l in rows:
            p1 = l.find("\t")
            if p1 <= 0:
                continue
            p2 = l.find("\t", p1 + 1)
            tok = l[p1 + 1:p2] if p2 > 0 else l[p1 + 1:]
            if not tok.isdigit():
                continue
            pos0 = int(tok) - 1
            if beg0 <= pos0 < end0 and l not in seen:
                seen.add(l)
                out.append(l)
        out.sort(key=lambda s: int(s.split("\t", 2)[1]))
        return out

    def _filter_with_cols(self, lines_bytes, nm, beg0, end0):
        max_col = max(self._c_col, self._p_col)
        out = []
        seen = set()
        nmb = nm.encode("utf-8")
        for lb in lines_bytes:
            parts = lb.split(b"\t", max_col + 1)
            if len(parts) <= max_col or parts[self._c_col] != nmb:
                continue
            ps = parts[self._p_col]
            if not ps.isdigit():
                continue
            pos0 = int(ps) - 1
            if beg0 <= pos0 < end0:
                s = lb.decode("utf-8")
                if s not in seen:
                    seen.add(s)
                    out.append(s)
        pcol = self._p_col
        out.sort(key=lambda s: int(s.split("\t", pcol + 1)[pcol]))
        return out

    @staticmethod
    def _slice_rows(entry, beg0, end0):
        positions, rows = entry[3], entry[4]
        lo = bisect.bisect_left(positions, beg0)
        hi = bisect.bisect_left(positions, end0)
        return list(rows[lo:hi])

    def _cache_put(self, nm, rb, re, rows):
        positions = [int(x.split("\t", self._p_col + 1)[self._p_col]) - 1 for x in rows]
        nbytes = sum(len(x.encode("utf-8")) + 64 for x in rows) + 8192
        self._covers.append((nm, rb, re, positions, rows, nbytes))
        self._cache_bytes += nbytes
        while len(self._covers) > 1 and (self._cache_bytes > 256000000 or len(self._covers) > 256):
            old = self._covers.pop(0)
            self._cache_bytes -= old[5]

    def _fetch_span_curl(self, nm, beg0, end0):
        ioff = self._ioff.get(nm, [])
        if not ioff or end0 <= beg0:
            return []
        n_intv = len(ioff)
        b0 = max(0, beg0 >> 14)
        b1 = min(n_intv - 1, max(b0, (end0 - 1) >> 14))
        if b0 >= n_intv:
            return []
        s_b = 0
        for j in range(b0, -1, -1):
            if ioff[j] > 0:
                s_b = ioff[j] >> 16
                break
        fbytes = self._remote_size()

        def _calc_eb(fb):
            for j in range(b1 + 1, n_intv):
                if ioff[j] > ioff[b1] and ioff[j] > 0:
                    cand = (ioff[j] >> 16) + 65536
                    if cand <= fb:
                        return cand
                    break
            return fb

        e_b = _calc_eb(fbytes)
        if e_b <= s_b:
            self._file_bytes = None
            fbytes = self._remote_size()
            e_b = _calc_eb(fbytes)
        if e_b <= s_b:
            raise RuntimeError(f"Invalid byte span [{s_b}, {e_b}) for {nm}:{beg0}-{end0}")
        req_bytes = e_b - s_b
        last_info = "not attempted"
        for att in range(7):
            try:
                p = subprocess.run(["curl", "-sS", "--fail", "--range", f"{s_b}-{e_b - 1}", "--connect-timeout", "15", "--max-time", "180", self.url], capture_output=True)
                got = p.stdout if p.returncode == 0 else b""
                if p.returncode != 0 or len(got) != req_bytes:
                    raise ValueError(f"curl rc={p.returncode}, got {len(got)} of {req_bytes} bytes, err={p.stderr[:100]!r}")
                out_b = []
                pos = 0
                nblocks = 0
                while pos < len(got):
                    rem = len(got) - pos
                    if rem < 18:
                        break
                    if got[pos:pos + 4] != b"\x1f\x8b\x08\x04" or got[pos + 12:pos + 14] != b"BC":
                        if rem < 65536:
                            break
                        raise ValueError(f"Non-BGZF header at offset {pos} (byte {s_b + pos}), head={got[pos:pos+8].hex()}")
                    bsize = struct.unpack_from("<H", got, pos + 16)[0] + 1
                    if bsize < 28 or bsize > 65536:
                        raise ValueError(f"Invalid BSIZE {bsize} at offset {pos}")
                    if rem < bsize:
                        break
                    chunk = got[pos:pos + bsize]
                    d = zlib.decompressobj(16 + zlib.MAX_WBITS)
                    dec = d.decompress(chunk)
                    if not d.eof or d.unused_data != b"" or len(dec) > 65536:
                        raise ValueError(f"BGZF block stream error at offset {pos} (eof={d.eof}, unused={len(d.unused_data)}, len={len(dec)})")
                    if struct.unpack("<I", chunk[-4:])[0] != len(dec):
                        raise ValueError(f"BGZF ISIZE mismatch at offset {pos}")
                    out_b.append(dec)
                    nblocks += 1
                    pos += bsize
                rows = self._filter_with_cols(b"".join(out_b).split(b"\n"), nm, beg0, end0)
                if end0 - beg0 > 200000 and len(rows) == 0 and (e_b - s_b) > 200000:
                    raise ValueError(f"Implausible 0-row result for {nm}:{beg0}-{end0} from {req_bytes} compressed bytes ({nblocks} blocks)")
                return rows
            except Exception as ex:
                last_info = str(ex)[:300]
                if att < 6:
                    time.sleep(min(15.0, 1.5 + att * 2.5))
        raise RuntimeError(f"curl range fetch failed after 7 attempts for {nm}:{beg0}-{end0} [{s_b}, {e_b}): {last_info}")

    def _get_block(self, nm, cbeg, cend):
        for e in reversed(self._covers):
            if e[0] == nm and e[1] <= cbeg and cend <= e[2]:
                return self._slice_rows(e, cbeg, cend)
        rows = self._fetch_span_curl(nm, cbeg, cend)
        self._cache_put(nm, cbeg, cend, rows)
        return rows

    def _fetch_locked(self, nm, rb, re):
        max_block = 400000
        if re - rb <= max_block:
            return self._get_block(nm, rb, re)
        out = []
        cur = rb
        while cur < re:
            nxt = min(re, cur + max_block)
            out.extend(self._get_block(nm, cur, nxt))
            cur = nxt
        return self._filter_sort_rows(out, rb, re)

    def fetch(self, chrom, beg0, end0):
        beg0, end0 = int(beg0), int(end0)
        if end0 <= beg0:
            return []
        with self._lock:
            self._load_index_locked()
            nm = self._resolve_name(chrom)
            if nm is None:
                return []
            for e in reversed(self._covers):
                if e[0] == nm and e[1] <= beg0 and end0 <= e[2]:
                    return self._slice_rows(e, beg0, end0)
            if end0 - beg0 <= 5000:
                rb = max(0, beg0 - 20000)
                re = end0 + 20000
                rows = self._fetch_span_curl(nm, rb, re)
                self._cache_put(nm, rb, re, rows)
                for e in reversed(self._covers):
                    if e[0] == nm and e[1] == rb and e[2] == re:
                        return self._slice_rows(e, beg0, end0)
                return [x for x in rows if beg0 <= int(x.split("\t", self._p_col + 1)[self._p_col]) - 1 < end0]
            rows = self._fetch_locked(nm, beg0, end0)
            return rows

    def close(self):
        with self._lock:
            self._covers = []
            self._cache_bytes = 0


def remote_header(url):
    fetched = 0
    total_buf = bytearray()
    last = None
    for attempt in range(5):
        try:
            fetched, total_buf = 0, bytearray()
            for step in range(32):
                req = urllib.request.Request(url, headers={"Range": f"bytes={fetched}-{fetched + 524287}", "Accept-Encoding": "identity", "Connection": "close"})
                with _hard_wall(30.0):
                    with urllib.request.urlopen(req, timeout=20) as resp:
                        raw = resp.read()
                if not raw:
                    break
                total_buf.extend(raw)
                fetched += len(raw)
                try:
                    txt = zlib.decompressobj(16 + zlib.MAX_WBITS).decompress(bytes(total_buf)).decode("utf-8", errors="replace")
                except Exception:
                    txt = ""
                lines = txt.split("\n")
                for ln in lines:
                    if ln.startswith("#CHROM"):
                        return ln.rstrip("\n").split("\t")
                if len(total_buf) > 32 * 1048576:
                    break
            raise RuntimeError("Header line #CHROM not found in first bytes")
        except Exception as e:
            last = e
            time.sleep(1.5 + attempt * 2)
    raise RuntimeError(f"remote_header failed for {url}: {last}")


class TabixReader:
    def __init__(self, local_path, remote_url=None, cache_dir=None):
        self.local_path = Path(local_path) if local_path else None
        self.remote_url = remote_url
        self.cache_dir = cache_dir
        self._tb = None
        self._rt = None
        self._h = None
        self._io_lock = threading.RLock()

    def _ensure(self):
        if self._tb is not None or self._rt is not None:
            return
        if self.local_path is not None and self.local_path.exists():
            self._tb = pysam.TabixFile(str(self.local_path))
            hdr = self._tb.header
            self._h = {c.lstrip("#").lower(): i for i, c in enumerate(hdr[0].split("\t"))} if hdr else {}
        else:
            if not self.remote_url:
                raise FileNotFoundError(f"Local tabix missing and no remote URL: {self.local_path}")
            self._rt = RemoteTabix(self.remote_url, cache_dir=self.cache_dir)
            self._h = {c.lstrip("#").lower(): i for i, c in enumerate(remote_header(self.remote_url))}

    @property
    def header_map(self):
        with self._io_lock:
            self._ensure()
            return dict(self._h)

    def _raw_fetch(self, chrom, beg0, end0):
        last = None
        for att in range(6):
            try:
                if self._tb is not None:
                    return list(self._tb.fetch(str(chrom), int(beg0), int(end0)))
                return self._rt.fetch(str(chrom), int(beg0), int(end0))
            except Exception as e:
                last = e
                time.sleep(1.2 * (att + 1))
        raise RuntimeError(f"Tabix fetch failed for {self.local_path or self.remote_url} {chrom}:{beg0}-{end0}: {last}")

    def fetch(self, chrom, beg0, end0):
        chrom = str(chrom)
        beg0, end0 = int(beg0), int(end0)
        if end0 - beg0 > 4 or end0 - beg0 <= 0:
            with self._io_lock:
                self._ensure()
                return self._raw_fetch(chrom, beg0, end0)
        wb, we = max(0, beg0 - 20000), end0 + 20000
        with self._io_lock:
            self._ensure()
            if not hasattr(self, "_rcache"):
                self._rcache = OrderedDict()
            hit_key = None
            for (ck, cb, ce) in self._rcache.keys():
                if ck == chrom and cb <= beg0 and end0 <= ce:
                    hit_key = (ck, cb, ce)
                    break
            if hit_key is None:
                rows = self._raw_fetch(chrom, wb, we)
                by_pos = {}
                for ln in rows:
                    f = ln.split("\t", 3)
                    if len(f) >= 2 and f[1].isdigit():
                        by_pos.setdefault(int(f[1]) - 1, []).append(ln)
                win = (max(0, beg0 - 20000), end0 + 20000, by_pos)
                self._rcache[(chrom, win[0], win[1])] = win
                while len(self._rcache) > 256:
                    self._rcache.popitem(last=False)
            else:
                self._rcache.move_to_end(hit_key)
                win = self._rcache[hit_key]
            out = []
            for pos0 in range(beg0, end0):
                out.extend(win[2].get(pos0, []))
            return out

    def close(self):
        with self._io_lock:
            if self._tb is not None:
                self._tb.close()
            self._tb = None
            self._rt = None

