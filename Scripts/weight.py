#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""MACO contact weight.

This module is the estimator in the Methods. A counted, undirected
Hi-C graph goes in, and two contact lists come out.

Degree. n_ij is the number of Hi-C read pairs that link contigs i
and j. The degree k_i is the number of read pairs that link contig
i to any other contig. The degree-normalized contact is

    Z_ij = n_ij / sqrt(k_i * k_j)

and is 0 when no read pair links the two contigs. It is stored as
z and written to degree_normalized_contacts.npz.

Markers. P is the one-step transition on Z,

    P_ij = Z_ij / R_i,    R_i = sum_{l != i} Z_il.

A marker found on fewer than two contigs is omitted from c. A
carrier of marker m is assigned to itself, with alpha_m(i) = i and
S_m(i) = 1. Any other contig is assigned to the carrier one step
is most likely to reach, and keeps that probability. Ties keep the
earlier carrier. A contig with no contact to a carrier has
S_m(i) = 0. The two contigs conflict on m when both assignments
land and the carriers differ,

    p_m(i, j) = S_m(i) * S_m(j) * 1{alpha_m(i) != alpha_m(j)}.

c_ij sums p_m over markers and is the expected number of conflicts.
The marker-adjusted strength is M_ij = Z_ij * exp(-c_ij).

Composition. A tetranucleotide and its reverse complement are one
feature, which gives 136 features. The frequency of each feature
is centered on the contigs that carry any marker, including a
marker found on one contig, and divided by its standard deviation
over all contigs. Each contig vector is then scaled to unit length.
s_ij is the cosine of the two vectors. The agreement is
u_ij = max(s_ij, 0)^3. On the observed contacts, those with
Z_ij > 0,

    h_ij = (u_ij - mean(u)) / sd(u),
    t_ij = sigma * h_ij,
    sigma = 1.4826 * MAD(ln M).

The constant 1.4826 is 1 / Phi^{-1}(0.75), so sigma is the robust
standard deviation of ln M. A tied agreement or a tied scale gives
t_ij = 0.

Ligation support. The shared-partner support rho_ij is the cosine
of the raw-count profiles, with self-contacts omitted, so only
third contigs enter the inner product. The direct support is
psi_ij = 1 - exp(-Z_ij), the Poisson probability that a count with
mean Z_ij is positive. The ligation support is the larger of the
two, theta_ij = max(rho_ij, psi_ij).

Weight. The final contact weight applies the composition factor to
the marker-adjusted strength as far as the ligations support it,

    w_ij = M_ij * exp(theta_ij * t_ij)
         = Z_ij * exp(theta_ij * t_ij - c_ij)

when Z_ij > 0 and theta_ij * t_ij > c_ij, and is 0 otherwise.
A contact is retained only when the sequence evidence raises Z_ij.
w is written to final_contacts.npz. Binning reads only that file.
"""

from __future__ import annotations

import gzip
import os
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy import sparse

from utils import MacoError, fmt_int, fmt_real, log_field, log_title


EPS = 1e-12


@dataclass
class MacoFit:
    """Trained MACO arrays aligned to ``pairs_i`` / ``pairs_j``.

    ``n_unique`` is n_ij. ``z`` is the degree-normalized contact Z.
    ``c`` is the expected number of marker conflicts. ``s_tnf`` is
    the tetramer cosine s. ``w`` is the final contact weight.
    """

    n_unique: np.ndarray
    w: np.ndarray
    k: np.ndarray
    d_node: np.ndarray
    z: np.ndarray
    c: np.ndarray
    s_tnf: np.ndarray
    contig_len: np.ndarray
    extras: Dict[str, Any] = field(default_factory=dict)














def write_apply_products(
    outdir: Path,
    contig_names,
    pairs_i,
    pairs_j,
    fit: MacoFit,
    log=None,
) -> None:
    """Write the two contact files from the Methods.

    ``final_contacts.npz`` is the final contact weight ``w``.
    ``degree_normalized_contacts.npz`` is ``Z``, the
    degree-normalized contact. Plasmid-host assignment reads ``Z``.
    """
    from utils import save_named_edges

    outdir = Path(outdir)
    final = save_named_edges(
        outdir / "final_contacts.npz",
        contig_names,
        pairs_i,
        pairs_j,
        fit.w,
        key="final_contacts",
        fmt="maco-final-v1",
        lengths=fit.contig_len,
    )
    degree = save_named_edges(
        outdir / "degree_normalized_contacts.npz",
        contig_names,
        pairs_i,
        pairs_j,
        fit.z,
        key="degree_normalized_contacts",
        fmt="maco-degree-normalized-v1",
        lengths=fit.contig_len,
    )
    if log:
        log_title("Output")
        log_field("Degree-normalized contacts", degree)
        log_field("Final contacts", final)

K_TNF = 4
TNF_DIM = 136
KMER_MASK = (1 << (2 * K_TNF)) - 1
_TETRA_EPS = 1e-8
WS = np.int8(-2)
INV = np.int8(-1)
_EDGE_CHUNK = 131072
_NUMBA_COUNT = None
_NUMBA_DOT = None

_LUT = np.full(256, int(INV), dtype=np.int8)
_LUT[ord("A")] = _LUT[ord("a")] = 0
_LUT[ord("C")] = _LUT[ord("c")] = 1
_LUT[ord("G")] = _LUT[ord("g")] = 2
_LUT[ord("T")] = _LUT[ord("t")] = 3
for _b in (9, 10, 13, 32):
    _LUT[_b] = int(WS)


def _rc4(code: int) -> int:
    out = 0
    for _ in range(K_TNF):
        out = (out << 2) | (3 - (code & 3))
        code >>= 2
    return out


def _canon_map_4() -> Tuple[np.ndarray, int]:
    n = 1 << (2 * K_TNF)
    seen: Dict[int, int] = {}
    mp = np.empty(n, dtype=np.int32)
    dim = 0
    for c in range(n):
        r = _rc4(c)
        key = c if c <= r else r
        slot = seen.get(key)
        if slot is None:
            slot = dim
            seen[key] = dim
            dim += 1
        mp[c] = slot
    return mp, dim


CANON_MAP, CANON_DIM = _canon_map_4()
CANON_MAP = np.ascontiguousarray(CANON_MAP, dtype=np.int32)


if CANON_DIM != TNF_DIM:
    raise RuntimeError(f"tetramer feature count {CANON_DIM} != {TNF_DIM}")


def _count_all_numpy(codes, offs, mp, counts) -> None:
    """Count the 136 tetramer features. Newlines are already stripped."""
    n = int(offs.size) - 1
    dim = int(counts.shape[1])
    mp32 = np.ascontiguousarray(mp, dtype=np.int32)
    cd = np.asarray(codes, dtype=np.int8)
    for c in range(n):
        a = int(offs[c])
        b = int(offs[c + 1])
        if b - a < K_TNF:
            continue
        seq = cd[a:b]
        x = seq.astype(np.int32)
        ok = (x[:-3] >= 0) & (x[1:-2] >= 0) & (x[2:-1] >= 0) & (x[3:] >= 0)
        if not np.any(ok):
            continue
        km = ((x[:-3] << 6) | (x[1:-2] << 4) | (x[2:-1] << 2) | x[3:]) & KMER_MASK
        bins = mp32[km[ok]]
        counts[c] += np.bincount(bins, minlength=dim).astype(np.uint32)


def _bind_count_kernel():
    from numba import njit, prange

    @njit(parallel=True, cache=True, fastmath=True)
    def _kernel(cd, of, cmap, C):
        n = of.size - 1
        for c in prange(n):
            run = 0
            code = 0
            a = of[c]
            b = of[c + 1]
            for p in range(a, b):
                base = cd[p]
                if base == -2:
                    continue
                if base < 0:
                    run = 0
                    continue
                code = ((code << 2) | base) & 255
                run += 1
                if run >= 4:
                    C[c, cmap[code]] += 1

    return _kernel


def _bind_dot_kernel():
    from numba import njit, prange

    @njit(parallel=True, cache=True, fastmath=True)
    def _dot(Rm, si, tj):
        n_e = si.shape[0]
        d = Rm.shape[1]
        out = np.empty(n_e, dtype=np.float64)
        for k in prange(n_e):
            acc = 0.0
            ii = si[k]
            jj = tj[k]
            for t in range(d):
                acc += Rm[ii, t] * Rm[jj, t]
            out[k] = acc
        return out

    return _dot


def _ensure_kernels() -> None:
    global _NUMBA_COUNT, _NUMBA_DOT
    if _NUMBA_COUNT is None:
        try:
            kn = _bind_count_kernel()
            C = np.zeros((1, TNF_DIM), dtype=np.uint32)
            kn(
                np.array([0, 1, 2, 3], dtype=np.int8),
                np.array([0, 4], dtype=np.int64),
                CANON_MAP,
                C,
            )
            _NUMBA_COUNT = kn
        except Exception:
            _NUMBA_COUNT = False
    if _NUMBA_DOT is None:
        try:
            kn = _bind_dot_kernel()
            dummy = np.zeros((2, TNF_DIM), dtype=np.float32)
            dummy[0, 0] = 1.0
            dummy[1, 0] = 1.0
            kn(
                dummy,
                np.array([0], dtype=np.int32),
                np.array([1], dtype=np.int32),
            )
            _NUMBA_DOT = kn
        except Exception:
            _NUMBA_DOT = False


def _count_all(codes: np.ndarray, offs: np.ndarray, mp: np.ndarray, counts: np.ndarray) -> None:
    codes = np.ascontiguousarray(codes, dtype=np.int8)
    offs = np.ascontiguousarray(offs, dtype=np.int64)
    mp = np.ascontiguousarray(mp, dtype=np.int32)
    _ensure_kernels()
    if _NUMBA_COUNT:
        _NUMBA_COUNT(codes, offs, mp, counts)
        return
    _count_all_numpy(codes, offs, mp, counts)






















def _edge_dots_numpy(T: np.ndarray, src: np.ndarray, tgt: np.ndarray) -> np.ndarray:
    out = np.empty(src.size, dtype=np.float64)
    n = src.size
    for s in range(0, n, _EDGE_CHUNK):
        e = min(n, s + _EDGE_CHUNK)
        out[s:e] = np.sum(T[src[s:e]] * T[tgt[s:e]], axis=1, dtype=np.float64)
    return out


def tnf_edge_dots(T: np.ndarray, pairs_i, pairs_j) -> np.ndarray:
    """Tetramer cosine ``s_ij = <T_i, T_j>`` on the undirected edge list."""
    T = np.ascontiguousarray(T, dtype=np.float32)
    src = np.ascontiguousarray(pairs_i, dtype=np.int32).ravel()
    tgt = np.ascontiguousarray(pairs_j, dtype=np.int32).ravel()
    if src.size != tgt.size:
        raise ValueError("pairs_i / pairs_j length mismatch")
    if T.ndim != 2 or T.shape[1] != TNF_DIM:
        raise ValueError(f"T must be (N, {TNF_DIM}), got {T.shape}")
    if src.size == 0:
        return np.zeros(0, dtype=np.float64)
    if int(src.min()) < 0 or int(tgt.min()) < 0:
        raise ValueError("negative contig index")
    n = int(T.shape[0])
    if int(src.max()) >= n or int(tgt.max()) >= n:
        raise ValueError("contig index exceeds T rows")
    _ensure_kernels()
    if _NUMBA_DOT:
        return _NUMBA_DOT(T, src, tgt)
    return _edge_dots_numpy(T, src, tgt)


def marker_mean_rows(n_nodes: int, copies_by_marker: Mapping[str, np.ndarray]) -> np.ndarray:
    """Carriers of any marker, including a marker found once.

    These rows set mu_f, the mean of each tetramer frequency. A
    marker found on one contig is included here and omitted from c.
    """
    n = int(n_nodes)
    rows = np.zeros(n, dtype=bool)
    for idx in copies_by_marker.values():
        nodes = np.asarray(idx, dtype=np.int32).ravel()
        if nodes.size == 0:
            continue
        nodes = nodes[(nodes >= 0) & (nodes < n)]
        rows[nodes] = True
    return rows


def zscore_l2(
    counts: np.ndarray,
    mean_rows: Optional[np.ndarray] = None,
) -> np.ndarray:
    """Standardize the 136 tetramer frequencies, then scale each row.

    x_f is the frequency of feature f. tau_f is its population
    standard deviation over all contigs. When ``mean_rows`` is set
    and nonempty, mu_f is the mean of x_f on those rows, the carriers
    of any marker. An empty mask uses every contig for mu_f. Each
    feature then becomes (x_f - mu_f) / tau_f. A contig with no
    tetramer keeps frequency 0, enters the same standardization, and
    is scaled to unit length. No length cutoff and no cosine threshold.
    """
    C = np.asarray(counts, dtype=np.float64)
    tot = C.sum(axis=1, keepdims=True)
    np.maximum(tot, 1.0, out=tot)
    freq = C / tot
    sd = freq.std(axis=0)
    mu = freq.mean(axis=0)
    if mean_rows is not None:
        rows = np.asarray(mean_rows, dtype=bool).ravel()
        if rows.size != freq.shape[0]:
            raise ValueError(
                f"mean_rows length {rows.size} != {freq.shape[0]} contigs"
            )
        if np.any(rows):
            mu = freq[rows].mean(axis=0)
    np.maximum(sd, _TETRA_EPS, out=sd)
    freq -= mu
    freq /= sd
    nrm = np.linalg.norm(freq, axis=1, keepdims=True)
    np.maximum(nrm, _TETRA_EPS, out=nrm)
    freq /= nrm
    return np.ascontiguousarray(freq.astype(np.float32))


def _encode_seq(seq_block) -> np.ndarray:
    """LUT-encode a FASTA sequence block; drop whitespace, keep N as INV."""
    nseq = len(seq_block)
    if nseq <= 0:
        return np.zeros(0, dtype=np.int8)
    raw = _LUT[np.frombuffer(seq_block, dtype=np.uint8, count=nseq)]
    if np.any(raw == WS):
        return np.ascontiguousarray(raw[raw != WS], dtype=np.int8)
    return np.ascontiguousarray(raw, dtype=np.int8)


def _fasta_bytes(path: Path) -> bytes:
    if path.suffix.lower() == ".gz":
        try:
            with gzip.open(path, "rb") as handle:
                return handle.read()
        except OSError as exc:
            raise MacoError(f"cannot read gzip FASTA {path}: {exc}") from exc
    data = path.read_bytes()
    if data.startswith(b"\x1f\x8b"):
        raise MacoError(
            f"{path} is gzip-compressed but its name does not end in .gz. "
            "Rename it to .fasta.gz, or gunzip it before normalization."
        )
    return data


def _pack_fasta(path: Path, names: Sequence[str]):
    want: Dict[str, int] = {}
    for i, n in enumerate(names):
        want.setdefault(str(n), i)
    n = len(names)
    slots: List[Optional[np.ndarray]] = [None] * n
    data = _fasta_bytes(path)
    n_hit = 0
    n_bp = 0
    nbytes = len(data)
    pos = data.find(b">")
    if pos < 0:
        offs = np.zeros(n + 1, dtype=np.int64)
        return np.zeros(0, dtype=np.int8), offs, 0, 0
    mv = memoryview(data)
    while pos < nbytes:
        if data[pos] != 62:
            nxt = data.find(b">", pos)
            if nxt < 0:
                break
            pos = nxt
            continue
        nl = data.find(b"\n", pos)
        if nl < 0:
            break
        name = data[pos + 1 : nl].split()[0].decode("ascii", "replace")
        seq_start = nl + 1
        nxt = data.find(b"\n>", seq_start)
        if nxt < 0:
            seq_end = nbytes
            pos = nbytes
        else:
            seq_end = nxt
            pos = nxt + 1
        idx = want.get(name)
        if idx is None or slots[idx] is not None:
            continue
        codes = _encode_seq(mv[seq_start:seq_end])
        slots[idx] = codes
        n_hit += 1
        n_bp += int(codes.size)
    del mv
    del data
    offs = np.zeros(n + 1, dtype=np.int64)
    for i, sl in enumerate(slots):
        offs[i + 1] = offs[i] + (0 if sl is None else sl.size)
    cat = np.empty(int(offs[-1]), dtype=np.int8)
    for i, sl in enumerate(slots):
        if sl is not None and sl.size:
            cat[offs[i] : offs[i + 1]] = sl
    return cat, offs, n_hit, n_bp


def load_canonical_4mer(
    contig_names: Sequence[str],
    fasta: Path | str,
    mean_rows: Optional[np.ndarray] = None,
) -> Tuple[np.ndarray, Dict[str, object]]:
    """Return the unit tetramer vectors, shape ``(N, 136)``.

    ``mean_rows`` selects the carriers that set mu_f. tau_f is the
    population standard deviation over every contig. The cosine of
    two rows is s_ij.
    """
    _ensure_kernels()
    t0 = time.perf_counter()
    names = [str(x) for x in contig_names]
    path = Path(fasta)
    if not path.is_file():
        raise MacoError(f"assembly FASTA not found: {path}")
    if path.stat().st_size <= 0:
        raise MacoError(f"assembly FASTA is empty: {path}")
    cat, offs, n_hit, n_bp = _pack_fasta(path, names)
    C = np.zeros((len(names), TNF_DIM), dtype=np.uint32)
    _count_all(cat, offs, CANON_MAP, C)
    del cat
    T = zscore_l2(C, mean_rows=mean_rows)
    n_mean = int(len(names))
    if mean_rows is not None:
        rows = np.asarray(mean_rows, dtype=bool).ravel()
        if rows.size == len(names) and np.any(rows):
            n_mean = int(rows.sum())
    dt = time.perf_counter() - t0
    n_empty = int((C.sum(axis=1) <= 0).sum())
    stats: Dict[str, object] = {
        "tnf_k": int(K_TNF),
        "tnf_dim": int(TNF_DIM),
        "tnf_fasta": str(path),
        "tnf_n_matched": int(n_hit),
        "tnf_n_empty": n_empty,
        "tnf_bases": int(n_bp),
        "tnf_seconds": float(dt),
        "tnf_count_backend": "numba" if _NUMBA_COUNT else "numpy",
        "tnf_mean_rows": int(n_mean),
    }
    if n_hit == 0:
        examples = ", ".join(names[:3])
        more = "" if len(names) <= 3 else f" ({len(names) - 3} more)"
        raise MacoError(
            f"none of the {len(names)} contact contigs are in {path}. "
            f"Examples from the graph: {examples}{more}. "
            "Pass the assembly FASTA that was mapped."
        )
    return T, stats




def _given_file(path: Optional[str], kind: str) -> Optional[Path]:
    """Return a path the user passed, or None when it was omitted.

    A path that was passed and cannot be read is an error. The search
    of the assembly tree must not replace it with a different file.
    """
    if path is None or str(path).strip() == "":
        return None
    found = Path(path)
    try:
        if not found.is_file():
            raise MacoError(f"{kind} not found: {found}")
        if found.stat().st_size <= 0:
            raise MacoError(f"{kind} is empty: {found}")
    except MacoError:
        raise
    except OSError as exc:
        raise MacoError(f"cannot read {kind} {found}: {exc}") from exc
    return found


def _ok_file(p: Optional[Path]) -> Optional[Path]:
    if p is None:
        return None
    path = Path(p)
    try:
        if path.is_file() and path.stat().st_size > 0:
            return path
    except OSError:
        return None
    return None


def resolve_assembly_fasta(
    *,
    fasta: Optional[str] = None,
    sample_dir: Optional[str] = None,
    bias_path: Optional[str] = None,
    contacts: Optional[str] = None,
    assembly_mode: Optional[str] = None,
    package_root: Optional[Path] = None,
) -> Path:
    """Locate the assembly FASTA for the 4-mer."""
    given = _given_file(fasta, "assembly FASTA")
    if given is not None:
        return given

    tried: List[Path] = []

    def _try(p: Optional[Path]) -> Optional[Path]:
        if p is None:
            return None
        tried.append(Path(p))
        return _ok_file(Path(p))

    here = Path(__file__).resolve().parent
    default_root = here.parent if here.name == "main" else here
    root = Path(package_root) if package_root is not None else default_root

    inferred = infer_assembly_mode(
        mode=assembly_mode,
        sample_dir=sample_dir,
        bias_path=bias_path,
        contacts=contacts,
        package_root=root,
    )
    mode = (inferred or assembly_mode or "").lower()
    sr = mode in {"sr", "short", "short-read", "short_read"}
    sample = Path(sample_dir) if sample_dir else None
    bias = Path(bias_path) if bias_path else None
    bias_dir = bias.parent if bias is not None else None
    contacts_p = Path(contacts) if contacts else None

    candidates: List[Path] = []
    if sample is not None:
        if sr:
            candidates.append(
                sample / "preprocessing_data_sr" / "megahit_assembly" / "final.contigs.fa"
            )
        else:
            candidates.append(
                sample / "preprocessing_data" / "pilon_polish" / "pilon_polished_contigs.fasta"
            )
            candidates.append(
                sample / "assembly" / "flye.v29.sheep_gut.hifi.250g.fasta"
            )
            candidates.append(
                sample / "preprocessing_data" / "flye_assembly" / "assembly.fasta"
            )
            candidates.append(
                sample / "preprocessing_data" / "final.contigs.fa"
            )
    if sr:
        candidates.append(root / "output" / "sr" / "final.contigs.fa")
    else:
        candidates.append(root / "output" / "lr" / "pilon_polished_contigs.fasta")
    if bias_dir is not None:
        parent = bias_dir.parent
        candidates.extend(
            [
                parent / "pilon_polished_contigs.fasta",
                parent / "final.contigs.fa",
                parent / "megahit_assembly" / "final.contigs.fa",
                parent / "pilon_polish" / "pilon_polished_contigs.fasta",
            ]
        )
    if contacts_p is not None:
        cdir = contacts_p if contacts_p.is_dir() else contacts_p.parent
        parent = cdir.parent
        candidates.extend(
            [
                parent / "pilon_polished_contigs.fasta",
                parent / "final.contigs.fa",
            ]
        )

    seen = set()
    for cand in candidates:
        key = str(cand)
        if key in seen:
            continue
        seen.add(key)
        hit = _try(cand)
        if hit is not None:
            return hit
    shown = ", ".join(str(p) for p in tried[:8])
    raise MacoError(
        "assembly FASTA not found for the MACO 4-mer. "
        "Pass --fasta or place pilon_polished_contigs.fasta / "
        f"final.contigs.fa on the assembly tree (tried: {shown}"
        f"{' ...' if len(tried) > 8 else ''})"
    )


def _check_tetra() -> None:
    n_pal = sum(1 for c in range(256) if _rc4(c) == c)
    if n_pal != 16:
        raise AssertionError(f"palindromic 4mers {n_pal} != 16")
    if int(CANON_DIM) != TNF_DIM:
        raise AssertionError(f"dim {CANON_DIM}")

    def _counts(seq_list: Sequence[bytes]) -> np.ndarray:
        n = len(seq_list)
        chunks = [_encode_seq(s) for s in seq_list]
        offs = np.zeros(n + 1, dtype=np.int64)
        for i, sl in enumerate(chunks):
            offs[i + 1] = offs[i] + sl.size
        cat = np.empty(int(offs[-1]), dtype=np.int8)
        for i, sl in enumerate(chunks):
            if sl.size:
                cat[offs[i] : offs[i + 1]] = sl
        C = np.zeros((n, TNF_DIM), dtype=np.uint32)
        _count_all(cat, offs, CANON_MAP, C)
        return C

    # AAAA and TTTT collapse to the same canonical bin.
    C = _counts([b"AAAAAAAA", b"TTTTTTTT"])
    if float(np.max(np.abs(C[0].astype(np.int64) - C[1].astype(np.int64)))) > 0:
        raise AssertionError("RC 4mer AAAA/TTTT must share a bin")
    if int(C[0].sum()) != 5:
        raise AssertionError(f"AAAAAAAA should produce 5 4mers, got {C[0].sum()}")

    # FASTA line wrap is not a biological gap.
    Cwrap = _counts([b"AAAA\nAAAA", b"AAAAAAAA"])
    if float(np.max(np.abs(Cwrap[0].astype(np.int64) - Cwrap[1].astype(np.int64)))) > 0:
        raise AssertionError("newline must not break 4mers")

    # An ambiguous base breaks the 4-mer.
    Cn = _counts([b"AAANAAAA"])
    if int(Cn[0].sum()) != 1:
        raise AssertionError(f"AAANAAAA should yield one AAAA 4mer, got {Cn[0].sum()}")

    # Distinct compositions: zscore_N is non-degenerate, rows are unit.
    Cdiff = _counts([b"AAAAAAAA", b"CCCCCCCC"])
    T = zscore_l2(Cdiff)
    nrm = np.linalg.norm(T, axis=1)
    if np.max(np.abs(nrm - 1.0)) > 1e-5:
        raise AssertionError(f"L2 rows must be unit, got {nrm}")
    if float(tnf_edge_dots(T, [0], [1])[0]) >= 1.0 - 1e-6:
        raise AssertionError("AAAA vs CCCC after zscore must not be cosine 1")

    U = np.zeros((3, TNF_DIM), dtype=np.float32)
    U[0, 0] = 1.0
    U[1, 0] = 1.0
    U[2, 1] = 1.0
    s = tnf_edge_dots(U, [0, 0], [1, 2])
    if abs(float(s[0]) - 1.0) > 1e-6:
        raise AssertionError(f"identical rows must have cosine 1, got {s[0]}")
    if abs(float(s[1])) > 1e-6:
        raise AssertionError(f"orthogonal rows must have cosine 0, got {s[1]}")

    # Numba and numpy must agree on a mixed sequence.
    mixed = [b"ACGTNTTGCAAANNACGT", b"GGGGCCCCAAAATTTT"]
    C_ref = _counts(mixed)
    chunks = [_encode_seq(s) for s in mixed]
    offs = np.zeros(3, dtype=np.int64)
    offs[1] = chunks[0].size
    offs[2] = offs[1] + chunks[1].size
    cat = np.empty(int(offs[-1]), dtype=np.int8)
    cat[: offs[1]] = chunks[0]
    cat[offs[1] :] = chunks[1]
    C_np = np.zeros((2, TNF_DIM), dtype=np.uint32)
    _count_all_numpy(cat, offs, CANON_MAP, C_np)
    if np.any(C_ref != C_np):
        raise AssertionError("numba/numpy 4mer counts disagree")

    import os
    import tempfile

    fd, tmp = tempfile.mkstemp(prefix="maco_tnf_", suffix=".fa")
    os.close(fd)
    tmp_path = Path(tmp)
    try:
        tmp_path.write_bytes(b">ctgA extra\nAAAA\nAAAA\n>ctgB\nTTTTTTTT\n")
        Tfa, st = load_canonical_4mer(["ctgA", "missing", "ctgB"], tmp_path)
        if int(st["tnf_n_matched"]) != 2:
            raise AssertionError(f"FASTA match {st['tnf_n_matched']}")
        if int(st["tnf_n_empty"]) != 1:
            raise AssertionError(f"empty rows {st['tnf_n_empty']}")
        s_ab = tnf_edge_dots(Tfa, [0], [2])
        if abs(float(s_ab[0]) - 1.0) > 1e-5:
            raise AssertionError(f"AAAA vs TTTT after zscore/L2 must be cosine 1, got {s_ab[0]}")
    finally:
        tmp_path.unlink(missing_ok=True)



# 1 / Phi^{-1}(0.75). For a normal sample this reports the standard deviation.
_MAD_TO_SIGMA = 1.4826




def _robust_sigma(x: np.ndarray) -> float:
    """Robust scale of ln M, ``1.4826 * MAD``. Zero when the center is tied."""
    v = np.asarray(x, dtype=np.float64).ravel()
    v = v[np.isfinite(v)]
    if v.size == 0:
        return 0.0
    med = float(np.median(v))
    mad = float(np.median(np.abs(v - med)))
    if mad == 0.0 or not np.isfinite(mad):
        return 0.0
    return float(_MAD_TO_SIGMA * mad)


def _channel_moments(channel: np.ndarray, mask: np.ndarray):
    """Mean and population sd of ``channel`` on ``mask``. Both 0 when the slice is empty."""
    x = np.asarray(channel, dtype=np.float64).ravel()
    obs = x[mask]
    obs = obs[np.isfinite(obs)]
    if obs.size == 0:
        return 0.0, 0.0
    mean = float(obs.mean())
    sd = float((obs - mean).std())
    if not np.isfinite(sd):
        return mean, 0.0
    return mean, sd


def composition_term(s: np.ndarray, c: np.ndarray, z: np.ndarray):
    """Composition term ``t = sigma * h`` on the observed contacts.

    ``s`` is the tetramer cosine and ``z`` is the degree-normalized
    contact. ``c`` is the expected number of marker conflicts. The
    agreement is ``u = max(s, 0)^3``. The mean and population standard
    deviation of ``u``, and ``sigma = 1.4826 * MAD(ln M)``, are taken
    where ``Z > 0``. ``ln M = ln Z - c``. Then
    ``h = (u - mean(u)) / sd(u)`` and ``t = sigma * h``, computed as
    ``(sigma / sd) * (u - mean)``. A tied agreement or a tied scale
    of ln M returns ``t = 0``.
    """
    s = np.asarray(s, dtype=np.float64).ravel()
    z = np.asarray(z, dtype=np.float64).ravel()
    c = np.maximum(np.asarray(c, dtype=np.float64).ravel(), 0.0)
    u = np.maximum(s, 0.0) ** 3
    use = z > 0.0
    mean, sd = _channel_moments(u, use)
    log_m = np.log(np.maximum(z, 1e-300)) - c
    sigma = _robust_sigma(log_m[use])
    if sd == 0.0 or sigma == 0.0:
        beta = 0.0
    else:
        beta = float(sigma / sd)
    t = beta * (u - mean)
    return t, beta, mean, sd, sigma































def profile_cosine(n, ii, jj, raw):
    """Shared-partner support ``rho``, the cosine of the raw-count profiles.

    Self-contacts are removed. The direct count then sits where the
    other profile is zero, so only third contigs enter the inner
    product. A zero profile has rho = 0. The cosine is clipped to
    ``[0, 1]``.
    """
    ii = np.asarray(ii, np.int32)
    jj = np.asarray(jj, np.int32)
    raw = np.asarray(raw, np.float64)
    rr = np.concatenate([ii, jj])
    cc = np.concatenate([jj, ii])
    vv = np.concatenate([raw, raw])
    A = sparse.coo_matrix((vv, (rr, cc)), shape=(n, n)).tocsr()
    A.setdiag(0)
    A.eliminate_zeros()
    sq = np.sqrt(np.asarray(A.multiply(A).sum(axis=1)).ravel())
    sq[sq == 0.0] = 1.0
    An = sparse.diags(1.0 / sq) @ A
    cos = np.empty(ii.size, dtype=np.float64)
    for a in range(0, ii.size, 40000):
        b = min(ii.size, a + 40000)
        cos[a:b] = np.asarray(An[ii[a:b]].multiply(An[jj[a:b]]).sum(axis=1)).ravel()
    return np.clip(cos, 0.0, 1.0)


def contact_weight(
    n,
    pairs_i,
    pairs_j,
    n_ij,
    z,
    c,
    t,
):
    """Final contact weight ``w``, one value per input edge.

    ``z`` is the degree-normalized contact, ``c`` the expected number
    of marker conflicts, and ``t`` the composition term from
    ``composition_term``. ``rho`` is the shared-partner support and
    ``psi = 1 - exp(-Z)`` is the direct support. ``theta`` is the
    larger of the two. The weight is ``Z * exp(theta*t - c)`` when
    ``Z > 0`` and ``theta*t > c``, and 0 otherwise. The exponential
    is capped at 700 only so the result stays inside float64. That
    cap is not part of the estimator.
    """
    ii = np.asarray(pairs_i, np.int32)
    jj = np.asarray(pairs_j, np.int32)
    n_ij = np.asarray(n_ij, np.float64)
    z = np.asarray(z, np.float64)
    c = np.maximum(np.asarray(c, np.float64), 0.0)
    t = np.asarray(t, np.float64)
    rho = profile_cosine(int(n), ii, jj, n_ij)
    psi = 1.0 - np.exp(-np.maximum(z, 0.0))
    theta = np.maximum(rho, psi)
    exponent = -c + theta * t
    # 700 keeps exp inside float64. It is not a model threshold.
    gain = np.exp(np.minimum(exponent, 700.0))
    w = np.where((z > 0.0) & (exponent > 0.0), z * gain, 0.0)
    w = np.where(np.isfinite(w) & (w > 0.0), w, 0.0)
    return w

ENGINE_MACO = "maco"
EPS = 1e-12
EDGE_CHUNK = 131072
_NUMBA_COLL = None
_SCATTER_ARGMAX = None
_ADD_CONFLICT = None


@dataclass
class MacoResult:
    """``w`` is the final weight, ``z`` is Z, and ``c`` is the expected number of conflicts."""

    w: np.ndarray
    z: np.ndarray
    k: np.ndarray
    c: np.ndarray
    s_tnf: np.ndarray
    d_node: np.ndarray
    stats: Dict[str, object] = field(default_factory=dict)


def _as_i32(x) -> np.ndarray:
    return np.ascontiguousarray(x, dtype=np.int32).ravel()


def _as_f64(x) -> np.ndarray:
    return np.ascontiguousarray(x, dtype=np.float64).ravel()


def degree_normalized(
    n_nodes: int,
    pairs_i,
    pairs_j,
    n_ij,
) -> Tuple[np.ndarray, np.ndarray]:
    """Degree ``k`` and degree-normalized contact ``Z``. Returns ``(k, Z)``."""
    i = _as_i32(pairs_i)
    j = _as_i32(pairs_j)
    n = np.clip(_as_f64(n_ij), 0.0, None)
    if i.size != j.size or i.size != n.size:
        raise ValueError("pairs_i, pairs_j, n_ij length mismatch")
    if int(n_nodes) <= 0:
        raise ValueError("n_nodes must be positive")
    if i.size and (int(i.min()) < 0 or int(j.min()) < 0):
        raise ValueError("negative contig index")
    if i.size and (int(i.max()) >= n_nodes or int(j.max()) >= n_nodes):
        raise ValueError("contig index exceeds n_nodes")
    k = np.zeros(int(n_nodes), dtype=np.float64)
    if i.size:
        np.add.at(k, i, n)
        np.add.at(k, j, n)
    denom = np.sqrt(np.maximum(k[i] * k[j], EPS))
    z = n / denom
    z = np.where(np.isfinite(z) & (z > 0.0), z, 0.0)
    return k, z


def one_step_transition(
    n_nodes: int,
    pairs_i,
    pairs_j,
    z,
) -> Tuple[sp.csc_matrix, np.ndarray]:
    """One-step transition ``P`` on the degree-normalized contacts.

    ``P_ij = Z_ij / R_i``, where ``R_i`` is the sum of ``Z_il`` over
    ``l != i``. Returns ``P`` and ``R``.
    """
    i = _as_i32(pairs_i)
    j = _as_i32(pairs_j)
    z = _as_f64(z)
    n = int(n_nodes)
    keep = (i != j) & (z > 0.0)
    i, j, z = i[keep], j[keep], z[keep]
    r = np.zeros(n, dtype=np.float64)
    if i.size == 0:
        return sp.csc_matrix((n, n), dtype=np.float64), r
    np.add.at(r, i, z)
    np.add.at(r, j, z)
    inv = np.zeros(n, dtype=np.float64)
    np.divide(1.0, r, out=inv, where=r > EPS)
    ii = np.concatenate([i, j])
    jj = np.concatenate([j, i])
    vv = np.concatenate([z * inv[i], z * inv[j]])
    p = sp.csc_matrix((vv, (ii, jj)), shape=(n, n), dtype=np.float64)
    p.sum_duplicates()
    p.eliminate_zeros()
    return p, r


def _conflict_rows_numpy(q: np.ndarray, mass: np.ndarray, src: np.ndarray, tgt: np.ndarray) -> np.ndarray:
    out = np.empty(src.size, dtype=np.float64)
    for s in range(0, src.size, EDGE_CHUNK):
        e = min(src.size, s + EDGE_CHUNK)
        qi = q[src[s:e]]
        qj = q[tgt[s:e]]
        inner = np.sum(qi * qj, axis=1, dtype=np.float64)
        out[s:e] = mass[src[s:e]] * mass[tgt[s:e]] - inner
    return out


def _conflict_rows(q: np.ndarray, mass: np.ndarray, src: np.ndarray, tgt: np.ndarray) -> np.ndarray:
    """Conflict probability ``p_m = S_i S_j - <q_i, q_j>`` on a subset of edges.

    ``q`` puts ``S`` on the assigned carrier, so the inner product is
    ``S_i S_j`` when ``alpha_i = alpha_j`` and 0 otherwise.
    """
    global _NUMBA_COLL
    q = np.ascontiguousarray(q, dtype=np.float64)
    mass = np.ascontiguousarray(mass, dtype=np.float64)
    src = np.ascontiguousarray(src, dtype=np.int32)
    tgt = np.ascontiguousarray(tgt, dtype=np.int32)
    if src.size == 0:
        return np.empty(0, dtype=np.float64)
    if _NUMBA_COLL is False:
        return _conflict_rows_numpy(q, mass, src, tgt)
    if _NUMBA_COLL is None:
        try:
            from numba import njit, prange

            @njit(parallel=True, cache=True, fastmath=True)
            def _inner(qm, ms, si, tj):
                n_e = si.shape[0]
                kdim = qm.shape[1]
                out = np.empty(n_e, dtype=np.float64)
                for e in prange(n_e):
                    acc = 0.0
                    ii = si[e]
                    jj = tj[e]
                    for t in range(kdim):
                        acc += qm[ii, t] * qm[jj, t]
                    out[e] = ms[ii] * ms[jj] - acc
                return out

            _NUMBA_COLL = _inner
        except Exception:
            _NUMBA_COLL = False
            return _conflict_rows_numpy(q, mass, src, tgt)
    return _NUMBA_COLL(q, mass, src, tgt)


def load_marker_copies(
    path: Path | str,
    contig_names: Sequence[str],
) -> Dict[str, np.ndarray]:
    """``marker_id -> unique contig indices``.

    A marker found on one contig is kept, because those contigs enter
    mu_f. The conflict count c omits it.
    """
    path = Path(path)
    if not path.is_file():
        raise MacoError(f"marker table not found: {path}")
    try:
        df = pd.read_csv(path, sep="\t")
    except pd.errors.EmptyDataError as exc:
        raise MacoError(f"marker table is empty: {path}") from exc
    except (pd.errors.ParserError, UnicodeError, OSError) as exc:
        raise MacoError(f"cannot read marker table {path}: {exc}") from exc
    if df.shape[1] < 2:
        raise MacoError(f"{path} needs marker_id and contig columns")
    cols = {str(c).lower(): c for c in df.columns}
    mid_col = cols.get("marker_id") or cols.get("marker") or df.columns[0]
    ctg_col = cols.get("contig") or cols.get("contig_name") or df.columns[1]
    name_to_i = {str(n): k for k, n in enumerate(contig_names)}
    groups: Dict[str, List[int]] = {}
    unmatched: List[str] = []
    for mid, ctg in zip(df[mid_col].astype(str), df[ctg_col].astype(str)):
        idx = name_to_i.get(str(ctg))
        if idx is None:
            if len(unmatched) < 3 and str(ctg) not in unmatched:
                unmatched.append(str(ctg))
            continue
        groups.setdefault(str(mid), []).append(int(idx))
    if not groups and unmatched:
        shown = ", ".join(unmatched)
        raise MacoError(
            f"none of the contig names in {path} are in the contact graph. "
            f"Examples: {shown}. "
            "The marker table and the assembly must use the same contig ids."
        )
    out: Dict[str, np.ndarray] = {}
    for mid in sorted(groups):
        uniq = np.unique(np.asarray(groups[mid], dtype=np.int32))
        if uniq.size:
            out[mid] = uniq
    return out






















def _assign_marker_copy(pc: np.ndarray, copy_idx: np.ndarray) -> np.ndarray:
    """Assign each contig to one carrier of a marker.

    ``pc`` holds the one-step probabilities from each contig to the
    carriers. A carrier is assigned to itself with probability 1.
    Any other contig keeps only the carrier it is most likely to
    reach, alpha_m(i), and that probability S_m(i). Ties keep the
    earlier carrier. Dense reference for the self-check. Production
    uses the sparse scatter.
    """
    q = np.array(pc, dtype=np.float64, copy=True)
    n = int(q.shape[0])
    is_copy = np.zeros(n, dtype=bool)
    idx = np.asarray(copy_idx, dtype=np.int32).ravel()
    is_copy[idx] = True
    q[is_copy] = 0.0
    active = (~is_copy) & (q.sum(axis=1) > 0.0)
    if np.any(active):
        rows = np.flatnonzero(active)
        win = np.argmax(q[rows], axis=1)
        keep = q[rows, win]
        q[rows] = 0.0
        q[rows, win] = keep
    for t, node in enumerate(idx):
        q[int(node), t] += 1.0
    return q


def _bind_conflict_kernels():
    from numba import njit, prange

    @njit(cache=True)
    def _scatter_argmax(rows, cols, data, is_copy, slot, mass):
        n = data.shape[0]
        for k in range(n):
            i = rows[k]
            if is_copy[i] != 0:
                continue
            v = data[k]
            if v <= 0.0:
                continue
            t = cols[k]
            cur = slot[i]
            if cur < 0:
                slot[i] = t
                mass[i] = v
            else:
                mv = mass[i]
                if v > mv or (v == mv and t < cur):
                    slot[i] = t
                    mass[i] = v

    @njit(parallel=True, cache=True)
    def _add_conflict(ei, ej, slot, mass, out):
        n_e = ei.shape[0]
        for e in prange(n_e):
            a = ei[e]
            b = ej[e]
            sa = slot[a]
            sb = slot[b]
            if sa >= 0 and sb >= 0 and sa != sb:
                out[e] += mass[a] * mass[b]

    return _scatter_argmax, _add_conflict


def _ensure_conflict_kernels() -> None:
    global _SCATTER_ARGMAX, _ADD_CONFLICT
    if _SCATTER_ARGMAX is not None:
        return
    try:
        scatter, add_conflict = _bind_conflict_kernels()
        rows = np.array([1], dtype=np.int32)
        cols = np.array([0], dtype=np.int32)
        data = np.array([0.5], dtype=np.float64)
        is_copy = np.array([1, 0], dtype=np.uint8)
        slot = np.array([0, -1], dtype=np.int32)
        mass = np.array([1.0, 0.0], dtype=np.float64)
        scatter(rows, cols, data, is_copy, slot, mass)
        ei = np.array([0], dtype=np.int32)
        ej = np.array([1], dtype=np.int32)
        out = np.zeros(1, dtype=np.float64)
        add_conflict(ei, ej, slot, mass, out)
        _SCATTER_ARGMAX = scatter
        _ADD_CONFLICT = add_conflict
    except Exception:
        _SCATTER_ARGMAX = False
        _ADD_CONFLICT = False


def _scatter_argmax_numpy(rows, cols, data, is_copy, slot, mass) -> None:
    for k in range(int(data.size)):
        i = int(rows[k])
        if is_copy[i] != 0:
            continue
        v = float(data[k])
        if v <= 0.0:
            continue
        t = int(cols[k])
        cur = int(slot[i])
        if cur < 0:
            slot[i] = t
            mass[i] = v
        elif v > mass[i] or (v == mass[i] and t < cur):
            slot[i] = t
            mass[i] = v


def _add_conflict_numpy(ei, ej, slot, mass, out) -> None:
    si = slot[ei]
    sj = slot[ej]
    hit = (si >= 0) & (sj >= 0) & (si != sj)
    if np.any(hit):
        out[hit] += mass[ei[hit]] * mass[ej[hit]]


def _assign_one_marker(
    p_csc: sp.csc_matrix,
    idx: np.ndarray,
    slot: np.ndarray,
    mass: np.ndarray,
    is_copy: np.ndarray,
) -> int:
    """Assign contigs for one marker. Returns the nonzero count of ``P`` on its carriers."""
    slot.fill(-1)
    mass.fill(0.0)
    is_copy.fill(0)
    idx = np.ascontiguousarray(idx, dtype=np.int32)
    is_copy[idx] = 1
    for t in range(int(idx.size)):
        node = int(idx[t])
        slot[node] = t
        mass[node] = 1.0
    pc = p_csc[:, idx]
    nnz = int(pc.nnz)
    if nnz == 0:
        return 0
    coo = pc.tocoo()
    rows = np.ascontiguousarray(coo.row, dtype=np.int32)
    cols = np.ascontiguousarray(coo.col, dtype=np.int32)
    data = np.ascontiguousarray(coo.data, dtype=np.float64)
    if _SCATTER_ARGMAX:
        _SCATTER_ARGMAX(rows, cols, data, is_copy, slot, mass)
    else:
        _scatter_argmax_numpy(rows, cols, data, is_copy, slot, mass)
    return nnz


def expected_conflicts(
    p_csc: sp.csc_matrix,
    copies_by_marker: Mapping[str, np.ndarray],
    pairs_i,
    pairs_j,
    log=None,
) -> Tuple[np.ndarray, Dict[str, object]]:
    """Expected number of marker conflicts ``c`` on each contact.

    For one marker, a carrier is assigned to itself and any other
    contig is assigned to the carrier one step is most likely to
    reach. Two contigs conflict when both assignments land and the
    carriers differ, with probability S_m(i) S_m(j). The return value
    sums that probability over markers found on at least two contigs.
    It does not build a dense assignment matrix.
    """
    i = _as_i32(pairs_i)
    j = _as_i32(pairs_j)
    n_nodes = int(p_csc.shape[0])
    n_edges = int(i.size)
    c = np.zeros(n_edges, dtype=np.float64)
    slot = np.empty(n_nodes, dtype=np.int32)
    mass = np.empty(n_nodes, dtype=np.float64)
    is_copy = np.empty(n_nodes, dtype=np.uint8)
    prepared: List[np.ndarray] = []
    n_copies = 0
    max_k = 0
    for copies in copies_by_marker.values():
        idx = np.unique(np.asarray(copies, dtype=np.int32).ravel())
        idx = idx[(idx >= 0) & (idx < n_nodes)]
        k_m = int(idx.size)
        if k_m < 2:
            continue
        prepared.append(idx)
        n_copies += k_m
        if k_m > max_k:
            max_k = k_m
    n_multi = len(prepared)
    n_pc_nnz = 0
    t0 = time.perf_counter()
    last_log = t0
    _ensure_conflict_kernels()
    backend = "numba" if _SCATTER_ARGMAX else "numpy"
    for m_i, idx in enumerate(prepared, start=1):
        n_pc_nnz += _assign_one_marker(p_csc, idx, slot, mass, is_copy)
        if _ADD_CONFLICT:
            _ADD_CONFLICT(i, j, slot, mass, c)
        else:
            _add_conflict_numpy(i, j, slot, mass, c)
        now = time.perf_counter()
        if log and n_multi >= 40 and m_i < n_multi and (now - last_log) >= 30.0:
            log_field("Markers scored", f"{fmt_int(m_i)} / {fmt_int(n_multi)}")
            last_log = now
    dt = time.perf_counter() - t0
    c = np.maximum(c, 0.0)
    n_pos = int(np.count_nonzero(c > 0.0))
    stats = {
        "n_markers": int(len(copies_by_marker)),
        "n_markers_multi": int(n_multi),
        "n_copies_multi": int(n_copies),
        "n_edges_c_pos": n_pos,
        "frac_edges_c_pos": float(n_pos / n_edges) if n_edges else 0.0,
        "c_mean": float(c.mean()) if n_edges else 0.0,
        "c_mean_pos": float(c[c > 0.0].mean()) if n_pos else 0.0,
        "conflict_seconds": float(dt),
        "n_pc_nnz": int(n_pc_nnz),
        "max_k": int(max_k),
        "q_rule": "one_step_argmax",
        "q_backend": backend,
    }
    return c, stats



def maco_score(
    n_nodes: int,
    pairs_i,
    pairs_j,
    n_unique,
    copies_by_marker: Mapping[str, np.ndarray],
    T: np.ndarray,
    seed: int = 42,
    log=None,
) -> MacoResult:
    """Final contact weight on one counted graph.

    ``T`` holds the unit tetramer vectors. ``composition_term`` turns
    their cosine into ``t``, and ``contact_weight`` writes ``w``.
    """
    _ = seed
    t0 = time.perf_counter()
    k, z = degree_normalized(n_nodes, pairs_i, pairs_j, n_unique)
    p_csc, _row_sum = one_step_transition(n_nodes, pairs_i, pairs_j, z)
    c, bstats = expected_conflicts(
        p_csc, copies_by_marker, pairs_i, pairs_j, log=log,
    )
    mapped = np.ascontiguousarray(T, dtype=np.float32)
    if mapped.ndim != 2 or mapped.shape[0] != int(n_nodes) or mapped.shape[1] != TNF_DIM:
        raise ValueError(
            f"T must be (n_nodes, {TNF_DIM})=({int(n_nodes)}, {TNF_DIM}), "
            f"got {mapped.shape}"
        )
    s = tnf_edge_dots(mapped, pairs_i, pairs_j)
    t, beta, mean_u, u_sd, sigma = composition_term(s, c, z)
    w = contact_weight(
        int(n_nodes), pairs_i, pairs_j, n_unique, z, c, t,
    )
    d_node = np.sqrt(np.maximum(k, EPS))
    n_contact = int(z.size)
    n_pos = int(np.count_nonzero(w > 0.0))
    stats = dict(bstats)
    stats.update({
        "n_nodes": int(n_nodes),
        "n_edges": int(w.size),
        "mean_n": float(np.mean(n_unique)) if n_contact else 0.0,
        "mean_z": float(z.mean()) if w.size else 0.0,
        "mean_w": float(w.mean()) if w.size else 0.0,
        "mean_s_tnf": float(s.mean()) if s.size else 0.0,
        "mean_u": float(mean_u),
        "sd_u": float(u_sd),
        "beta": float(beta),
        "sigma": float(sigma),
        "composition": "max(s, 0)^3",
        "tnf": True,
        "n_isolated": int(np.count_nonzero(k <= 0.0)),
        "seconds": float(time.perf_counter() - t0),
        "engine": ENGINE_MACO,
        "recipe": (
            "w = Z * exp(theta*t - c) when Z > 0 and theta*t > c"
        ),
        "unified": True,
    })
    if log:
        n_conflict = int(bstats.get("n_edges_c_pos", 0))
        log_title("Normalization")
        log_field("Degree-normalized contact", "Z = n / sqrt(k_i k_j)")
        log_field("Marker factor", "exp(-c), c = expected number of conflicts")
        log_field(
            "Markers on two or more contigs",
            f"{fmt_int(bstats.get('n_markers_multi', 0))} / {fmt_int(bstats.get('n_markers', 0))}",
        )
        log_field("Carriers", fmt_int(bstats.get("n_copies_multi", 0)))
        log_field("Contacts with a conflict", f"{fmt_int(n_conflict)} / {fmt_int(n_contact)}")
        log_field("Mean c", fmt_real(float(bstats.get("c_mean", 0.0))))
        log_field("Agreement", "u = max(s, 0)^3")
        log_field("Mean u", fmt_real(mean_u))
        log_field("sd of u", fmt_real(u_sd))
        log_field("sigma", fmt_real(sigma))
        log_field("sigma / sd of u", fmt_real(beta))
        log_field("Ligation support", "theta = max(rho, 1 - exp(-Z))")
        log_field("Final weight", "w = Z * exp(theta*t - c) when theta*t > c")
        log_field("Retained contacts", f"{fmt_int(n_pos)} / {fmt_int(n_contact)}")
        log_field("Sum of w", fmt_real(float(w.sum())))
    return MacoResult(
        w=np.ascontiguousarray(w, dtype=np.float64),
        z=np.ascontiguousarray(z, dtype=np.float64),
        k=np.ascontiguousarray(k, dtype=np.float64),
        c=np.ascontiguousarray(c, dtype=np.float64),
        s_tnf=np.ascontiguousarray(s, dtype=np.float64),
        d_node=np.ascontiguousarray(d_node, dtype=np.float64),
        stats=stats,
    )


def _path_has_waste_water(p: Optional[Path | str]) -> bool:
    if p is None:
        return False
    try:
        parts = [str(x).lower() for x in Path(p).parts]
    except (OSError, TypeError, ValueError):
        return "waste_water" in str(p).replace("\\", "/").lower()
    return "waste_water" in parts


def infer_assembly_mode(
    *,
    mode: Optional[str] = None,
    sample_dir: Optional[str] = None,
    bias_path: Optional[str] = None,
    contacts: Optional[str] = None,
    package_root: Optional[Path] = None,
) -> Optional[str]:
    """``lr`` / ``sr``, or ``None`` when both trees could apply.

    A path that contains waste_water is the short-read MEGAHIT tree
    and infers ``sr``.
    """
    raw = (mode or "").strip().lower()
    if raw in {
        "sr", "short", "short-read", "short_read",
        "ww", "waste", "waste_water", "waste-water",
    }:
        return "sr"
    if raw in {"lr", "long", "long-read", "long_read", "ont", "pacbio", "hifi"}:
        return "lr"
    here = Path(__file__).resolve().parent
    default_root = here.parent if here.name == "main" else here
    root = Path(package_root) if package_root is not None else default_root
    sample = Path(sample_dir) if sample_dir else None
    for p in (
        sample,
        root,
        Path(bias_path) if bias_path else None,
        Path(contacts) if contacts else None,
    ):
        if _path_has_waste_water(p):
            return "sr"
    for p in (bias_path, contacts):
        if p and "preprocessing_data_sr" in str(p).replace("\\", "/"):
            return "sr"
    if sample is not None:
        sr_bias = sample / "preprocessing_data_sr" / "output" / "bias" / "contig_bias.tsv"
        lr_bias = sample / "output" / "bias" / "contig_bias.tsv"
        sr_graph = sample / "preprocessing_data_sr" / "output" / "maco_graph.npz"
        lr_graph = sample / "output" / "maco_graph.npz"
        sr_ok = sr_bias.is_file() or sr_graph.is_file()
        lr_ok = lr_bias.is_file() or lr_graph.is_file()
        name = sample.name.lower()
        if name in {"ont", "pacbio"} and lr_ok:
            return "lr"
        if sr_ok and not lr_ok:
            return "sr"
        if lr_ok and not sr_ok:
            return "lr"
    return None


def resolve_marker_path(
    *,
    markers: Optional[str] = None,
    sample_dir: Optional[str] = None,
    bias_path: Optional[str] = None,
    assembly_mode: Optional[str] = None,
    package_root: Optional[Path] = None,
) -> Path:
    """Locate ``markers.tsv`` next to the assembly tree."""
    tried: List[Path] = []

    def _ok(p: Optional[Path]) -> Optional[Path]:
        if p is None:
            return None
        path = Path(p)
        tried.append(path)
        try:
            if path.is_file() and path.stat().st_size > 0:
                return path
        except OSError:
            return None
        return None

    given = _given_file(markers, "marker table")
    if given is not None:
        return given
    here = Path(__file__).resolve().parent
    default_root = here.parent if here.name == "main" else here
    root = Path(package_root) if package_root is not None else default_root
    inferred = infer_assembly_mode(
        mode=assembly_mode,
        sample_dir=sample_dir,
        bias_path=bias_path,
        package_root=root,
    )
    mode = (inferred or assembly_mode or "").lower()
    sr = mode in {"sr", "short", "short-read", "short_read"}
    sample = Path(sample_dir) if sample_dir else None
    bias = Path(bias_path) if bias_path else None
    bias_dir = bias.parent if bias is not None else None

    def _add(path: Path) -> None:
        candidates.append(path.with_name("markers.tsv"))
        candidates.append(path)

    candidates: List[Path] = []
    if sample is not None:
        if sr:
            _add(sample / "preprocessing_data_sr" / "output" / "marker" / "marker_filtered.tsv")
            _add(sample / "output" / "marker" / "marker_filtered.tsv")
        else:
            _add(sample / "output" / "marker" / "marker_filtered.tsv")
            _add(sample / "preprocessing_data_sr" / "output" / "marker" / "marker_filtered.tsv")
    if sr:
        _add(root / "output" / "marker_sr" / "marker_filtered.tsv")
    _add(root / "output" / "marker" / "marker_filtered.tsv")
    if bias_dir is not None:
        _add(bias_dir.parent / "marker" / "marker_filtered.tsv")
        _add(bias_dir / "marker_filtered.tsv")
        if sr:
            _add(bias_dir.parent.parent / "sr" / "marker" / "marker_filtered.tsv")
        else:
            _add(bias_dir.parent.parent / "lr" / "marker" / "marker_filtered.tsv")
    seen = set()
    for cand in candidates:
        key = str(cand)
        if key in seen:
            continue
        seen.add(key)
        hit = _ok(cand)
        if hit is not None:
            return hit
    shown = ", ".join(str(p) for p in tried[:8])
    raise MacoError(
        "markers.tsv not found for MACO. "
        "Pass --markers or place it next to the assembly tree "
        f"(tried: {shown}{' ...' if len(tried) > 8 else ''})"
    )


def _expected_conflicts_dense(p_dense: np.ndarray, copies: Sequence[np.ndarray], ei, ej) -> np.ndarray:
    """Reference ``c`` for self-check (small N)."""
    n = p_dense.shape[0]
    conflicts = np.zeros(ei.size, dtype=np.float64)
    for idx in copies:
        idx = np.unique(np.asarray(idx, dtype=np.int32))
        if idx.size < 2:
            continue
        k_m = int(idx.size)
        carriers = np.zeros((n, k_m), dtype=np.float64)
        carriers[idx, np.arange(k_m)] = 1.0
        q = _assign_marker_copy(p_dense @ carriers, idx)
        reach = q.sum(axis=1)
        conflicts += reach[ei] * reach[ej] - np.sum(q[ei] * q[ej], axis=1, dtype=np.float64)
    return np.maximum(conflicts, 0.0)


def self_check() -> None:
    """Algebraic identities on tiny graphs. Raises on mismatch."""
    # Two contigs linked only to each other have k_i = n and Z = 1.
    k, z = degree_normalized(2, [0], [1], [4.0])
    if abs(float(k[0]) - 4.0) > 1e-12 or abs(float(k[1]) - 4.0) > 1e-12:
        raise AssertionError(f"two-node k {k}")
    if abs(float(z[0]) - 1.0) > 1e-12:
        raise AssertionError(f"two-node Z {z[0]}")

    # Copies 0 and 2. Contigs 0 and 1 are assigned to copy 0, and
    # contigs 2 and 3 to copy 2, so contact 1-3 is a conflict.
    # Edges are 0-1, 2-3 and 1-3.
    i = np.array([0, 2, 1], dtype=np.int32)
    j = np.array([1, 3, 3], dtype=np.int32)
    n = np.array([2.0, 2.0, 1.0], dtype=np.float64)
    copies = {"recA": np.array([0, 2], dtype=np.int32)}
    res = maco_score(4, i, j, n, copies, T=np.ones((4, TNF_DIM), dtype=np.float32))
    p, _ = one_step_transition(4, i, j, res.z)
    ref = _expected_conflicts_dense(p.toarray(), [copies["recA"]], i, j)
    if np.max(np.abs(res.c - ref)) > 1e-10:
        raise AssertionError("sparse conflicts disagree with the dense assignment")
    # Contigs 0 and 1 are assigned to the same carrier.
    if float(res.c[0]) > 1e-10:
        raise AssertionError(f"same-carrier 0-1 should not conflict, got {res.c[0]}")
    if float(res.c[1]) > 1e-10:
        raise AssertionError(f"same-carrier 2-3 should not conflict, got {res.c[1]}")
    # Contact 1-3 joins two different carriers.
    if float(res.c[2]) <= 0.0:
        raise AssertionError("a contact between two carriers must conflict")
    if float(res.w[2]) >= float(res.z[2]):
        raise AssertionError("a conflict must lower that contact")

    # Contig 1 contacts copy 0 with n=3 and copy 2 with n=1.
    # The one-step assignment keeps only the stronger copy.
    i_mix = np.array([0, 1], dtype=np.int32)
    j_mix = np.array([1, 2], dtype=np.int32)
    n_mix = np.array([3.0, 1.0], dtype=np.float64)
    copies_mix = {"recA": np.array([0, 2], dtype=np.int32)}
    res_mix = maco_score(
        3, i_mix, j_mix, n_mix, copies_mix, T=np.ones((3, TNF_DIM), dtype=np.float32),
    )
    p_mix, _ = one_step_transition(3, i_mix, j_mix, res_mix.z)
    q_mix = _assign_marker_copy(
        p_mix.toarray()[:, copies_mix["recA"]], copies_mix["recA"],
    )
    if int(np.count_nonzero(q_mix[1] > 0.0)) != 1:
        raise AssertionError("a contig without the marker must keep one copy")
    if int(np.argmax(q_mix[1])) != 0:
        raise AssertionError("the assignment must keep the stronger copy")
    if abs(float(q_mix[0, 0]) - 1.0) > 1e-12 or abs(float(q_mix[0, 1])) > 1e-12:
        raise AssertionError("a marker-carrying contig is assigned to itself")
    if abs(float(q_mix[2, 1]) - 1.0) > 1e-12 or abs(float(q_mix[2, 0])) > 1e-12:
        raise AssertionError("a marker-carrying contig is assigned to itself")

    # Random graph: fast path vs dense.
    rng = np.random.default_rng(0)
    n_nodes = 24
    src = rng.integers(0, n_nodes, size=80, dtype=np.int32)
    tgt = rng.integers(0, n_nodes, size=80, dtype=np.int32)
    keep = src < tgt
    src, tgt = src[keep], tgt[keep]
    if src.size < 8:
        raise AssertionError("random graph too small")
    w = rng.integers(1, 6, size=src.size).astype(np.float64)
    k_r, z_r = degree_normalized(n_nodes, src, tgt, w)
    p, _ = one_step_transition(n_nodes, src, tgt, z_r)
    copies_r = {
        "m0": np.array([0, 3, 7], dtype=np.int32),
        "m1": np.array([2, 11], dtype=np.int32),
    }
    c_fast, _ = expected_conflicts(p, copies_r, src, tgt)
    c_ref = _expected_conflicts_dense(p.toarray(), list(copies_r.values()), src, tgt)
    err = float(np.max(np.abs(c_fast - c_ref)))
    if err > 1e-9:
        raise AssertionError(f"random-graph conflict err={err}")
    _ = k_r

    # A marker on many contigs: the sparse sum must match the dense sum.
    rng2 = np.random.default_rng(2)
    n_big = 160
    src_b = rng2.integers(0, n_big, size=900, dtype=np.int32)
    tgt_b = rng2.integers(0, n_big, size=900, dtype=np.int32)
    keep_b = src_b < tgt_b
    src_b, tgt_b = src_b[keep_b], tgt_b[keep_b]
    if src_b.size < 40:
        raise AssertionError("large-K graph too small")
    w_b = rng2.integers(1, 8, size=src_b.size).astype(np.float64)
    _, z_b = degree_normalized(n_big, src_b, tgt_b, w_b)
    p_b, _ = one_step_transition(n_big, src_b, tgt_b, z_b)
    copies_b = {
        "wide": np.arange(0, 48, dtype=np.int32),
        "pair": np.array([50, 90, 120], dtype=np.int32),
    }
    c_b, st_b = expected_conflicts(p_b, copies_b, src_b, tgt_b)
    c_b_ref = _expected_conflicts_dense(p_b.toarray(), list(copies_b.values()), src_b, tgt_b)
    err_b = float(np.max(np.abs(c_b - c_b_ref)))
    if err_b > 1e-8:
        raise AssertionError(f"large-marker conflict err={err_b}")
    if st_b.get("max_k") != 48:
        raise AssertionError(f"max_k {st_b.get('max_k')}")

    # Deterministic sparse rerun on a wider graph (no dense N x K).
    n_w = 2200
    src_w = rng2.integers(0, n_w, size=9000, dtype=np.int32)
    tgt_w = rng2.integers(0, n_w, size=9000, dtype=np.int32)
    keep_w = src_w < tgt_w
    src_w, tgt_w = src_w[keep_w], tgt_w[keep_w]
    w_w = rng2.integers(1, 5, size=src_w.size).astype(np.float64)
    _, z_w = degree_normalized(n_w, src_w, tgt_w, w_w)
    p_w, _ = one_step_transition(n_w, src_w, tgt_w, z_w)
    copies_w = {f"m{t}": rng2.choice(n_w, size=18, replace=False).astype(np.int32) for t in range(12)}
    c_w1, _ = expected_conflicts(p_w, copies_w, src_w, tgt_w)
    c_w2, _ = expected_conflicts(p_w, copies_w, src_w, tgt_w)
    if float(np.max(np.abs(c_w1 - c_w2))) > 0.0:
        raise AssertionError("the conflict count is not deterministic")
    if float(np.min(c_w1)) < -1e-12:
        raise AssertionError("the expected number of conflicts must be non-negative")

    _ensure_conflict_kernels()
    slot_t = np.array([0, 1, 0, -1], dtype=np.int32)
    mass_t = np.array([1.0, 0.4, 0.2, 0.0], dtype=np.float64)
    ei_t = np.array([0, 0, 1], dtype=np.int32)
    ej_t = np.array([1, 2, 2], dtype=np.int32)
    out_n = np.zeros(3, dtype=np.float64)
    _add_conflict_numpy(ei_t, ej_t, slot_t, mass_t, out_n)
    if abs(float(out_n[0]) - 0.4) > 1e-12 or abs(float(out_n[1])) > 1e-12:
        raise AssertionError(f"numpy conflict probability {out_n}")
    if abs(float(out_n[2]) - 0.08) > 1e-12:
        raise AssertionError(f"numpy conflict probability on edge 2 {out_n[2]}")
    if _ADD_CONFLICT:
        out_b = np.zeros(3, dtype=np.float64)
        _ADD_CONFLICT(ei_t, ej_t, slot_t, mass_t, out_b)
        if float(np.max(np.abs(out_n - out_b))) > 1e-12:
            raise AssertionError("numba and numpy conflict probabilities disagree")

    import tempfile

    names_io = ["c0", "c1", "c2"]
    pi_io = np.array([0, 0], dtype=np.int32)
    pj_io = np.array([1, 2], dtype=np.int32)
    fit_io = MacoFit(
        n_unique=np.array([4.0, 1.0]),
        w=np.array([1.5, 2.25]),
        k=np.array([1.0, 1.0, 1.0]),
        d_node=np.array([1.0, 1.0, 1.0]),
        z=np.array([0.5, 0.25]),
        c=np.array([0.0, 0.1]),
        s_tnf=np.array([1.0, 0.9]),
        contig_len=np.array([1000.0, 2000.0, 3000.0]),
    )
    with tempfile.TemporaryDirectory() as td:
        out_io = Path(td) / "normed_contacts"
        write_apply_products(out_io, names_io, pi_io, pj_io, fit_io)
        with np.load(out_io / "final_contacts.npz") as blob:
            if str(blob["format"]) != "maco-final-v1":
                raise AssertionError(f"final format {blob['format']!r}")
            if not np.allclose(blob["final_contacts"], [1.5, 2.25]):
                raise AssertionError(f"final contacts {blob['final_contacts']}")
        with np.load(out_io / "degree_normalized_contacts.npz") as blob:
            if str(blob["format"]) != "maco-degree-normalized-v1":
                raise AssertionError(f"degree format {blob['format']!r}")
            got = blob["degree_normalized_contacts"]
            if not np.allclose(got, [0.5, 0.25]):
                raise AssertionError(f"degree-normalized contacts {got}")

    # Identical tetramer vectors have cosine 1. The agreement is then
    # constant, t is 0, and every contact is removed.

    T = np.zeros((4, TNF_DIM), dtype=np.float32)
    T[:, 0] = 1.0
    res_t = maco_score(4, i, j, n, copies, T=T)
    if np.max(np.abs(res_t.s_tnf - 1.0)) > 1e-5:
        raise AssertionError("identical T rows must have s=1")
    if str(res_t.stats.get("composition")) != "max(s, 0)^3":
        raise AssertionError(f"T must use the agreement cube, got {res_t.stats.get('composition')}")
    if np.any(res_t.w != 0.0):
        raise AssertionError("constant agreement gives theta*t - c <= 0, so w = 0")
    Tneg = np.zeros((3, TNF_DIM), dtype=np.float32)
    Tneg[0, 0] = 1.0
    Tneg[1, 0] = 1.0
    Tneg[2, 0] = -1.0
    res_neg = maco_score(
        3,
        np.array([0, 0], dtype=np.int32),
        np.array([1, 2], dtype=np.int32),
        np.array([1.0, 1.0]),
        {},
        T=Tneg,
    )
    if abs(float(res_neg.s_tnf[1]) + 1.0) > 1e-5:
        raise AssertionError(f"negative cosine missing {res_neg.s_tnf}")
    if float(res_neg.w[0]) != 0.0 or float(res_neg.w[1]) != 0.0:
        raise AssertionError("a tied strength scale stores w = 0")
    if infer_assembly_mode(mode="waste_water") != "sr":
        raise AssertionError("waste_water alias must be sr")
    ww_root = Path("/project2/fsun_106/yangyang/Metagenomics/waste_water/MACO")
    if infer_assembly_mode(package_root=ww_root) != "sr":
        raise AssertionError("a waste_water path must infer sr")
    if infer_assembly_mode(mode="lr") != "lr":
        raise AssertionError("explicit --mode lr must stick")

    # Z = 1, c = 0, t = 1, and no shared partner, so rho is 0.
    # Then theta = 1 - exp(-Z) and w = Z exp(theta * t).
    w_pois = contact_weight(
        2,
        np.array([0], dtype=np.int32),
        np.array([1], dtype=np.int32),
        np.array([4.0]),
        np.array([1.0]),
        np.array([0.0]),
        np.array([1.0]),
    )
    psi = 1.0 - np.exp(-1.0)
    if abs(float(w_pois[0]) - np.exp(psi)) > 1e-8:
        raise AssertionError(f"direct-support weight {w_pois[0]}")
    w_block = contact_weight(
        2,
        np.array([0], dtype=np.int32),
        np.array([1], dtype=np.int32),
        np.array([4.0]),
        np.array([1.0]),
        np.array([2.0]),
        np.array([0.0]),
    )
    if float(w_block[0]) != 0.0:
        raise AssertionError("a non-positive exponent must be stored as 0")




