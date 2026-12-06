"""Hi-C contact graph for MACO.

One pass over a query-name-sorted BAM counts primary, undirected
contacts. norm keeps that graph in memory. prepare writes the same
graph to graph.npz inside --output when the counts themselves should be kept.
Marker search is a later step.

A pair is counted when both mates are primary, map to contigs of at
least 1,000 bp, have mapping quality at least 30, and a 5' match of
at least 30 bp. A contig stays in the graph when it has a
within-contig contact and at least 2 pairs with one other contig.
Inter-contig counts are stored once, with the lower index first.

Steps:

    references
        Keep a BAM contig only when the assembly FASTA has the same
        name and the length meets the cutoff.

    pairs
        Walk the name-sorted BAM. Drop secondary and supplementary
        alignments. Count an inter-contig pair and a within-contig
        pair separately.

    graph
        Drop a contig that fails the within-contig or signal
        requirement. The stored record is contig names, lengths,
        and the undirected inter-contig counts.
"""

from __future__ import annotations

import argparse
import time
from pathlib import Path

import numpy as np

from utils import (
    ContactGraph,
    MacoError,
    fmt_int,
    log_field,
    log_note,
    log_title,
    read_fasta_lengths,
    require_nonnegative,
    run_cli,
    save_graph,
)


def _terminal_match(read, min_mapq: int, min_match: int) -> bool:
    """True when the read passes MAPQ and, if requested, the 5' tip match."""
    if read.mapping_quality < min_mapq:
        return False
    if min_match <= 0:
        return True
    if getattr(read, "cigarstring", None) is None:
        return False
    cigars = read.cigartuples
    if not cigars:
        return False
    op, length = cigars[-1] if read.is_reverse else cigars[0]
    return op == 0 and length >= min_match


def _next_primary(iterator):
    """Return the next primary, mapped alignment, or None at EOF."""
    for read in iterator:
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        return read
    return None


def _candidate_references(references, bam_lengths, fasta_len: dict[str, int], min_len: int):
    """Map each long BAM reference that agrees with the FASTA to a local index."""
    long_fasta = {name: length for name, length in fasta_len.items() if length >= min_len}
    ref_to_local = np.full(len(references), -1, dtype=np.int32)
    names: list[str] = []
    lengths: list[int] = []
    n_short = 0
    n_missing = 0
    for ref_id, (rname, rlen) in enumerate(zip(references, bam_lengths)):
        if rlen < min_len:
            n_short += 1
            continue
        fa_len = long_fasta.get(rname)
        if fa_len is None:
            n_missing += 1
            continue
        if int(fa_len) != int(rlen):
            raise MacoError(
                f"{rname} length differs: BAM {rlen} bp, FASTA {fa_len} bp. "
                "The BAM has to be mapped to this assembly."
            )
        ref_to_local[ref_id] = len(names)
        names.append(rname)
        lengths.append(int(rlen))
    return names, lengths, ref_to_local, n_short, n_missing


def _fmt_rate(n_seen: int, elapsed: float) -> str:
    rate = n_seen / elapsed if elapsed > 0.0 else 0.0
    if rate >= 1_000_000:
        return f"{rate / 1_000_000:.1f}M/s"
    if rate >= 1_000:
        return f"{rate / 1_000:.0f}k/s"
    return f"{rate:.0f}/s"


def _fmt_eta(seconds: float) -> str:
    remain = max(0, int(seconds + 0.5))
    hours, rest = divmod(remain, 3600)
    minutes, secs = divmod(rest, 60)
    if hours:
        return f"{hours}h {minutes:02d}m"
    if minutes:
        return f"{minutes}m {secs:02d}s"
    return f"{secs}s"


def _draw_alignment_bar(n_seen: int, frac: float, elapsed: float, *, final: bool) -> None:
    """One line for the BAM scan. ``frac`` is compressed-file progress."""
    width = 30
    if final:
        frac = 1.0
    known = final or frac > 0.0
    if known:
        frac = min(max(float(frac), 0.0), 1.0)
        filled = int(round(width * frac))
        bar = "=" * filled + "." * (width - filled)
        pct = f"{frac * 100:5.1f}%"
    else:
        start = (n_seen // 250_000) % width
        chars = ["."] * width
        for step in range(6):
            chars[(start + step) % width] = "="
        bar = "".join(chars)
        pct = "     "
    line = f"  {'Primary alignments':<28}[{bar}]  {pct}  {fmt_int(n_seen)}  {_fmt_rate(n_seen, elapsed)}"
    if known and not final and 0.02 < frac < 1.0 and elapsed > 0.0:
        line += f"  ETA {_fmt_eta(elapsed * (1.0 - frac) / frac)}"
    pad = " " * max(0, 120 - len(line))
    if final:
        print(f"\r{line}{pad}\r{line}", flush=True)
    else:
        print(f"\r{line}{pad}", end="", flush=True)


def _count_pairs(
    reads,
    ref_to_local: np.ndarray,
    n: int,
    min_mapq: int,
    min_match: int,
    progress=None,
):
    """Count accepted pairs. ``reads`` is in query-name order."""
    within = np.zeros(n, dtype=np.int64)
    max_off = np.zeros(n, dtype=np.int64)
    edges: dict[int, int] = {}
    n_seen = 0
    n_inter = 0
    n_intra = 0
    n_poor = 0
    n_orphan = 0
    iterator = iter(reads)
    pending = _next_primary(iterator)
    while pending is not None:
        n_seen += 1
        if progress is not None and n_seen % 250_000 == 0:
            progress(n_seen, False)
        mate = _next_primary(iterator)
        if mate is None:
            n_orphan += 1
            break
        n_seen += 1
        if progress is not None and n_seen % 250_000 == 0:
            progress(n_seen, False)
        if pending.query_name != mate.query_name:
            n_orphan += 1
            pending = mate
            continue
        a = int(ref_to_local[pending.reference_id]) if pending.reference_id >= 0 else -1
        b = int(ref_to_local[mate.reference_id]) if mate.reference_id >= 0 else -1
        if a < 0 or b < 0:
            pending = _next_primary(iterator)
            continue
        if not _terminal_match(pending, min_mapq, min_match) or not _terminal_match(mate, min_mapq, min_match):
            n_poor += 1
            pending = _next_primary(iterator)
            continue
        if a == b:
            within[a] += 1
            n_intra += 1
        else:
            if a > b:
                a, b = b, a
            key = (a << 32) | b
            count = edges.get(key, 0) + 1
            edges[key] = count
            if count > max_off[a]:
                max_off[a] = count
            if count > max_off[b]:
                max_off[b] = count
            n_inter += 1
        pending = _next_primary(iterator)
    if progress is not None and n_seen:
        progress(n_seen, True)
    return within, max_off, edges, n_inter, n_intra, n_poor, n_orphan


def _compact_graph(names, lengths, within, max_off, edges, min_signal: int) -> ContactGraph:
    """Keep contigs with a within-contig contact and a partner of at least ``min_signal``."""
    keep = np.flatnonzero((within > 0) & (max_off >= int(min_signal)))
    remap = np.full(len(names), -1, dtype=np.int32)
    remap[keep] = np.arange(int(keep.size), dtype=np.int32)
    ii: list[int] = []
    jj: list[int] = []
    nn: list[int] = []
    for key, count in edges.items():
        if count <= 0:
            continue
        a = int(remap[key >> 32])
        b = int(remap[key & 0xFFFFFFFF])
        if a < 0 or b < 0:
            continue
        ii.append(a)
        jj.append(b)
        nn.append(int(count))
    if ii:
        if max(nn) > int(np.iinfo(np.uint32).max):
            raise MacoError("a contact was counted more than 2^32 times, which this file cannot store")
        order = np.lexsort((jj, ii))
        pairs_i = np.asarray(ii, dtype=np.int32)[order]
        pairs_j = np.asarray(jj, dtype=np.int32)[order]
        counts = np.asarray(nn, dtype=np.uint32)[order]
    else:
        pairs_i = np.zeros(0, dtype=np.int32)
        pairs_j = np.zeros(0, dtype=np.int32)
        counts = np.zeros(0, dtype=np.uint32)
    return ContactGraph(
        names=tuple(names[int(i)] for i in keep.tolist()),
        lengths=np.asarray([lengths[int(i)] for i in keep.tolist()], dtype=np.int64),
        pairs_i=pairs_i,
        pairs_j=pairs_j,
        counts=counts,
    )


def build_graph(
    bam_path: str | Path,
    fasta_path: str | Path,
    *,
    min_mapq: int = 30,
    min_len: int = 1000,
    min_match: int = 30,
    min_signal: int = 2,
) -> ContactGraph:
    """Count accepted Hi-C pairs and return the contig graph."""
    bam_path = Path(bam_path)
    fasta_path = Path(fasta_path)
    if not bam_path.is_file():
        raise MacoError(f"Hi-C BAM not found: {bam_path}")
    if bam_path.stat().st_size <= 0:
        raise MacoError(f"Hi-C BAM is empty: {bam_path}")
    if not fasta_path.is_file():
        raise MacoError(f"assembly FASTA not found: {fasta_path}")
    try:
        import pysam
    except ImportError as exc:
        raise MacoError(
            "pysam is not installed. Activate the maco_env environment before counting contacts."
        ) from exc

    fasta_len = read_fasta_lengths(fasta_path)
    try:
        bam = pysam.AlignmentFile(str(bam_path), "rb")
    except (OSError, ValueError) as exc:
        raise MacoError(f"cannot read Hi-C BAM {bam_path}: {exc}") from exc
    with bam:
        try:
            sort_order = bam.header["HD"]["SO"]
        except (KeyError, TypeError, ValueError):
            sort_order = None
        if sort_order != "queryname":
            raise MacoError(
                f"{bam_path} must be sorted by query name (HD-SO:queryname). "
                "Sort it with: samtools sort -n -o MAP_HIC_SORTED.bam in.bam"
            )
        names, lengths, ref_to_local, n_short, n_missing = _candidate_references(
            bam.references or (), bam.lengths or (), fasta_len, min_len,
        )
        n = len(names)
        if n == 0:
            raise MacoError(
                f"no BAM contig of at least {min_len} bp has the same name and length "
                f"in {fasta_path}. {n_short} are shorter than the cutoff and "
                f"{n_missing} are absent from the FASTA."
            )
        bam_bytes = bam_path.stat().st_size
        started = time.perf_counter()
        drawn = started

        def _progress(n_seen: int, final: bool) -> None:
            nonlocal drawn
            now = time.perf_counter()
            if not final and now - drawn < 0.5:
                return
            drawn = now
            frac = 1.0 if final else 0.0
            if not final and bam_bytes > 0:
                try:
                    frac = (int(bam.tell()) >> 16) / bam_bytes
                except (OSError, ValueError, OverflowError):
                    frac = 0.0
            _draw_alignment_bar(n_seen, frac, now - started, final=final)

        within, max_off, edges, n_inter, n_intra, n_poor, n_orphan = _count_pairs(
            bam.fetch(until_eof=True), ref_to_local, n, min_mapq, min_match, _progress,
        )
    if n_inter == 0 and n_intra == 0:
        if n_orphan and not n_poor:
            raise MacoError(
                f"{bam_path} has no read pair that shares a query name "
                f"({fmt_int(n_orphan)} primary reads were unpaired). "
                "Sort the BAM by query name: samtools sort -n -o MAP_HIC_SORTED.bam in.bam"
            )
        if n_poor and not n_orphan:
            raise MacoError(
                f"{bam_path} has primary alignments, but none passed "
                f"MAPQ >= {min_mapq} and a {min_match} bp 5' match "
                f"({fmt_int(n_poor)} pairs were below that threshold)."
            )
        if n_orphan and n_poor:
            raise MacoError(
                f"{bam_path} produced no accepted Hi-C pair. "
                f"{fmt_int(n_orphan)} primary reads had no same-name mate, and "
                f"{fmt_int(n_poor)} pairs were below MAPQ {min_mapq} or the "
                f"{min_match} bp 5' match. Confirm the BAM is name-sorted: "
                "samtools sort -n -o MAP_HIC_SORTED.bam in.bam"
            )
        raise MacoError(f"{bam_path} has no primary alignments.")
    graph = _compact_graph(names, lengths, within, max_off, edges, min_signal)
    if not graph.names:
        raise MacoError(
            "no contig was kept. A contig must be at least "
            f"{fmt_int(min_len)} bp, have a within-contig Hi-C contact, and at least "
            f"{fmt_int(min_signal)} pairs with one other contig "
            f"(MAPQ >= {fmt_int(min_mapq)}, 5' match >= {fmt_int(min_match)} bp). "
            f"The BAM had {fmt_int(n_inter)} inter-contig pairs and "
            f"{fmt_int(n_intra)} intra-contig pairs."
        )
    if n_short:
        log_field("Contigs below cutoff", f"{fmt_int(n_short)} shorter than {fmt_int(min_len)} bp")
    if n_missing:
        log_field("Contigs absent from assembly", fmt_int(n_missing))
    log_field("Contigs", fmt_int(len(graph.names)))
    log_field("Undirected contacts", fmt_int(int(graph.counts.size)))
    log_field("Inter-contig pairs", fmt_int(n_inter))
    log_field("Intra-contig pairs", fmt_int(n_intra))
    if n_poor:
        log_field("Pairs below threshold", fmt_int(n_poor))
    if n_orphan:
        log_field("Unpaired reads", fmt_int(n_orphan))
    return graph


def write_prepared_graph(
    bam_path: str | Path,
    fasta_path: str | Path,
    out_path: str | Path,
    *,
    min_mapq: int = 30,
    min_len: int = 1000,
    min_match: int = 30,
    min_signal: int = 2,
    announce: bool = True,
) -> Path:
    """Build the graph and write it to ``out_path``."""
    graph = build_graph(
        bam_path,
        fasta_path,
        min_mapq=min_mapq,
        min_len=min_len,
        min_match=min_match,
        min_signal=min_signal,
    )
    out = save_graph(out_path, graph)
    if announce:
        log_title("Output")
        log_field("Contact graph", out)
    return out


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Count Hi-C pairs into one compressed MACO graph.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    default_out = Path(__file__).resolve().parent.parent / "output" / "graph.npz"
    parser.add_argument("--bam", required=True, help="Query-name-sorted Hi-C BAM")
    parser.add_argument("--fasta", required=True, help="Assembly FASTA matching the BAM references")
    parser.add_argument("--out", default=str(default_out), help="Output graph (.npz)")
    parser.add_argument("--min-mapq", type=int, default=30)
    parser.add_argument("--min-len", type=int, default=1000)
    parser.add_argument("--min-match", type=int, default=30)
    parser.add_argument("--min-signal", type=int, default=2)
    args = parser.parse_args()
    require_nonnegative({
        "--min-mapq": args.min_mapq,
        "--min-len": args.min_len,
        "--min-match": args.min_match,
        "--min-signal": args.min_signal,
    })
    log_title("MACO")
    log_note("Marker-and-composition-aware meta-Hi-C contact normalization")
    log_title("Contacts")
    log_field("Hi-C BAM", args.bam)
    log_field("Assembly", args.fasta)
    write_prepared_graph(
        args.bam,
        args.fasta,
        args.out,
        min_mapq=args.min_mapq,
        min_len=args.min_len,
        min_match=args.min_match,
        min_signal=args.min_signal,
    )


if __name__ == "__main__":
    run_cli(main)
