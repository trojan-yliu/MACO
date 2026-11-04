"""Shared records for the MACO package.

Counting, the weight, and binning pass contig names and undirected
edges through this module. It does not score contacts, and it does
not cluster them.

Records:

    contact graph
        Contig names, lengths, and undirected inter-contig counts.
        pairs_i is the lower index. The within-contig diagonal is
        not stored. prepare can write this record as graph.npz inside --output.
        norm keeps it in memory and does not write it.

    contact files
        One compressed list of positive undirected values, with the
        full contig list still attached. Normalization writes two of
        these: degree_normalized_contacts.npz for Z and
        final_contacts.npz for w. A zero value is omitted, and an
        index still refers to the original contig list.

    log
        Section titles, one-line notes, and aligned fields. Every
        command prints through these helpers, so the sections line up.

    errors
        MacoError is an input or environment problem. A command prints
        it and stops. A programming error is not this type, so it still
        shows a traceback.
"""

from __future__ import annotations

import gzip
import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np

GRAPH_FORMAT = "maco-graph-v1"


class MacoError(Exception):
    """An input or environment problem the user can fix."""


def run_cli(main) -> None:
    """Run ``main`` and print :class:`MacoError` without a traceback."""
    try:
        main()
    except MacoError as exc:
        print(f"[ERROR] {exc}", file=sys.stderr)
        raise SystemExit(1) from None
    except KeyboardInterrupt:
        print("\n[ERROR] interrupted.", file=sys.stderr)
        raise SystemExit(130) from None


def require_nonnegative(flags: dict[str, int]) -> None:
    """Reject a cutoff that cannot mean what the user asked for."""
    for flag, value in flags.items():
        if int(value) < 0:
            raise MacoError(f"{flag} must be >= 0, got {value}")


@dataclass(frozen=True)
class ContactGraph:
    """Contigs and the undirected pairs that connect them.

    ``pairs_i[k] < pairs_j[k]`` indexes ``names``. ``counts[k]`` is the
    number of accepted Hi-C read pairs on that edge. The diagonal is absent.
    """

    names: tuple[str, ...]
    lengths: np.ndarray
    pairs_i: np.ndarray
    pairs_j: np.ndarray
    counts: np.ndarray

    def __post_init__(self) -> None:
        n = len(self.names)
        if int(self.lengths.shape[0]) != n:
            raise ValueError(f"lengths {self.lengths.shape[0]} != names {n}")
        e = int(self.pairs_i.shape[0])
        if self.pairs_j.shape[0] != e or self.counts.shape[0] != e:
            raise ValueError("edge arrays have different lengths")
        if e and (np.any(self.pairs_i < 0) or np.any(self.pairs_j >= n)):
            raise ValueError("edge endpoint outside the contig list")
        if e and np.any(self.pairs_i >= self.pairs_j):
            raise ValueError("edges must be stored with pairs_i < pairs_j")


def read_fasta_lengths(path: str | Path) -> dict[str, int]:
    """Map each FASTA record id to its length.

    The id is the first token of the header, matching BioPython ``SeqRecord.id``.
    ``.gz`` is read directly. The sequence itself is not stored.
    """
    path = Path(path)
    if not path.is_file():
        raise MacoError(f"FASTA not found: {path}")
    opener = gzip.open if path.suffix.lower() == ".gz" else open
    lengths: dict[str, int] = {}
    name: str | None = None
    n = 0
    try:
        with opener(path, "rt", encoding="utf-8", errors="replace") as handle:
            for line in handle:
                if line.startswith(">"):
                    if name is not None:
                        lengths[name] = n
                    token = line[1:].split()
                    name = token[0] if token else ""
                    if not name:
                        raise MacoError(f"empty FASTA header in {path}")
                    if name in lengths:
                        raise MacoError(f"duplicate FASTA id {name} in {path}")
                    n = 0
                elif name is not None:
                    n += sum(1 for ch in line if not ch.isspace())
            if name is not None:
                lengths[name] = n
    except MacoError:
        raise
    except OSError as exc:
        raise MacoError(f"cannot read FASTA {path}: {exc}") from exc
    if not lengths:
        raise MacoError(f"FASTA has no records: {path}")
    return lengths


def _name_array(names: tuple[str, ...]) -> np.ndarray:
    """Unicode array of contig ids. An empty graph stays a string array."""
    if not names:
        return np.asarray([], dtype="U1")
    width = max(1, max(len(name) for name in names))
    return np.asarray(names, dtype=f"U{width}")


def _savez_compressed(path: Path, **payload) -> None:
    """Write an archive beside ``path``, then replace it.

    A failed write leaves the previous file in place.
    """
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{path.name}.tmp.npz")
    try:
        np.savez_compressed(tmp, **payload)
        tmp.replace(path)
    except Exception:
        tmp.unlink(missing_ok=True)
        raise


def save_graph(path: str | Path, graph: ContactGraph) -> Path:
    """Write ``graph`` as one compressed NumPy archive."""
    path = Path(path)
    if not path.name.endswith(".npz"):
        path = path.with_name(path.name + ".npz")
    if graph.counts.size and int(graph.counts.max()) > np.iinfo(np.uint32).max:
        raise ValueError("an edge count does not fit in uint32")
    _savez_compressed(
        path,
        format=np.asarray(GRAPH_FORMAT),
        contig_names=_name_array(graph.names),
        contig_len=np.ascontiguousarray(graph.lengths, dtype=np.int64),
        pairs_i=np.ascontiguousarray(graph.pairs_i, dtype=np.int32),
        pairs_j=np.ascontiguousarray(graph.pairs_j, dtype=np.int32),
        n=np.ascontiguousarray(graph.counts, dtype=np.uint32),
    )
    return path


def load_graph(path: str | Path) -> ContactGraph:
    """Read a graph written by :func:`save_graph`."""
    path = Path(path)
    if not path.is_file():
        raise MacoError(f"contact graph not found: {path}")
    try:
        with np.load(path, allow_pickle=False) as blob:
            files = set(blob.files)
            if "format" in files:
                fmt = str(blob["format"])
                if fmt != GRAPH_FORMAT:
                    if fmt == "maco-final-v1":
                        hint = (
                            " This file is the MACO weight, not the counted graph. "
                            "Run: python maco.py bin --bam BAM --fasta FASTA"
                        )
                    elif fmt == "maco-degree-normalized-v1":
                        hint = " This file is the degree-normalized contact, not the counted graph."
                    else:
                        hint = " Pass a graph written by prepare, or run bin --bam BAM --fasta FASTA."
                    raise MacoError(
                        f"{path} has format {fmt!r}, expected {GRAPH_FORMAT!r}.{hint}"
                    )
            missing = {"format", "contig_names", "contig_len", "pairs_i", "pairs_j", "n"} - files
            if missing:
                raise MacoError(f"{path} is missing {sorted(missing)}")
            names = tuple(str(x) for x in blob["contig_names"].tolist())
            try:
                return ContactGraph(
                    names=names,
                    lengths=np.asarray(blob["contig_len"], dtype=np.int64),
                    pairs_i=np.asarray(blob["pairs_i"], dtype=np.int32),
                    pairs_j=np.asarray(blob["pairs_j"], dtype=np.int32),
                    counts=np.asarray(blob["n"], dtype=np.uint32),
                )
            except ValueError as exc:
                raise MacoError(f"contact graph {path} is not usable: {exc}") from exc
    except MacoError:
        raise
    except (OSError, ValueError) as exc:
        raise MacoError(f"cannot read contact graph {path}: {exc}") from exc


def save_named_edges(
    path: str | Path,
    names,
    pairs_i: np.ndarray,
    pairs_j: np.ndarray,
    values: np.ndarray,
    *,
    key: str,
    fmt: str,
    lengths: np.ndarray | None = None,
) -> Path:
    """Write one compressed undirected edge list.

    Only finite, positive values are stored. Endpoints are ordered so
    ``pairs_i < pairs_j``. ``names`` stays the full contig list, so an
    index still refers to that list after edges are dropped.
    """
    path = Path(path)
    if not path.name.endswith(".npz"):
        path = path.with_name(path.name + ".npz")
    stored = tuple(str(x) for x in names)
    ii = np.ascontiguousarray(pairs_i, dtype=np.int32).ravel()
    jj = np.ascontiguousarray(pairs_j, dtype=np.int32).ravel()
    vv = np.ascontiguousarray(values, dtype=np.float64).ravel()
    if ii.shape[0] != jj.shape[0] or ii.shape[0] != vv.shape[0]:
        raise ValueError(f"{key}: edge arrays have different lengths")
    if lengths is not None and int(np.asarray(lengths).shape[0]) != len(stored):
        raise ValueError(f"{key}: lengths {len(lengths)} != names {len(stored)}")
    keep = np.isfinite(vv) & (vv > 0.0)
    ii, jj, vv = ii[keep], jj[keep], vv[keep]
    swap = ii > jj
    if np.any(swap):
        ii = ii.copy()
        jj = jj.copy()
        ii[swap], jj[swap] = jj[swap], ii[swap]
    payload = {
        "format": np.asarray(fmt),
        "contig_names": _name_array(stored),
        "pairs_i": np.ascontiguousarray(ii, dtype=np.int32),
        "pairs_j": np.ascontiguousarray(jj, dtype=np.int32),
        key: np.ascontiguousarray(vv, dtype=np.float64),
    }
    if lengths is not None:
        payload["contig_len"] = np.ascontiguousarray(lengths, dtype=np.float64)
    _savez_compressed(path, **payload)
    return path


def log_title(title: str) -> None:
    """Print one section heading."""
    print(f"\n{title}", flush=True)


def log_note(text: str) -> None:
    """Print one unlabelled line under the current section."""
    print(f"  {text}", flush=True)


def log_field(name: str, value: object) -> None:
    """Print one aligned field."""
    print(f"  {str(name):<28}{value}", flush=True)


def fmt_int(value: int) -> str:
    """Group an integer with thousands separators."""
    return f"{int(value):,}"


def fmt_real(value: float) -> str:
    """Format a methods quantity without trailing noise."""
    number = float(value)
    magnitude = abs(number)
    if magnitude >= 100.0:
        return f"{number:,.2f}"
    return f"{number:.4g}"


def subset_graph(graph: ContactGraph, min_len: int) -> ContactGraph:
    """Drop contigs shorter than ``min_len`` and the edges that touch them.

    ``min_len <= 0`` returns ``graph`` unchanged. Contig order is preserved.
    """
    if int(min_len) <= 0:
        return graph
    keep = np.flatnonzero(graph.lengths >= int(min_len))
    if int(keep.size) == len(graph.names):
        return graph
    remap = np.full(len(graph.names), -1, dtype=np.int32)
    remap[keep] = np.arange(int(keep.size), dtype=np.int32)
    if graph.pairs_i.size:
        ii = remap[graph.pairs_i]
        jj = remap[graph.pairs_j]
        ok = (ii >= 0) & (jj >= 0) & (graph.counts > 0)
        ii, jj, nn = ii[ok], jj[ok], graph.counts[ok]
    else:
        ii = np.zeros(0, dtype=np.int32)
        jj = np.zeros(0, dtype=np.int32)
        nn = np.zeros(0, dtype=np.uint32)
    names = tuple(graph.names[int(i)] for i in keep.tolist())
    return ContactGraph(
        names=names,
        lengths=np.ascontiguousarray(graph.lengths[keep], dtype=np.int64),
        pairs_i=np.ascontiguousarray(ii, dtype=np.int32),
        pairs_j=np.ascontiguousarray(jj, dtype=np.int32),
        counts=np.ascontiguousarray(nn, dtype=np.uint32),
    )
