#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""MACO: MArker- and COmposition-aware normalization of metagenomic Hi-C.

MACO turns unique-mapped, undirected Hi-C counts into one weight for
contig binning. The degree of a contig is the number of read pairs
that link it to any other contig, and the degree-normalized contact
is Z = n / sqrt(k_i k_j). Single-copy markers then give the expected
number of conflicts C. A marker-carrying contig is assigned to itself,
and any other contig is assigned to the copy that one step on Z is
most likely to reach. Tetranucleotide agreement is the positive cube
of the cosine of the 136 tetramer vectors. The composition exponent
c places that agreement on the robust scale of the marker-adjusted
strengths. The ligation support t is the larger of the shared-partner
support and the direct support 1 - exp(-Z). The weight is
w = Z * exp(-C + t*c) when Z > 0 and -C + t*c > 0, and 0 otherwise.
The counted graph stays in memory. The degree-normalized contacts and
the weight are the two files written by normalization.

Commands:

    norm
        Read a query-name-sorted Hi-C BAM and the assembly FASTA.
        Count the contact graph, search Scripts/marker.hmm, fit the
        weight, and write both contact files under --output/normed_contacts.
        degree_normalized_contacts.npz is Z. final_contacts.npz is w.
        The graph itself is not written. --output is required.

    bin
        Run norm, then cluster final_contacts.npz with Infomap. The
        clustering is two-level and undirected, with one trial, seed
        42, and Markov time 1. A module is written only when its
        contigs sum to at least 150 kb. CheckM is not run, and bins
        are not split. FASTA bins go to --output/binning_results_infomap,
        from bin0000.fasta on. This command does not read the
        degree-normalized file. --output is required.

    demo
        Run norm and then bin on the bundled example in Demo/data.
        The inputs are the assembly FASTA, the name-sorted BAM, and
        markers.tsv. Contacts go to Demo/demo_output/normed_contacts.
        Infomap bins go to Demo/demo_output/binning_results_infomap.
        This is the only command that writes inside the MACO directory.

    prepare
        Count the same graph and search the same markers as norm, then
        write the graph to --output/graph.npz and the marker table to
        --output/markers/markers.tsv. A later norm uses that table for
        this graph. Use prepare only when the graph itself should be
        kept. --output is required.

    check
        Check the 136 tetramer features and the contact weight on
        small constructed cases. No BAM or assembly is required.

Yangyang Liu (yliu9184@usc.edu)
Department of Quantitative and Computational Biology
University of Southern California
October 2026
"""

from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path
from typing import Optional


def configure_threads() -> int:
    """Pin BLAS and Numba to the Slurm allocation before NumPy loads."""
    raw = (
        os.environ.get("MACO_THREADS")
        or os.environ.get("SLURM_CPUS_PER_TASK")
    )
    n = max(1, int(raw)) if raw else max(1, os.cpu_count() or 1)
    n_s = str(n)
    for key in (
        "OMP_NUM_THREADS",
        "MKL_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "NUMEXPR_NUM_THREADS",
        "VECLIB_MAXIMUM_THREADS",
        "NUMBA_NUM_THREADS",
    ):
        os.environ.setdefault(key, n_s)
    os.environ.setdefault("OMP_MAX_ACTIVE_LEVELS", "1")
    os.environ.setdefault("MKL_DYNAMIC", "FALSE")
    return n


N_THREADS = configure_threads()

_SCRIPTS = Path(__file__).resolve().parent / "Scripts"
if str(_SCRIPTS) not in sys.path:
    sys.path.insert(0, str(_SCRIPTS))

import numpy as np

from utils import (
    ContactGraph,
    MacoError,
    fmt_int,
    load_graph,
    log_field,
    log_note,
    log_title,
    require_nonnegative,
    run_cli,
    subset_graph,
)
from weight import (
    ENGINE_MACO,
    MacoFit,
    _check_tetra,
    infer_assembly_mode,
    load_canonical_4mer,
    load_marker_copies,
    maco_score,
    marker_mean_rows,
    resolve_assembly_fasta,
    resolve_marker_path,
    self_check,
    write_apply_products,
)

def _universe_from_graph(graph: ContactGraph, min_contig_len: int, source: str):
    """Drop short contigs and return the arrays the fit reads."""
    n_before = len(graph.names)
    graph = subset_graph(graph, min_contig_len)
    n_drop = n_before - len(graph.names)
    if n_drop:
        log_field(
            "Contigs removed",
            f"{fmt_int(n_drop)} shorter than {fmt_int(min_contig_len)} bp",
        )
    if not graph.names:
        raise MacoError(
            f"no contigs remain in {source} after the length cutoff. "
            "Lower --min-contig-len, or check that the graph still has long contigs."
        )
    return (
        list(graph.names),
        np.asarray(graph.lengths, dtype=np.float64),
        graph.pairs_i,
        graph.pairs_j,
        np.asarray(graph.counts, dtype=np.float64),
    )


def _load_universe(graph_path: str, min_contig_len: int = 1000):
    """Load a counted graph from disk and drop short contigs."""
    path = Path(graph_path)
    if not path.is_file():
        raise MacoError(
            f"contact graph not found: {path}\n"
            "Build it with: python maco.py norm --bam BAM --fasta FASTA"
        )
    return _universe_from_graph(load_graph(path), min_contig_len, str(path))


def _min_contig_len(args: argparse.Namespace, model_dir=None) -> int:
    """CLI value, else the cutoff persisted with the model, else 1000 bp."""
    cli = getattr(args, "min_contig_len", None)
    if cli is not None:
        return int(cli)
    if model_dir is not None:
        meta_path = Path(model_dir) / "train_meta.json"
        if meta_path.is_file():
            with open(meta_path) as f:
                blob = json.load(f)
            if blob.get("min_contig_len") is not None:
                return int(blob["min_contig_len"])
        npz = Path(model_dir) / "model.npz"
        if npz.is_file():
            with np.load(npz, allow_pickle=True) as z:
                if "min_contig_len" in z.files:
                    return int(np.asarray(z["min_contig_len"]).item())
    return 1000


_HERE = Path(__file__).resolve().parent
_MARKER_HMM = _SCRIPTS / "marker.hmm"
_DEMO_DATA = _HERE / "Demo" / "data"
_DEMO_OUT = _HERE / "Demo" / "demo_output"

CLUSTER_SIM_ROOT = Path("/project2/fsun_106/yangyang/Metagenomics/simulation_data")
CLUSTER_SHEEP_ROOT = Path("/project2/fsun_106/yangyang/Metagenomics/sheep_gut")
CLUSTER_ANTARCTIC_ROOT = Path("/project2/fsun_106/yangyang/Metagenomics/antarctic")
SIMULATION_PLATFORMS = ("ont", "pacbio")
ANTARCTIC_SITES = ("melbourne", "rittmann")


def _package_root() -> Path:
    """Directory that contains maco.py. A copy sitting in main/ uses its parent."""
    if _HERE.name == "main":
        return _HERE.parent
    return _HERE


def _simulation_base(root: Optional[Path] = None) -> Path:
    root = Path(root) if root is not None else _package_root()
    env = os.environ.get("SIMULATION_DATA")
    if env:
        return Path(env)
    if CLUSTER_SIM_ROOT.is_dir():
        return CLUSTER_SIM_ROOT
    return root.parent


def _normalize_data(raw: Optional[str]) -> Optional[str]:
    if raw is None or str(raw).strip() == "":
        return None
    s = str(raw).strip().lower().replace("-", "_")
    if s in {"sheep", "sheep_gut", "prjna595610"}:
        return "sheep_gut"
    if s in {"melbourne", "mount_melbourne", "antarctic_melbourne"}:
        return "melbourne"
    if s in {"rittmann", "mount_rittmann", "antarctic_rittmann"}:
        return "rittmann"
    raise MacoError(
        f"unknown --data '{raw}' (expected sheep_gut, melbourne, or rittmann)"
    )


def _sheep_root() -> Path:
    """Dataset root that holds output/ and assembly/."""
    root = _package_root()
    env = os.environ.get("SHEEP_GUT_ROOT")
    if env:
        return Path(env)
    if CLUSTER_SHEEP_ROOT.is_dir():
        return CLUSTER_SHEEP_ROOT
    if root.parent.name == "sheep_gut":
        return root.parent
    raise MacoError(
        "sheep_gut dataset not found. "
        f"Expected {CLUSTER_SHEEP_ROOT}, or set SHEEP_GUT_ROOT."
    )


def _antarctic_root() -> Path:
    """Dataset root that holds melbourne/ and rittmann/."""
    root = _package_root()
    env = os.environ.get("ANTARCTIC_ROOT")
    if env:
        return Path(env)
    if CLUSTER_ANTARCTIC_ROOT.is_dir():
        return CLUSTER_ANTARCTIC_ROOT
    if root.parent.name == "antarctic":
        return root.parent
    raise MacoError(
        "antarctic dataset not found. "
        f"Expected {CLUSTER_ANTARCTIC_ROOT}, or set ANTARCTIC_ROOT."
    )


def _hifi_fasta(sample: Path) -> Optional[Path]:
    named = (
        sample / "preprocessing_data" / "pilon_polish" / "pilon_polished_contigs.fasta",
        sample / "preprocessing_data" / "flye_assembly" / "assembly.fasta",
        sample / "assembly" / "assembly.fasta",
        sample / "assembly" / "flye.v29.sheep_gut.hifi.250g.fasta",
    )
    for path in named:
        if path.is_file() and path.stat().st_size > 0:
            return path
    assembly = sample / "assembly"
    if assembly.is_dir():
        for path in sorted(assembly.glob("*.fasta")) + sorted(assembly.glob("*.fa")) + sorted(assembly.glob("*.fna")):
            if path.is_file() and path.stat().st_size > 0:
                return path
    return None


def _normalize_simulation(raw: Optional[str]) -> Optional[str]:
    if raw is None or str(raw).strip() == "":
        return None
    s = str(raw).strip().lower().replace("-", "_")
    if s in {"ont", "nano", "nanopore", "mock_ont", "mock_nanopore"}:
        return "ont"
    if s in {"pacbio", "pb", "hifi", "ccs", "mock_pacbio"}:
        return "pacbio"
    raise MacoError(
        f"unknown --simulation '{raw}' (expected ont or pacbio)"
    )


def _sample_dir(args: argparse.Namespace) -> Optional[str]:
    explicit = getattr(args, "sample_dir", None)
    sim = _normalize_simulation(getattr(args, "simulation", None))
    if sim is not None:
        return str(Path(explicit) if explicit else (_simulation_base() / sim))
    if explicit:
        return explicit
    return None


def _apply_hifi_site(args: argparse.Namespace, sample: Path, data: str) -> None:
    """Point MACO at one HiFi Flye + Hi-C sample tree."""
    args.sample_dir = str(sample)
    args.data = data
    if not getattr(args, "mode", None):
        args.mode = "lr"
    if str(getattr(args, "mode", "")).lower() == "sr":
        raise MacoError(
            f"--data {data} is the HiFi Flye tree; do not pass --mode sr"
        )
    if not getattr(args, "graph", None):
        args.graph = str(sample / "output" / "maco_graph.npz")
    if not _fasta_arg(args):
        fasta = _hifi_fasta(sample)
        if fasta is not None:
            args.fasta = str(fasta)


def _apply_data_defaults(args: argparse.Namespace) -> Optional[str]:
    """Fill the input graph for --data sheep_gut|melbourne|rittmann."""
    data = _normalize_data(getattr(args, "data", None))
    if data is None:
        return None
    sim = _normalize_simulation(getattr(args, "simulation", None))
    if sim is not None:
        raise MacoError("pass only one of --simulation and --data")
    if getattr(args, "_data_applied", False):
        return data
    if data in ANTARCTIC_SITES:
        sample = _antarctic_root() / data
        _apply_hifi_site(args, sample, data)
    else:
        sample = _sheep_root()
        _apply_hifi_site(args, sample, data)
    args._data_applied = True
    log_title("Dataset")
    log_field("Name", data)
    log_field("Sample", sample)
    return data


def _apply_simulation_defaults(args: argparse.Namespace) -> Optional[str]:
    """Fill the input graph when --simulation ont|pacbio is set."""
    sim = _normalize_simulation(getattr(args, "simulation", None))
    if sim is None:
        return None
    if getattr(args, "_simulation_applied", False):
        return sim
    sample = Path(_sample_dir(args) or (_simulation_base() / sim))
    args.sample_dir = str(sample)
    if not getattr(args, "mode", None):
        args.mode = "lr"
    if not getattr(args, "graph", None):
        args.graph = str(sample / "output" / "maco_graph.npz")
    args._simulation_applied = True
    log_title("Dataset")
    log_field("Simulation", sim)
    log_field("Sample", sample)
    return sim


def _require_io(args: argparse.Namespace) -> None:
    _apply_data_defaults(args)
    _apply_simulation_defaults(args)
    if getattr(args, "counted_graph", None) is None and not getattr(args, "graph", None):
        raise MacoError(
            "pass --bam and --fasta. "
            "An existing graph can be passed with --graph "
            "(or --simulation ont|pacbio, or --data sheep_gut|melbourne|rittmann)."
        )


def _fasta_arg(args: argparse.Namespace) -> Optional[str]:
    return getattr(args, "fasta", None)


def _reject_mixed_sources(args: argparse.Namespace) -> None:
    """Refuse two selectors that would score different contact graphs."""
    bam = getattr(args, "bam", None)
    graph = getattr(args, "graph", None)
    sim = _normalize_simulation(getattr(args, "simulation", None))
    data = _normalize_data(getattr(args, "data", None))
    if sim is not None and data is not None:
        raise MacoError("pass only one of --simulation and --data")
    if bam and (graph or sim is not None or data is not None):
        raise MacoError(
            "pass --bam with --fasta, or pass one of --graph, --simulation, or --data. "
            "Those options select different contact graphs."
        )


def _counting_min_len(args: argparse.Namespace) -> int:
    """Length cutoff used while counting. The fit cutoff wins when it is stricter."""
    count_len = int(getattr(args, "min_len", 1000))
    fit_len = getattr(args, "min_contig_len", None)
    if fit_len is not None and int(fit_len) > count_len:
        return int(fit_len)
    return count_len


def _attach_prepared_markers(args: argparse.Namespace, graph: ContactGraph, marker_dir: Optional[Path] = None) -> None:
    """Use the on-disk marker table only when it was built for this graph."""
    if getattr(args, "markers", None):
        return
    from search_marker import names_sha256, read_marker_stamp, same_identity

    directory = Path(marker_dir) if marker_dir is not None else _markers_dir(args)
    table = directory / "markers.tsv"
    if not table.is_file():
        return
    stamp = read_marker_stamp(directory)
    if stamp is None:
        args.markers = str(table)
        return
    if stamp.get("names_sha256") != names_sha256(graph.names):
        args._marker_stamp_mismatch = "different"
        return
    fasta = _fasta_arg(args)
    recorded = stamp.get("fasta") or {}
    recorded_path = str(recorded.get("path", ""))
    if fasta:
        if not same_identity(fasta, recorded):
            raise MacoError(
                f"{table} was built from {recorded_path or 'another assembly'}, "
                f"not the current {fasta}. Pass --markers for this assembly, "
                "or rerun marker search."
            )
    else:
        if not recorded_path or not Path(recorded_path).is_file():
            raise MacoError(
                f"{table} was built from {recorded_path or 'an assembly'} that is not available. "
                "Pass --fasta and --markers for this run."
            )
        if not same_identity(recorded_path, recorded):
            raise MacoError(
                f"{table} was built from an older copy of {recorded_path}. "
                "The assembly has changed. Pass --fasta and --markers, or rerun marker search."
            )
        args.fasta = recorded_path
    args.markers = str(table)


def _marker_not_found(exc: MacoError, args: argparse.Namespace) -> MacoError:
    """Point at a leftover marker table when it cannot be used with this graph."""
    reason = getattr(args, "_marker_stamp_mismatch", None)
    table = _marker_table(args)
    if reason not in {"missing", "different"} or table is None or not table.is_file():
        return exc
    if reason == "missing":
        detail = (
            f"{table} has no record of which assembly and contig set it came from. "
            "Pass --markers, or run prepare again so the table is rebuilt."
        )
    else:
        detail = (
            f"{table} is present, but it does not belong to this contact graph. "
            "Pass --markers, or run prepare on this graph so the table is rebuilt."
        )
    return MacoError(f"{exc}\n{detail}")


def train(args: argparse.Namespace):
    """Fit MACO on the prepared graph and return the scored edges."""
    _require_io(args)
    min_contig_len = _min_contig_len(args)
    counted = getattr(args, "counted_graph", None)
    if counted is not None:
        raw = counted
        contacts_path = None
        source = "the Hi-C BAM"
    else:
        path = Path(args.graph)
        if not path.is_file():
            raise MacoError(
                f"contact graph not found: {path}\n"
                "Build it with: python maco.py norm --bam BAM --fasta FASTA --output DIR"
            )
        raw = load_graph(path)
        contacts_path = args.graph
        source = str(path)
    _attach_prepared_markers(args, raw)
    contigs, contig_len, pairs_i, pairs_j, O_raw = _universe_from_graph(
        raw, min_contig_len, source,
    )
    n_nodes = len(contigs)
    n_unique = np.clip(np.asarray(O_raw, dtype=np.float64), 0.0, None)
    sample_dir = _sample_dir(args)
    assembly_mode = infer_assembly_mode(
        mode=getattr(args, "mode", None),
        sample_dir=sample_dir,
        contacts=contacts_path,
        package_root=_package_root(),
    )
    if not getattr(args, "_contacts_logged", False):
        log_title("Contacts")
        if contacts_path:
            log_field("Contact graph", contacts_path)
        log_field("Contigs", fmt_int(n_nodes))
        log_field("Undirected contacts", fmt_int(len(n_unique)))
        if assembly_mode and not getattr(args, "mode", None):
            layout = "short-read assembly" if assembly_mode == "sr" else "long-read assembly"
            log_field("Assembly layout", layout)
    try:
        marker_path = resolve_marker_path(
            markers=getattr(args, "markers", None),
            sample_dir=sample_dir,
            assembly_mode=assembly_mode,
            package_root=_package_root(),
        )
    except MacoError as exc:
        raise _marker_not_found(exc, args) from exc
    copies = load_marker_copies(marker_path, contigs)
    n_multi = sum(1 for v in copies.values() if int(v.size) >= 2)
    if n_multi == 0:
        raise MacoError(
            "MACO needs at least one marker family on two or more contigs "
            f"in the contact graph. {marker_path} has none. "
            "A marker found on only one contig identifies no second genome and is omitted."
        )
    if not getattr(args, "_markers_logged", False):
        log_title("Markers")
        log_field("Table", marker_path)
    fasta = resolve_assembly_fasta(
        fasta=_fasta_arg(args),
        sample_dir=sample_dir,
        contacts=contacts_path,
        assembly_mode=assembly_mode,
        package_root=_package_root(),
    )
    args.fasta = str(fasta)
    marked = marker_mean_rows(n_nodes, copies)
    T, tnf_stats = load_canonical_4mer(contigs, fasta, mean_rows=marked)
    log_title("Composition")
    log_field("Tetramer features", f"{int(tnf_stats['tnf_dim'])} dimensions")
    log_field(
        "Contigs matched",
        f"{fmt_int(tnf_stats['tnf_n_matched'])} / {fmt_int(n_nodes)}",
    )
    log_field("Sequence", f"{fmt_int(tnf_stats['tnf_bases'])} bp")
    log_field("Centering contigs", f"{fmt_int(tnf_stats['tnf_mean_rows'])} marker-carrying contigs")
    log_field("Scaling", f"all {fmt_int(n_nodes)} contigs")
    if int(tnf_stats["tnf_n_empty"]):
        log_field("Contigs without a 4-mer", fmt_int(tnf_stats["tnf_n_empty"]))
    result = maco_score(
        n_nodes, pairs_i, pairs_j, n_unique, copies,
        T=T,
        seed=int(getattr(args, "seed", 42)), log=print,
    )
    n_edges = int(pairs_i.size)
    if int(result.z.size) != n_edges:
        raise RuntimeError(
            f"score length {int(result.z.size)} != edge list {n_edges}"
        )
    extras = {
        "engine": ENGINE_MACO,
        "score_engine": ENGINE_MACO,
        "score_observation": "n_unique",
        "markers": str(marker_path),
        "fasta": str(fasta),
        "maco": result.stats,
        "tnf": tnf_stats,
    }
    fit = MacoFit(
        n_unique=n_unique,
        score=result.z,
        k=result.k,
        d_node=result.d_node,
        z_sn=result.z_sn,
        coll=result.coll,
        s_tnf=result.s_tnf,
        contig_len=contig_len,
        extras=extras,
    )
    return contigs, pairs_i, pairs_j, fit


def _output_root(args: argparse.Namespace) -> Path:
    """Directory the user named with --output. There is no package default."""
    raw = getattr(args, "output", None)
    if raw is None or str(raw).strip() == "":
        raise MacoError(
            "pass --output DIR. MACO does not write next to maco.py."
        )
    return Path(raw)


def _normed_dir(args: argparse.Namespace) -> Path:
    raw = getattr(args, "normed_dir", None)
    if raw:
        return Path(raw)
    return _output_root(args) / "normed_contacts"


def _markers_dir(args: argparse.Namespace) -> Path:
    return _output_root(args) / "markers"


def _marker_table(args: argparse.Namespace) -> Optional[Path]:
    if not getattr(args, "output", None):
        return None
    return _markers_dir(args) / "markers.tsv"


def _bin_dir(args: argparse.Namespace) -> Path:
    return _output_root(args) / "binning_results_infomap"


def _graph_out(args: argparse.Namespace) -> Path:
    return _output_root(args) / "graph.npz"


def run_prepare(
    bam: str,
    fasta: str,
    *,
    marker_dir: Path,
    min_mapq: int = 30,
    min_len: int = 1000,
    min_match: int = 30,
    min_signal: int = 2,
    markers: Optional[str] = None,
) -> ContactGraph:
    """Count the Hi-C graph in memory and search markers.

    ``markers`` skips the search and keeps the table the caller passed.
    """
    from prepare import build_graph
    from search_marker import search_markers

    graph = build_graph(
        bam,
        fasta,
        min_mapq=min_mapq,
        min_len=min_len,
        min_match=min_match,
        min_signal=min_signal,
    )
    if markers:
        table = Path(markers)
        if not table.is_file():
            raise MacoError(f"marker table not found: {table}")
        try:
            empty = table.stat().st_size <= 0
        except OSError as exc:
            raise MacoError(f"cannot read marker table {table}: {exc}") from exc
        if empty:
            raise MacoError(f"marker table is empty: {table}")
        log_title("Markers")
        log_field("Table", table)
        return graph
    search_markers(
        fasta,
        outdir=marker_dir,
        hmm=_MARKER_HMM,
        threads=N_THREADS,
        allowed=set(graph.names),
    )
    return graph


def _banner() -> None:
    log_title("MACO")
    log_note("Marker-and-composition-aware meta-Hi-C contact normalization")


def norm(args: argparse.Namespace) -> None:
    """Build the graph when a BAM is given, then write the two contact files."""
    if not getattr(args, "_banner", False):
        _banner()
    _reject_mixed_sources(args)
    bam = getattr(args, "bam", None)
    if bam:
        fasta = _fasta_arg(args)
        if not fasta:
            raise MacoError("pass --fasta with --bam")
        supplied = getattr(args, "markers", None)
        marker_dir = _markers_dir(args)
        log_title("Contacts")
        log_field("Hi-C BAM", bam)
        log_field("Assembly", fasta)
        log_field("Output", _output_root(args))
        args.counted_graph = run_prepare(
            bam,
            fasta,
            marker_dir=marker_dir,
            min_mapq=int(getattr(args, "min_mapq", 30)),
            min_len=_counting_min_len(args),
            min_match=int(getattr(args, "min_match", 30)),
            min_signal=int(getattr(args, "min_signal", 2)),
            markers=supplied,
        )
        if not supplied:
            args.markers = str(marker_dir / "markers.tsv")
        args._contacts_logged = True
        args._markers_logged = True
    _require_io(args)
    contigs, pairs_i, pairs_j, fit = train(args)
    write_apply_products(_normed_dir(args), contigs, pairs_i, pairs_j, fit, log=print)


def demo(_args: argparse.Namespace) -> None:
    """Normalize Demo/data, then write Infomap bins under Demo/demo_output."""
    from binning import bin_contacts
    from prepare import build_graph

    bam = _DEMO_DATA / "MAP_HIC_SORTED.bam"
    fasta = _DEMO_DATA / "assembly.fasta"
    markers = _DEMO_DATA / "markers.tsv"
    missing = [str(path) for path in (bam, fasta, markers) if not path.is_file()]
    if missing:
        raise MacoError("demo input missing:\n  " + "\n  ".join(missing))
    _banner()
    log_title("Contacts")
    log_field("Hi-C BAM", bam)
    log_field("Assembly", fasta)
    _DEMO_OUT.mkdir(parents=True, exist_ok=True)
    contacts = _DEMO_OUT / "normed_contacts"
    graph = build_graph(bam, fasta)
    norm(argparse.Namespace(
        counted_graph=graph,
        graph=None,
        fasta=str(fasta),
        markers=str(markers),
        normed_dir=str(contacts),
        min_contig_len=1000,
        mode=None,
        sample_dir=None,
        simulation=None,
        data=None,
        seed=42,
        _banner=True,
        _contacts_logged=True,
    ))
    bin_contacts(
        fasta,
        contacts / "final_contacts.npz",
        _DEMO_OUT / "binning_results_infomap",
        threads=N_THREADS,
        banner=False,
    )


def _add_output(p: argparse.ArgumentParser) -> None:
    p.add_argument(
        "--output",
        required=True,
        help="Directory for this run. Nothing is written next to maco.py.",
    )


def _add_count_flags(p: argparse.ArgumentParser) -> None:
    p.add_argument("--bam", default=None, help="Query-name-sorted Hi-C BAM. The graph is built from this file and --fasta")
    p.add_argument("--min-mapq", type=int, default=30)
    p.add_argument("--min-len", type=int, default=1000, help="Contig length cutoff used while counting the BAM")
    p.add_argument("--min-match", type=int, default=30)
    p.add_argument("--min-signal", type=int, default=2)


def _add_shared(p: argparse.ArgumentParser) -> None:
    p.add_argument("--graph", default=None, help="Existing contact graph (.npz). Omit when --bam is set")
    p.add_argument(
        "--simulation",
        choices=("ont", "pacbio"),
        default=None,
        help="MOCK1 tree under simulation_data/{ont,pacbio}. Fills the graph "
             "path, FASTA, and markers. Results go to --output.",
    )
    p.add_argument(
        "--data",
        default=None,
        help="Dataset layout. sheep_gut, melbourne, and rittmann fill the "
             "input graph, FASTA, and markers. Results go to --output.",
    )
    p.add_argument("--min-contig-len", type=int, default=1000,
                   help="Drop contigs shorter than this (bp). 0 keeps all.")
    p.add_argument("--mode", choices=("lr", "sr"), default=None,
                   help="Assembly tree (lr = Flye+Pilon, sr = MEGAHIT). "
                        "Omitted: waste_water and SR-only samples infer sr.")
    p.add_argument("--sample-dir", default=None,
                   help="Sample directory used to find the FASTA and markers. "
                        "With --simulation, this is simulation_data/ont or "
                        "simulation_data/pacbio.")
    p.add_argument("--fasta", default=None,
                   help="Assembly FASTA for the 136 tetramer features. Auto-detected if omitted.")
    p.add_argument("--markers", default=None,
                   help="markers.tsv (marker_id, contig). Auto-detected if omitted.")
    p.add_argument("--seed", type=int, default=42)


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description=(
            "MACO: marker- and composition-aware normalization of "
            "metagenomic Hi-C. Degree-normalized contacts, marker "
            "conflicts, and tetranucleotide agreement."
        ),
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    sub = p.add_subparsers(dest="cmd", required=True)

    sub.add_parser("check", help="Check the tetramer features and the contact weight")

    p_prepare = sub.add_parser(
        "prepare",
        help="Build the contact graph and search Scripts/marker.hmm",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p_prepare.add_argument("--bam", required=True, help="Query-name-sorted Hi-C BAM")
    p_prepare.add_argument("--fasta", required=True, help="Assembly FASTA matching the BAM")
    _add_output(p_prepare)
    p_prepare.add_argument("--min-mapq", type=int, default=30)
    p_prepare.add_argument("--min-len", type=int, default=1000)
    p_prepare.add_argument("--min-match", type=int, default=30)
    p_prepare.add_argument("--min-signal", type=int, default=2)

    p_norm = sub.add_parser(
        "norm",
        help="Build the contact graph from a Hi-C BAM and assembly, then write --output/normed_contacts",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    _add_output(p_norm)
    _add_shared(p_norm)
    _add_count_flags(p_norm)

    p_bin = sub.add_parser(
        "bin",
        help=(
            "Run norm, then cluster the weight with Infomap and write "
            "--output/binning_results_infomap. Two-level, undirected, seed 42, "
            "one trial, Markov time 1. Modules shorter than 150 kb are not "
            "written. No CheckM split."
        ),
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    _add_output(p_bin)
    _add_shared(p_bin)
    _add_count_flags(p_bin)

    sub.add_parser(
        "demo",
        help="Run Demo/data and write Demo/demo_output",
    )
    return p.parse_args()


def _check_flags(args: argparse.Namespace) -> None:
    flags = {}
    for flag, attr in (
        ("--min-mapq", "min_mapq"),
        ("--min-len", "min_len"),
        ("--min-match", "min_match"),
        ("--min-signal", "min_signal"),
        ("--min-contig-len", "min_contig_len"),
    ):
        value = getattr(args, attr, None)
        if value is not None:
            flags[flag] = value
    require_nonnegative(flags)


def main() -> None:
    args = parse_args()
    _check_flags(args)
    if args.cmd == "check":
        log_title("MACO")
        log_note("Self-check of the contact normalization")
        try:
            _check_tetra()
            log_field("Tetramer features", "ok")
            self_check()
            log_field("Contact weight", "ok")
        except AssertionError as exc:
            raise MacoError(f"self-check failed: {exc}") from exc
        return
    if args.cmd == "prepare":
        from utils import save_graph

        _banner()
        log_title("Contacts")
        log_field("Hi-C BAM", args.bam)
        log_field("Assembly", args.fasta)
        log_field("Output", _output_root(args))
        graph = run_prepare(
            args.bam,
            args.fasta,
            marker_dir=_markers_dir(args),
            min_mapq=args.min_mapq,
            min_len=args.min_len,
            min_match=args.min_match,
            min_signal=args.min_signal,
        )
        out = save_graph(_graph_out(args), graph)
        log_title("Output")
        log_field("Contact graph", out)
        return
    if args.cmd == "bin":
        from binning import bin_contacts

        norm(args)
        fasta = _fasta_arg(args)
        contacts = _normed_dir(args) / "final_contacts.npz"
        if not fasta:
            raise MacoError(
                "normalization did not record an assembly FASTA. Pass --fasta."
            )
        if not contacts.is_file():
            raise MacoError(f"final contacts were not written: {contacts}")
        bin_contacts(fasta, contacts, _bin_dir(args), threads=N_THREADS, banner=False)
        return
    if args.cmd == "demo":
        demo(args)
        return
    norm(args)


if __name__ == "__main__":
    run_cli(main)

