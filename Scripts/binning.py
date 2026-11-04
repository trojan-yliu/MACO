"""Infomap binning of the MACO weight.

Binning clusters contigs on the weight w and writes one FASTA file
per community. It reads final_contacts.npz only. The degree-normalized
contact file is not used. CheckM is not run, and bins are not split.

Steps:

    contacts
        Load contig names, lengths, and the undirected positive
        edges. A pair stored twice keeps the larger weight.

    clustering
        Infomap is two-level and undirected, with one trial, seed
        42, and Markov time 1. Each contig is a node. Each positive
        weight is a link.

    bins
        A module is written only when its contigs sum to at least
        150 kb. Sequences are copied from the assembly FASTA.
        Files are named bin0000.fasta and onward. The bin command
        writes --output/binning_results_infomap. The demo writes
        Demo/demo_output/binning_results_infomap.
"""

from __future__ import annotations

import gzip
import re
from pathlib import Path

import numpy as np

from utils import MacoError, fmt_int, log_field, log_note, log_title

FINAL_FORMAT = "maco-final-v1"
SEED = 42
TRIALS = 1
MARKOV_TIME = 1.0
MIN_BIN_BP = 150_000
_BIN_NAME = re.compile(r"^bin\d+\.fasta$")


def _open_text(path: Path):
    if path.name.endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


def load_final_contacts(path: Path):
    """Return contig names, lengths, and one undirected positive edge list."""
    path = Path(path)
    if not path.is_file():
        raise MacoError(
            f"final contacts not found: {path}\n"
            "Run: python maco.py bin --bam BAM --fasta FASTA"
        )
    try:
        loaded = np.load(path, allow_pickle=False)
    except (OSError, ValueError) as exc:
        raise MacoError(f"cannot read final contacts {path}: {exc}") from exc
    with loaded as blob:
        files = set(blob.files)
        if "format" in files:
            fmt = str(blob["format"])
            if fmt != FINAL_FORMAT:
                raise MacoError(
                    f"{path} has format {fmt!r}, expected {FINAL_FORMAT!r}. "
                    "bin reads the MACO weight, final_contacts.npz."
                )
        missing = {"format", "contig_names", "contig_len", "pairs_i", "pairs_j", "final_contacts"} - files
        if missing:
            raise MacoError(f"{path} is missing {sorted(missing)}")
        names = [str(x) for x in blob["contig_names"].tolist()]
        lengths = np.asarray(blob["contig_len"], dtype=np.float64)
        ii = np.asarray(blob["pairs_i"], dtype=np.int64)
        jj = np.asarray(blob["pairs_j"], dtype=np.int64)
        ww = np.asarray(blob["final_contacts"], dtype=np.float64)
    if lengths.shape[0] != len(names):
        raise MacoError(f"{path}: {lengths.shape[0]} lengths for {len(names)} contigs")
    if ii.shape[0] != jj.shape[0] or ii.shape[0] != ww.shape[0]:
        raise MacoError(f"{path}: edge arrays have different lengths")
    ii, jj, ww = _undirected_edges(ii, jj, ww, len(names))
    return names, lengths, ii, jj, ww


def _undirected_edges(ii: np.ndarray, jj: np.ndarray, ww: np.ndarray, n: int):
    """Keep finite positive pairs, order each pair, and collapse duplicates to the max."""
    keep = np.isfinite(ww) & (ww > 0.0) & (ii != jj) & (ii >= 0) & (jj >= 0) & (ii < n) & (jj < n)
    ii, jj, ww = ii[keep], jj[keep], ww[keep]
    swap = ii > jj
    if np.any(swap):
        ii = ii.copy()
        jj = jj.copy()
        ii[swap], jj[swap] = jj[swap], ii[swap]
    if ii.size == 0:
        return ii, jj, ww
    order = np.lexsort((jj, ii))
    ii, jj, ww = ii[order], jj[order], ww[order]
    change = np.empty(ii.size, dtype=bool)
    change[0] = True
    change[1:] = (ii[1:] != ii[:-1]) | (jj[1:] != jj[:-1])
    starts = np.flatnonzero(change)
    ww = np.maximum.reduceat(ww, starts)
    return ii[starts], jj[starts], ww


def _infomap(n: int, ii: np.ndarray, jj: np.ndarray, ww: np.ndarray, threads: int) -> np.ndarray:
    try:
        from infomap import Infomap
    except ImportError as exc:
        raise MacoError(
            "Python package 'infomap' is not installed. "
            "Recreate the environment from maco_env.yaml."
        ) from exc

    kwargs = dict(
        silent=True,
        two_level=True,
        num_trials=TRIALS,
        seed=SEED,
        directed=False,
        markov_time=MARKOV_TIME,
    )
    extra_thread = {"num_threads": max(int(threads), 1)}
    im = None
    for extra in (extra_thread, {}):
        try:
            im = Infomap(**kwargs, **extra)
            break
        except TypeError:
            im = None
    if im is None:
        im = Infomap(**kwargs)

    if n:
        im.add_nodes(range(n))
    if ii.size:
        links = np.column_stack((ii, jj, ww))
        im.add_links(links)
    result = im.run()
    mods = _modules(im, result)
    mem = np.full(n, -1, dtype=np.int32)
    for nid, module in mods.items():
        idx = int(nid)
        if 0 <= idx < n:
            mem[idx] = int(module)
    return mem


def _modules(im, result) -> dict:
    getter = getattr(result, "modules", None) if result is not None else None
    if callable(getter):
        return dict(getter())
    get_modules = getattr(im, "get_modules", None)
    if get_modules is None:
        raise MacoError("this Infomap build did not return module assignments")
    try:
        return dict(get_modules(depth_level=1))
    except TypeError:
        return dict(get_modules())


def modules_to_keep(names: list[str], lengths: np.ndarray, mem: np.ndarray, min_bin_bp: int):
    """Group contig names by module and drop modules shorter than ``min_bin_bp``."""
    groups: dict[int, list[int]] = {}
    for i, module in enumerate(mem):
        module = int(module)
        if module < 0:
            continue
        groups.setdefault(module, []).append(i)
    kept: list[list[str]] = []
    n_small = 0
    for module in sorted(groups):
        nodes = groups[module]
        bp = float(sum(float(lengths[i]) for i in nodes))
        if bp < float(min_bin_bp):
            n_small += 1
            continue
        kept.append([names[i] for i in nodes])
    return kept, len(groups), n_small


def write_bin_fastas(fasta: Path, groups: list[list[str]], outdir: Path) -> list[Path]:
    """Write ``bin0000.fasta`` and onward. Replace bins left by an earlier run."""
    fasta = Path(fasta)
    outdir = Path(outdir)
    if not fasta.is_file():
        raise MacoError(f"assembly FASTA not found: {fasta}")
    outdir.mkdir(parents=True, exist_ok=True)
    for old in outdir.iterdir():
        if old.is_file() and _BIN_NAME.match(old.name):
            old.unlink()
    if not groups:
        return []

    width = max(4, len(str(len(groups) - 1)))
    wanted: dict[str, int] = {}
    for g, names in enumerate(groups):
        for name in names:
            wanted.setdefault(name, g)
    paths = [outdir / f"bin{g:0{width}d}.fasta" for g in range(len(groups))]
    handles = [path.open("w", encoding="utf-8", newline="\n") for path in paths]
    n_seq = [0] * len(groups)
    seen: set[str] = set()
    try:
        with _open_text(fasta) as fh:
            name = None
            seq: list[str] = []

            def flush() -> None:
                if name is None:
                    return
                g = wanted.get(name)
                if g is None or name in seen:
                    return
                body = "".join(seq)
                if not body:
                    return
                handles[g].write(f">{name}\n{body}\n")
                n_seq[g] += 1
                seen.add(name)

            for line in fh:
                if line.startswith(">"):
                    flush()
                    header = line[1:].strip()
                    name = header.split()[0] if header else ""
                    seq = []
                else:
                    seq.append(line.strip())
            flush()
    finally:
        for handle in handles:
            handle.close()

    missing = len(wanted) - len(seen)
    if missing:
        for path in paths:
            path.unlink(missing_ok=True)
        raise MacoError(
            f"{missing} binned contigs are absent from {fasta}. "
            "Pass the same assembly FASTA that normalization used."
        )
    written: list[Path] = []
    for g, path in enumerate(paths):
        if n_seq[g] == 0:
            path.unlink(missing_ok=True)
            continue
        dest = outdir / f"bin{len(written):0{width}d}.fasta"
        if path.resolve() != dest.resolve():
            if dest.exists():
                raise MacoError(f"refusing to overwrite {dest}")
            path.rename(dest)
        written.append(dest)
    return written


def bin_contacts(
    fasta: str | Path,
    contacts: str | Path,
    outdir: str | Path,
    threads: int = 1,
    min_bin_bp: int = MIN_BIN_BP,
    banner: bool = True,
) -> list[Path]:
    """Cluster ``contacts`` and write FASTA bins into ``outdir``."""
    if fasta is None or str(fasta).strip() == "":
        raise MacoError("pass the assembly FASTA that normalization used")
    if contacts is None or str(contacts).strip() == "":
        raise MacoError("pass final_contacts.npz, the MACO weight")
    fasta = Path(fasta)
    if not fasta.is_file():
        raise MacoError(f"assembly FASTA not found: {fasta}")
    names, lengths, ii, jj, ww = load_final_contacts(Path(contacts))
    if banner:
        log_title("MACO")
        log_note("Infomap binning of the contact weight")
    log_title("Binning")
    log_field("Contacts", contacts)
    log_field("Assembly", fasta)
    log_field("Algorithm", "Infomap, two-level, undirected")
    log_field("Trials", fmt_int(TRIALS))
    log_field("Seed", fmt_int(SEED))
    log_field("Markov time", f"{MARKOV_TIME:g}")
    log_field("Minimum bin length", f"{fmt_int(min_bin_bp)} bp")
    log_field("Contigs", fmt_int(len(names)))
    log_field("Edges", fmt_int(int(ii.size)))
    mem = _infomap(len(names), ii, jj, ww, threads)
    groups, n_raw, n_small = modules_to_keep(names, lengths, mem, int(min_bin_bp))
    assigned = int(np.sum(mem >= 0))
    log_field("Contigs assigned", f"{fmt_int(assigned)} / {fmt_int(len(names))}")
    log_field("Modules", fmt_int(n_raw))
    if n_small:
        log_field("Modules below cutoff", fmt_int(n_small))
    written = write_bin_fastas(Path(fasta), groups, Path(outdir))
    log_field("Bins written", fmt_int(len(written)))
    log_field("Directory", outdir)
    return written
