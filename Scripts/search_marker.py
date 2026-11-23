"""Single-copy marker search for MACO.

The marker term needs one table: which contig carries which
family. This module builds that table from the assembly and does
not score contacts. A hit is kept only when its contig is still in
the contact graph, so the table and the weight see the same contigs.

Steps:

    genes
        FragGeneScan predicts proteins from the assembly
        (run_FragGeneScan.pl, complete=0, train=complete).

    families
        hmmsearch --cut_tc compares those proteins with
        Scripts/marker.hmm. The trusted cutoff is the one stored
        in the HMM.

    table
        markers.tsv has two columns, marker_id and contig, one row
        per occurrence. norm writes it under --output/markers.
        Gene predictions, HMM output, logs, and source.json are
        removed once that table has been written.
"""

from __future__ import annotations

import hashlib
import json
import os
import shutil
import subprocess
from collections import defaultdict
from pathlib import Path

from utils import MacoError, fmt_int, load_graph, log_field, log_title

_HERE = Path(__file__).resolve().parent
DEFAULT_HMM = _HERE / "marker.hmm"


def gene_id_to_contig(gene_id: str) -> str:
    """Recover the contig id from a FragGeneScan name.

    FragGeneScan appends ``_<start>_<end>_<strand>``. Names such as
    ``contig_12_pilon`` keep their own underscores.
    """
    tokens = gene_id.split("_")
    if len(tokens) >= 4:
        return "_".join(tokens[:-3])
    return gene_id


def marker_hits(hmmout: str | Path, allowed: set[str]) -> dict[str, set[str]]:
    """Map each marker family to the allowed contigs that carry it."""
    found: dict[str, set[str]] = defaultdict(set)
    with open(hmmout, encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.split()
            if len(parts) < 4:
                continue
            contig = gene_id_to_contig(parts[0]).strip()
            if contig in allowed:
                found[parts[3]].add(contig)
    return found


def write_marker_table(path: Path, hits: dict[str, set[str]]) -> None:
    """Write ``marker_id`` and ``contig``, one row per occurrence."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="\n") as handle:
        handle.write("marker_id\tcontig\n")
        for marker in sorted(hits):
            for contig in sorted(hits[marker]):
                handle.write(f"{marker}\t{contig}\n")


STAMP_NAME = "source.json"


def file_identity(path: str | Path) -> dict:
    """Path, size, and mtime of the file that produced a marker search."""
    found = Path(path).resolve()
    st = found.stat()
    return {
        "path": str(found),
        "size": int(st.st_size),
        "mtime_ns": int(st.st_mtime_ns),
    }


def same_identity(path: str | Path, ident: object) -> bool:
    """True when ``path`` is still the file described by ``ident``."""
    if not isinstance(ident, dict):
        return False
    try:
        current = file_identity(path)
    except OSError:
        return False
    try:
        stored_size = int(ident["size"])
        stored_mtime = int(ident["mtime_ns"])
    except (KeyError, TypeError, ValueError):
        return False
    return (
        os.path.normcase(current["path"]) == os.path.normcase(str(ident.get("path", "")))
        and current["size"] == stored_size
        and current["mtime_ns"] == stored_mtime
    )


def names_sha256(names) -> str:
    """Stable id of a contig set. Order and duplicates do not matter."""
    blob = "\n".join(sorted({str(name) for name in names})).encode("utf-8")
    return hashlib.sha256(blob).hexdigest()


def read_marker_stamp(outdir: str | Path) -> dict | None:
    """Return the recorded assembly, HMM, and contig set, if it is intact."""
    path = Path(outdir) / STAMP_NAME
    try:
        stamp = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError, UnicodeError):
        return None
    if not isinstance(stamp, dict):
        return None
    if not isinstance(stamp.get("fasta"), dict) or not isinstance(stamp.get("hmm"), dict):
        return None
    if not isinstance(stamp.get("names_sha256"), str):
        return None
    return stamp


def write_marker_stamp(outdir: str | Path, fasta: str | Path, hmm: str | Path, names) -> None:
    """Record the files and contigs that this marker table was built from."""
    path = Path(outdir) / STAMP_NAME
    path.parent.mkdir(parents=True, exist_ok=True)
    payload = {
        "fasta": file_identity(fasta),
        "hmm": file_identity(hmm),
        "names_sha256": names_sha256(names),
    }
    tmp = path.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8", newline="\n")
    tmp.replace(path)


def _reuse_plan(outdir: Path, fasta: Path, hmm: Path, force: bool) -> tuple[bool, bool]:
    """Return whether gene prediction and the HMM search are still valid."""
    if force:
        return False, False
    stamp = read_marker_stamp(outdir)
    frag = outdir / "contigs.frag.faa"
    hmmout = outdir / "contigs_marker_genes.hmmout"
    if stamp is None or not frag.is_file() or not same_identity(fasta, stamp.get("fasta")):
        return False, False
    if not hmmout.is_file() or not same_identity(hmm, stamp.get("hmm")):
        return True, False
    return True, True


def _tool(name: str) -> str:
    found = shutil.which(name)
    if not found:
        raise MacoError(
            f"{name} is not on PATH. Activate the maco_env environment "
            "before searching markers. It provides FragGeneScan and HMMER."
        )
    return found


def _stderr_tail(path: Path, limit: int = 5) -> str:
    try:
        lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    except OSError:
        return ""
    kept = [line.strip() for line in lines if line.strip()]
    return "\n".join(kept[-limit:])


def _run(cmd: list[str], stdout_path: Path, stderr_path: Path) -> None:
    with stdout_path.open("w", encoding="utf-8") as out, stderr_path.open("w", encoding="utf-8") as err:
        completed = subprocess.run(cmd, stdout=out, stderr=err)
    if completed.returncode != 0:
        program = Path(cmd[0]).name
        tail = _stderr_tail(stderr_path)
        detail = f"\n{tail}" if tail else ""
        raise MacoError(
            f"{program} failed (exit {completed.returncode}). "
            f"The log is {stderr_path}.{detail}"
        )


def _keep_marker_table(outdir: Path, table: Path) -> None:
    """Remove every marker-search file except ``markers.tsv``."""
    for path in outdir.iterdir():
        if not path.is_file() or path.resolve() == table.resolve():
            continue
        try:
            path.unlink()
        except OSError as exc:
            raise MacoError(f"cannot remove marker search file {path}: {exc}") from exc


def search_markers(
    fasta: str | Path,
    graph: str | Path | None = None,
    outdir: str | Path | None = None,
    hmm: str | Path = DEFAULT_HMM,
    threads: int = 1,
    force: bool = False,
    allowed: set[str] | None = None,
) -> Path:
    """Predict genes, search ``marker.hmm``, and write ``markers.tsv``."""
    fasta = Path(fasta)
    hmm = Path(hmm)
    if outdir is None:
        raise MacoError(
            "pass outdir. Marker search does not write next to maco.py."
        )
    outdir = Path(outdir)
    if not fasta.is_file():
        raise MacoError(f"assembly FASTA not found: {fasta}")
    if not hmm.is_file():
        raise MacoError(f"marker HMM not found: {hmm}")
    if allowed is None:
        if graph is None:
            raise MacoError(
                "pass the contact graph, or pass the contig names in allowed."
            )
        graph = Path(graph)
        if not graph.is_file():
            raise MacoError(
                f"contact graph not found: {graph}. "
                "Run python maco.py norm --bam BAM --fasta FASTA --output DIR before searching markers."
            )
        allowed = set(load_graph(graph).names)
        if not allowed:
            raise MacoError(f"{graph} contains no contigs")
    else:
        allowed = set(allowed)
        if not allowed:
            raise MacoError("the contact graph contains no contigs")
    outdir.mkdir(parents=True, exist_ok=True)
    log_title("Markers")
    log_field("Contigs", fmt_int(len(allowed)))

    frag_prefix = outdir / "contigs.frag"
    frag_faa = outdir / "contigs.frag.faa"
    hmmout = outdir / "contigs_marker_genes.hmmout"
    table = outdir / "markers.tsv"
    threads = max(1, int(threads))
    reuse_genes, reuse_hmm = _reuse_plan(outdir, fasta, hmm, force)

    if reuse_genes:
        log_field("Gene prediction", "reused, same assembly")
    else:
        # Drop the stamp before the new prediction. A failed run must
        # not leave the previous record pointing at a partial file.
        (outdir / STAMP_NAME).unlink(missing_ok=True)
        log_field("Gene prediction", "FragGeneScan")
        _run(
            [
                _tool("run_FragGeneScan.pl"),
                f"-genome={fasta}",
                f"-out={frag_prefix}",
                "-complete=0",
                "-train=complete",
                f"-thread={threads}",
            ],
            Path(str(frag_prefix) + ".out"),
            outdir / "contigs.frag.err",
        )
        if not frag_faa.is_file():
            raise MacoError(
                "FragGeneScan did not write contigs.frag.faa. "
                f"The log is {outdir / 'contigs.frag.err'}."
            )

    if reuse_hmm:
        log_field("HMM search", "reused, same HMM")
    else:
        hmmout.unlink(missing_ok=True)
        log_field("HMM search", "HMMER, trusted cutoff")
        _run(
            [
                _tool("hmmsearch"),
                "--domtblout",
                str(hmmout),
                "--cut_tc",
                "--cpu",
                str(threads),
                str(hmm),
                str(frag_faa),
            ],
            outdir / "contigs_marker_genes.hmmout.out",
            outdir / "contigs_marker_genes.hmmout.err",
        )
        if not hmmout.is_file():
            raise MacoError(
                "hmmsearch did not write contigs_marker_genes.hmmout. "
                f"The log is {outdir / 'contigs_marker_genes.hmmout.err'}."
            )

    hits = marker_hits(hmmout, allowed)
    write_marker_table(table, hits)
    _keep_marker_table(outdir, table)
    log_field("Families found", fmt_int(len(hits)))
    log_field("Table", table)
    return table
