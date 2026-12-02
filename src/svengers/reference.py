"""Reference genome handling: contigs, binning, GC/N tracks, exclusion masks.

Per-reference companion tracks (GC fraction and N fraction per bin) are computed
once and cached to an ``.npz`` in a user-writable resources directory, keyed by
bin size; every sample then reuses them.
"""

from __future__ import annotations

import gzip
import hashlib
import logging
import os
import uuid
from dataclasses import dataclass
from pathlib import Path

import numpy as np

logger = logging.getLogger(__name__)


# ----------------------------------------------------------------------------- contigs


@dataclass(frozen=True)
class Contig:
    name: str
    length: int
    kind: str  # "autosome" | "X" | "Y" | "MT" | "other"


def _contig_kind(name: str) -> str:
    base = name.removeprefix("chr")
    if base.isdigit():
        return "autosome"
    if base == "X":
        return "X"
    if base == "Y":
        return "Y"
    if base in ("M", "MT"):
        return "MT"
    return "other"


def read_fai(fasta: str | Path) -> list[Contig]:
    """Parse the .fai next to ``fasta`` into an ordered contig list."""
    fai = Path(str(fasta) + ".fai")
    if not fai.exists():
        raise FileNotFoundError(f"FASTA index not found: {fai} (run `samtools faidx`)")
    contigs = []
    with open(fai) as fh:
        for line in fh:
            fields = line.split("\t")
            contigs.append(Contig(fields[0], int(fields[1]), _contig_kind(fields[0])))
    return contigs


class GenomeBins:
    """Fixed-size binning of a set of contigs."""

    def __init__(self, contigs: list[Contig], bin_size: int):
        self.bin_size = bin_size
        self.contigs = {c.name: c for c in contigs}
        self.n_bins = {c.name: -(-c.length // bin_size) for c in contigs}

    def bin_slice(self, contig: str, start: int, end: int) -> slice:
        """Bins fully or partially overlapping [start, end) (0-based, half-open)."""
        end = min(end, self.contigs[contig].length)
        return slice(start // self.bin_size, -(-end // self.bin_size))

    def bin_starts(self, contig: str) -> np.ndarray:
        return np.arange(self.n_bins[contig], dtype=np.int64) * self.bin_size


# ------------------------------------------------------------------------- GC/N tracks

_GC_BYTES = frozenset(b"GCgc")
_N_BYTES = frozenset(b"Nn")


def _seq_tracks(seq: bytes, bin_size: int) -> tuple[np.ndarray, np.ndarray]:
    """GC fraction (of non-N bases) and N fraction per bin for one contig sequence."""
    arr = np.frombuffer(seq, dtype=np.uint8)
    n_bins = -(-len(arr) // bin_size)
    padded = np.zeros(n_bins * bin_size, dtype=np.uint8)
    padded[: len(arr)] = arr
    padded = padded.reshape(n_bins, bin_size)

    is_gc = np.isin(padded, np.frombuffer(b"GCgc", dtype=np.uint8))
    is_n = np.isin(padded, np.frombuffer(b"Nn", dtype=np.uint8))
    # padding bytes (0) count as N so trailing partial bins are masked
    is_n |= padded == 0

    n_count = is_n.sum(axis=1)
    denom = np.maximum(bin_size - n_count, 1)
    gc = is_gc.sum(axis=1) / denom
    return gc.astype(np.float32), (n_count / bin_size).astype(np.float32)


def reference_id(fasta: str | Path) -> str:
    """Cheap stable identifier of a reference: sha1 of its .fai content."""
    with open(str(fasta) + ".fai", "rb") as fh:
        return hashlib.sha1(fh.read()).hexdigest()[:16]


def tracks_path(
    resources_dir: str | Path, fasta: str | Path, bin_size: int, contigs: list[Contig]
) -> Path:
    contig_key = hashlib.sha1("|".join(c.name for c in contigs).encode()).hexdigest()[:8]
    return Path(resources_dir) / (
        f"reftracks_{reference_id(fasta)}_{bin_size}_{contig_key}.npz"
    )


def _tmp_name(out: Path) -> Path:
    """Unique per process across the cluster (PIDs repeat between nodes on shared storage)."""
    return out.with_suffix(f".tmp{uuid.uuid4().hex}.npz")


def _publish_once(tmp: Path, out: Path) -> None:
    """Move a finished cache file into place unless another process already did.

    Never replaces an existing file: readers keep cache files open (``np.load`` on an
    ``.npz`` is lazy), and on NFS a file renamed over one that another client holds
    open turns that client's reads into ESTALE ("Stale file handle"); four Platinum
    benchmark jobs starting together on an empty resources directory failed this way.
    ``os.link`` is atomic and fails if the target exists, NFS included.
    """
    try:
        os.link(tmp, out)
    except FileExistsError:
        pass                      # built concurrently by another process: keep theirs
    except OSError:               # no hard links on this file system
        if not out.exists():
            os.replace(tmp, out)
            return
    tmp.unlink(missing_ok=True)


def build_tracks(
    fasta: str | Path,
    contigs: list[Contig],
    bin_size: int,
    resources_dir: str | Path,
) -> Path:
    """Compute and cache GC/N per-bin tracks for the given contigs."""
    import pysam

    out = tracks_path(resources_dir, fasta, bin_size, contigs)
    if out.exists():
        return out
    Path(resources_dir).mkdir(parents=True, exist_ok=True)
    arrays: dict[str, np.ndarray] = {}
    with pysam.FastaFile(str(fasta)) as fa:
        for contig in contigs:
            logger.info("GC/N track: %s", contig.name)
            seq = fa.fetch(contig.name).encode()
            gc, nfrac = _seq_tracks(seq, bin_size)
            arrays[f"gc/{contig.name}"] = gc
            arrays[f"nfrac/{contig.name}"] = nfrac
    tmp = _tmp_name(out)
    np.savez_compressed(tmp, **arrays)
    _publish_once(tmp, out)
    logger.info("Cached reference tracks: %s", out)
    return out


class ReferenceTracks:
    """Lazy reader of the cached GC/N tracks."""

    def __init__(self, path: str | Path):
        self._npz = np.load(path)

    def gc(self, contig: str) -> np.ndarray:
        return self._npz[f"gc/{contig}"]

    def nfrac(self, contig: str) -> np.ndarray:
        return self._npz[f"nfrac/{contig}"]


# ---------------------------------------------------------------------- mappability
#
# A GenMap bedGraph (``genmap map -K 100 -E 2 -bg``, design D-B1) gives, for the k-mer
# starting at each position, 1 / (number of its occurrences within E errors in the
# reference, both strands); 1 means unique. Positions the file does not cover (the
# contig end, where no k-mer fits, or anything GenMap leaves out) count as 0. Per bin
# we keep the mean of that value over all the bin's positions and the fraction of
# positions whose value is exactly 1. Like the GC/N tracks this is a property of the
# reference, cached once per installation, not stored per genome.

_MAP_DIGEST_BYTES = 1 << 20


def _file_digest(path: str | Path) -> str:
    """Cheap content key: sha1 of the size, the first and the last MiB."""
    path = Path(path)
    size = path.stat().st_size
    h = hashlib.sha1(str(size).encode())
    with open(path, "rb") as fh:
        h.update(fh.read(_MAP_DIGEST_BYTES))
        if size > _MAP_DIGEST_BYTES:
            fh.seek(max(size - _MAP_DIGEST_BYTES, _MAP_DIGEST_BYTES))
            h.update(fh.read())
    return h.hexdigest()[:12]


def mappability_path(
    resources_dir: str | Path,
    fasta: str | Path,
    bin_size: int,
    contigs: list[Contig],
    bedgraph: str | Path,
) -> Path:
    contig_key = hashlib.sha1("|".join(c.name for c in contigs).encode()).hexdigest()[:8]
    return Path(resources_dir) / (
        f"mappability_{reference_id(fasta)}_{bin_size}_{contig_key}_"
        f"{_file_digest(bedgraph)}.npz"
    )


def _read_bedgraph_runs(
    path: str | Path, wanted: set[str]
) -> dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]]:
    """{contig: (starts, ends, values)} of a (b)gzipped or plain bedGraph."""
    # Python lists only for the contig being read: each finished contig becomes arrays
    # (a whole-genome GenMap file is ~92 M runs; all lists at once took 13 GB).
    chunks: dict[str, list[tuple[np.ndarray, np.ndarray, np.ndarray]]] = {}
    lists: tuple[list[int], list[int], list[float]] = ([], [], [])
    current: str | None = None

    def flush() -> None:
        if current is not None and lists[0]:
            chunks.setdefault(current, []).append((
                np.asarray(lists[0], dtype=np.int64), np.asarray(lists[1], dtype=np.int64),
                np.asarray(lists[2], dtype=np.float64),
            ))
        for lst in lists:
            lst.clear()

    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as fh:
        for line in fh:
            if line.startswith(("#", "track", "browser")) or not line.strip():
                continue
            contig, start, end, value = line.split("\t", 4)[:4]
            if contig != current:
                flush()
                current = contig
            if contig in wanted:
                lists[0].append(int(start))
                lists[1].append(int(end))
                lists[2].append(float(value))
        flush()
    out = {}
    for contig, parts in chunks.items():   # a contig may come in several blocks
        starts, ends, values = (np.concatenate(x) for x in zip(*parts, strict=True))
        order = np.argsort(starts, kind="stable")
        out[contig] = (starts[order], ends[order], values[order])
    return out


def _runs_bin_sums(
    starts: np.ndarray, ends: np.ndarray, values: np.ndarray, length: int, bin_size: int
) -> np.ndarray:
    """Sum of a piecewise-constant signal over each bin of a contig.

    Runs must not overlap. Through the cumulative integral F(x) = sum of the signal on
    [0, x), evaluated at the bin edges, so the cost is O(runs + bins).
    """
    n_bins = -(-length // bin_size)
    edges = np.minimum(np.arange(n_bins + 1, dtype=np.int64) * bin_size, length)
    if len(starts) == 0:
        return np.zeros(n_bins)
    widths = (ends - starts).astype(np.float64)
    before = np.concatenate([[0.0], np.cumsum(values * widths)])  # integral before run k
    k = np.searchsorted(starts, edges, side="right") - 1          # last run starting <= x
    kk = np.maximum(k, 0)
    inside = np.clip(edges - starts[kk], 0, widths[kk])
    integral = np.where(k >= 0, before[kk] + values[kk] * inside, 0.0)
    return np.diff(integral)


def build_mappability(
    fasta: str | Path,
    contigs: list[Contig],
    bin_size: int,
    resources_dir: str | Path,
    bedgraph: str | Path,
) -> Path:
    """Compute and cache per-bin mappability (mean, unique fraction) from a GenMap
    bedGraph. Contigs absent from the bedGraph get zeros (and a warning)."""
    out = mappability_path(resources_dir, fasta, bin_size, contigs, bedgraph)
    if out.exists():
        return out
    Path(resources_dir).mkdir(parents=True, exist_ok=True)
    logger.info("Mappability track from %s (bin %d bp)", bedgraph, bin_size)
    runs = _read_bedgraph_runs(bedgraph, {c.name for c in contigs})
    arrays: dict[str, np.ndarray] = {}
    for contig in contigs:
        empty = np.empty(0, dtype=np.int64)
        starts, ends, values = runs.get(contig.name, (empty, empty, np.empty(0)))
        if len(starts) == 0:
            logger.warning("Mappability: %s absent from %s, set to 0", contig.name, bedgraph)
        if len(starts) > 1 and np.any(starts[1:] < ends[:-1]):
            raise ValueError(f"{bedgraph}: overlapping intervals on {contig.name}")
        ends = np.minimum(ends, contig.length)
        n_bins = -(-contig.length // bin_size)
        width = np.minimum(
            np.arange(1, n_bins + 1, dtype=np.int64) * bin_size, contig.length
        ) - np.arange(n_bins, dtype=np.int64) * bin_size
        total = _runs_bin_sums(starts, ends, values, contig.length, bin_size)
        unique = _runs_bin_sums(
            starts, ends, (values == 1.0).astype(np.float64), contig.length, bin_size
        )
        arrays[f"mean/{contig.name}"] = (total / width).astype(np.float32)
        arrays[f"unique/{contig.name}"] = (unique / width).astype(np.float32)
    tmp = _tmp_name(out)
    np.savez_compressed(tmp, source=np.array(str(Path(bedgraph).name)), **arrays)
    _publish_once(tmp, out)
    logger.info("Cached mappability track: %s", out)
    return out


class MappabilityTracks:
    """Lazy reader of the cached per-bin mappability."""

    def __init__(self, path: str | Path):
        self._npz = np.load(path)

    def mean(self, contig: str) -> np.ndarray:
        """Mean GenMap value (1 / occurrences of the k-mer) over the bin."""
        return self._npz[f"mean/{contig}"]

    def unique(self, contig: str) -> np.ndarray:
        """Fraction of the bin's positions whose k-mer is unique."""
        return self._npz[f"unique/{contig}"]


# ---------------------------------------------------------------------------- BED masks


def read_bed(path: str | Path) -> dict[str, np.ndarray]:
    """Read a (possibly gzipped) BED into {contig: array[(start, end)]} (sorted)."""
    intervals: dict[str, list[tuple[int, int]]] = {}
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            fields = line.split("\t")
            intervals.setdefault(fields[0], []).append((int(fields[1]), int(fields[2])))
    return {
        contig: np.array(sorted(ivs), dtype=np.int64) for contig, ivs in intervals.items()
    }


def bed_bin_overlap(
    bed: dict[str, np.ndarray], contig: str, n_bins: int, bin_size: int
) -> np.ndarray:
    """Fraction of each bin covered by BED intervals (float32, len n_bins)."""
    cover = np.zeros(n_bins, dtype=np.float32)
    ivs = bed.get(contig)
    if ivs is None or len(ivs) == 0:
        return cover
    starts = np.clip(ivs[:, 0], 0, n_bins * bin_size)
    ends = np.clip(ivs[:, 1], 0, n_bins * bin_size)
    keep = ends > starts
    starts, ends = starts[keep], ends[keep]
    first = starts // bin_size
    last = (ends - 1) // bin_size  # inclusive

    single = first == last
    np.add.at(cover, first[single], (ends[single] - starts[single]) / bin_size)

    multi = ~single
    np.add.at(cover, first[multi], ((first[multi] + 1) * bin_size - starts[multi]) / bin_size)
    np.add.at(cover, last[multi], (ends[multi] - last[multi] * bin_size) / bin_size)
    # full middle bins (intervals spanning >2 bins are rare; loop only over those)
    for s, e in zip(first[multi], last[multi], strict=True):
        if e > s + 1:
            cover[s + 1 : e] += 1.0
    return np.minimum(cover, 1.0)


def build_bin_mask(
    n_bins: int,
    bin_size: int,
    contig: str,
    nfrac: np.ndarray,
    exclude_bed: dict[str, np.ndarray] | None,
    max_nfrac: float = 0.1,
    max_exclude_frac: float = 0.5,
) -> np.ndarray:
    """Boolean mask of bins to EXCLUDE from depth modeling."""
    mask = nfrac > max_nfrac
    if exclude_bed is not None:
        mask |= bed_bin_overlap(exclude_bed, contig, n_bins, bin_size) > max_exclude_frac
    return mask
