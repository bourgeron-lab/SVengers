"""Per-sample genotype tables of `svengers genotype`, binary (``.gt.npz``).

One row per site of the sites VCF, IN FILE ORDER: a row has no site ID, the
row number is the site. Each column is a ``.npy`` member of an uncompressed
(stored) ``.npz``, so ``numpy.load`` reads the file and `cohort-filter`
reads rows [i0, i1) of each column of every sample in place, for a block
of sites (:class:`GenotypeTable`: positioned reads, or a memory map).

Columns (missing value in brackets):

========  =======  =======================================================
nalt      int8     non-reference alleles 0/1/2 (-1: no call or no row)
gq        int8     GQ (0-99)
rq        int8     RQ, reference quality (-1)
cn        int8     integer copy number (-1), capped at 127
cnq       uint16   CN posterior x 10000 (65535)
rd        float32  mean copy ratio (NaN)
pe        uint16   discordant pairs, saturating
sr        uint16   split reads, saturating
cig       uint16   CIGAR-gap reads, saturating
baf_n     uint16   informative heterozygous sites, saturating
baf_dev   uint16   mean |VAF - 0.5| x 10000 (65535)
flags     uint8    bit 0: genotyped (the TSV had a row), bit 1: own call
pl0..pl2  uint8    phred likelihood of 0/0, 0/1, 1/1, flat prior (255: unknown
                   or impossible, as 0/1 on a haploid contig); optional (3.0):
                   tables written before have none, and read as all 255
srv       uint16   of the sr clips, those continuing across the deletion
                   (65535: not measured); optional (3.0), as pl
========  =======  =======================================================

24 bytes per site (the text table: ~100). Metadata members (0-d arrays):
``format`` (FORMAT_TAG), ``sample``, ``n_sites``, ``sites_digest`` (the
site list it was made from, :func:`SiteList.digest`: a table genotyped on
another sites VCF is refused), ``n_genotyped`` (rows with flag bit 0),
``ploidy_x`` / ``ploidy_y`` (the store's chrX / chrY copies, -1 unknown;
``ploidy_y`` absent from tables before 3.0: read as -1), the sample's sexes
for cohort-filter (svengers.sexes), and ``ploidy_par``: the copies its
genotypes in the PARs of chrX were called at (sexes.par_copies; -1 in tables
before 3.0, whose PAR genotypes were called at the chrX ploidy).

The text table (``--out *.tsv``, GENOTYPE_COLUMNS) stays readable by
`cohort-filter`; :func:`tsv_to_table` converts one into this layout with
the values the text loader used to keep (GQ, CN, PE/SR caps included).
"""

from __future__ import annotations

import hashlib
import os
import struct
import zipfile
from pathlib import Path

import numpy as np

from ..sexes import site_mode

FORMAT_TAG = "svengers-gt/1"

COLUMNS: dict[str, tuple[np.dtype, object]] = {
    # name: (dtype, missing / default value)
    "nalt": (np.dtype(np.int8), -1),
    "gq": (np.dtype(np.int8), 0),
    "rq": (np.dtype(np.int8), -1),
    "cn": (np.dtype(np.int8), -1),
    "cnq": (np.dtype(np.uint16), 65535),
    "rd": (np.dtype(np.float32), np.nan),
    "pe": (np.dtype(np.uint16), 0),
    "sr": (np.dtype(np.uint16), 0),
    "cig": (np.dtype(np.uint16), 0),
    "baf_n": (np.dtype(np.uint16), 0),
    "baf_dev": (np.dtype(np.uint16), 65535),
    "flags": (np.dtype(np.uint8), 0),
}
# optional columns (3.0): absent from tables written before, read as their default
OPTIONAL_COLUMNS: dict[str, tuple[np.dtype, object]] = {
    "pl0": (np.dtype(np.uint8), 255),
    "pl1": (np.dtype(np.uint8), 255),
    "pl2": (np.dtype(np.uint8), 255),
    "srv": (np.dtype(np.uint16), 65535),
}
ALL_COLUMNS = {**COLUMNS, **OPTIONAL_COLUMNS}
FLAG_GENOTYPED = 1
FLAG_OWN = 2
SCALE = 10000   # cnq and baf_dev: 4 decimals, as the text table rounds them

def is_binary(path: str | Path) -> bool:
    return str(path).endswith(".npz")


class SiteList:
    """The sites VCF read once: IDs, the indices of the chrX sites, the
    digest of the list (ID, contig, POS, END of every record, in order),
    and the BGZF virtual offset of every ``stride``-th record (seek points
    for the block workers)."""

    def __init__(self, sites_vcf: str | Path, ids: bool = True, stride: int = 0):
        import pysam

        h = hashlib.sha256()
        self.ids: list[str] = []
        x_sites: list[int] = []
        self.offsets: list[int] = []
        self.stride = stride
        buf: list[str] = []
        n = 0
        with pysam.VariantFile(str(sites_vcf)) as vf:
            it = iter(vf)
            while True:
                if stride and n % stride == 0:
                    self.offsets.append(vf.tell())
                rec = next(it, None)
                if rec is None:
                    break
                if ids:
                    self.ids.append(rec.id)
                if rec.contig in ("chrX", "X") and site_mode(rec.contig, rec.start, rec.stop) == "x":
                    x_sites.append(n)   # chrX outside the PARs (one copy in a man)
                buf.append(f"{rec.id}\t{rec.contig}\t{rec.pos}\t{rec.stop}\n")
                if len(buf) >= 65536:
                    h.update("".join(buf).encode())
                    buf.clear()
                n += 1
        h.update("".join(buf).encode())
        self.n = n
        self.digest = h.hexdigest()
        self.x_sites = np.array(x_sites, dtype=np.int64)


class TableBuilder:
    """Columns of one sample's table, filled row by row."""

    def __init__(self, n_sites: int):
        self.n = n_sites
        self.cols = {k: np.full(n_sites, fill, dtype=dt) for k, (dt, fill) in ALL_COLUMNS.items()}

    def set_row(self, i: int, row: dict) -> None:
        """``row``: a genotype row as the genotypers return it (GENOTYPE_COLUMNS)."""
        c = self.cols
        if row["gt"] != "./.":
            c["nalt"][i] = sum(int(a) for a in row["gt"].split("/"))
        c["gq"][i] = min(int(row["gq"]), 127)
        if row["rq"] not in (None, "") and int(row["rq"]) >= 0:
            c["rq"][i] = min(int(row["rq"]), 99)
        if row["cn"] not in (None, "") and int(row["cn"]) >= 0:
            c["cn"][i] = min(int(row["cn"]), 127)
        if row["cnq"] not in (None, ""):
            c["cnq"][i] = round(float(row["cnq"]) * SCALE)
        if row["rd"] not in (None, ""):
            c["rd"][i] = float(row["rd"])
        c["pe"][i] = min(int(row["pe"]), 65535)
        c["sr"][i] = min(int(row["sr"]), 65535)
        c["cig"][i] = min(int(row["cig"]), 65535)
        c["baf_n"][i] = min(int(row["baf_n"]), 65535)
        if row["baf_dev"] not in (None, ""):
            c["baf_dev"][i] = round(float(row["baf_dev"]) * SCALE)
        c["flags"][i] = FLAG_GENOTYPED | (FLAG_OWN if int(row["own"]) else 0)
        pl = row.get("pl")
        if pl:
            for k, v in enumerate(str(pl).split(",")[:3]):
                c[f"pl{k}"][i] = min(int(v), 255)
        srv = row.get("srv")
        if srv not in (None, ""):
            c["srv"][i] = min(int(srv), 65534)

    def save(self, path: str | Path, sample: str, sites_digest: str, ploidy_x: int = -1,
             ploidy_y: int = -1, ploidy_par: int = -1) -> None:
        n_gt = int((self.cols["flags"] & FLAG_GENOTYPED).astype(bool).sum())
        save_table(path, self.cols, sample, sites_digest, n_gt, ploidy_x, ploidy_y, ploidy_par)


def save_table(path: str | Path, cols: dict[str, np.ndarray], sample: str, sites_digest: str,
               n_genotyped: int, ploidy_x: int = -1, ploidy_y: int = -1,
               ploidy_par: int = -1) -> None:
    n = len(cols["nalt"])
    meta = {
        "format": np.array(FORMAT_TAG), "sample": np.array(sample),
        "n_sites": np.array(n, dtype=np.int64), "sites_digest": np.array(sites_digest),
        "n_genotyped": np.array(n_genotyped, dtype=np.int64),
        "ploidy_x": np.array(ploidy_x, dtype=np.int8),
        "ploidy_y": np.array(ploidy_y, dtype=np.int8),
        "ploidy_par": np.array(ploidy_par, dtype=np.int8),
    }
    arrays = {k: np.ascontiguousarray(cols[k], dtype=ALL_COLUMNS[k][0])
              for k in ALL_COLUMNS if k in cols}
    tmp = f"{path}.tmp"
    with open(tmp, "wb") as fh:   # a file object: np.savez appends no suffix
        np.savez(fh, **meta, **arrays)
    Path(tmp).replace(path)


class GenotypeTable:
    """One ``.gt.npz`` opened read-only: metadata, and the columns, read by
    rows (``block`` / ``rows`` / ``take``) in one of three ways:

    - ``mapped``: views of one memory map of the file;
    - ``keep_fd`` (default): positioned reads (pread) on a descriptor held
      open (inherited by forked workers; pread does not move a shared offset);
    - neither: positioned reads, the file opened for each read.

    Same speed in the scale test (2,670 tables), but each worker's RSS
    counts the mapped pages it touched (1.5 GB a worker against 0.3 GB with
    pread, the process tree 22 GB against 4 GB): clean page cache either
    way, but RSS-summing accounting (Nextflow trace, SLURM jobacct) would
    see it. A map or a held descriptor costs one descriptor per table
    (:func:`allow_open_files`)."""

    def __init__(self, path: str | Path, mapped: bool = False, keep_fd: bool = True):
        self.path = str(path)
        self.layout = _stored_members(self.path)
        meta: dict[str, np.ndarray] = {}
        with open(self.path, "rb") as fh:
            for name, (dtype, shape, offset) in self.layout.items():
                if name not in ALL_COLUMNS:
                    count = int(np.prod(shape, dtype=np.int64))
                    fh.seek(offset)
                    meta[name] = np.frombuffer(fh.read(count * dtype.itemsize),
                                               dtype=dtype).reshape(shape)
        if str(meta.get("format", "")) != FORMAT_TAG or not set(COLUMNS) <= set(self.layout):
            raise ValueError(f"{path}: not a {FORMAT_TAG} genotype table")
        self.sample = str(meta["sample"])
        self.n_sites = int(meta["n_sites"])
        self.sites_digest = str(meta["sites_digest"])
        self.n_genotyped = int(meta["n_genotyped"])
        self.ploidy_x = int(meta["ploidy_x"])
        self.ploidy_y = int(meta["ploidy_y"]) if "ploidy_y" in meta else -1
        self.ploidy_par = int(meta["ploidy_par"]) if "ploidy_par" in meta else -1
        self.mapped = mapped
        self.fd = os.open(self.path, os.O_RDONLY) if keep_fd and not mapped else None
        self.cols: dict[str, np.ndarray] = {}
        if mapped:
            mm = np.memmap(self.path, dtype=np.uint8, mode="r")
            for name in (k for k in ALL_COLUMNS if k in self.layout):
                dtype, shape, offset = self.layout[name]
                nbytes = int(np.prod(shape, dtype=np.int64)) * dtype.itemsize
                self.cols[name] = mm[offset:offset + nbytes].view(dtype).reshape(shape)

    def has(self, column: str) -> bool:
        return column in self.layout

    def __getitem__(self, column: str) -> np.ndarray:
        if column not in self.layout:   # an optional column this table predates
            dt, fill = ALL_COLUMNS[column]
            return np.full(self.n_sites, fill, dtype=dt)
        return self.cols[column] if self.mapped else self.rows(column, 0, self.n_sites)

    def block(self, names, i0: int, i1: int) -> dict[str, np.ndarray]:
        """Rows [i0, i1) of the columns ``names`` (an optional column the table
        predates comes back filled with its default)."""
        absent = [k for k in names if k not in self.layout]
        if absent:
            out = self.block([k for k in names if k in self.layout], i0, i1) if \
                len(absent) < len(names) else {}
            for k in absent:
                dt, fill = ALL_COLUMNS[k]
                out[k] = np.full(i1 - i0, fill, dtype=dt)
            return out
        if self.mapped:
            return {k: self.cols[k][i0:i1] for k in names}
        out = {}
        fd = self.fd if self.fd is not None else os.open(self.path, os.O_RDONLY)
        try:
            for k in names:
                dtype, _shape, offset = self.layout[k]
                n = (i1 - i0) * dtype.itemsize
                buf = os.pread(fd, n, offset + i0 * dtype.itemsize)
                if len(buf) != n:
                    raise ValueError(f"{self.path}: truncated column {k}")
                out[k] = np.frombuffer(buf, dtype=dtype)
        finally:
            if fd != self.fd:
                os.close(fd)
        return out

    def rows(self, name: str, i0: int, i1: int) -> np.ndarray:
        return self.block((name,), i0, i1)[name]

    def take(self, names, idx: np.ndarray) -> dict[str, np.ndarray]:
        """Rows ``idx`` (sorted indices) of the columns ``names``: one read of
        the span they cover."""
        if len(idx) == 0:
            return {k: np.zeros(0, dtype=ALL_COLUMNS[k][0]) for k in names}
        lo, hi = int(idx[0]), int(idx[-1]) + 1
        span = self.block(names, lo, hi)
        return {k: v[idx - lo] for k, v in span.items()}

    def check(self, sites: SiteList) -> None:
        if self.n_sites != sites.n or self.sites_digest != sites.digest:
            raise ValueError(
                f"{self.path} was genotyped on another sites VCF "
                f"({self.n_sites} sites, digest {self.sites_digest[:12]}; this one: "
                f"{sites.n} sites, {sites.digest[:12]})"
            )


    def close(self) -> None:
        if self.fd is not None:
            os.close(self.fd)
            self.fd = None
        self.cols = {}

    def __del__(self):
        try:
            self.close()
        except Exception:  # noqa: BLE001 - interpreter shutdown
            pass


def open_table(path: str | Path, mapped: bool = False, keep_fd: bool = True) -> GenotypeTable:
    return GenotypeTable(path, mapped=mapped, keep_fd=keep_fd)


def allow_open_files(n: int) -> bool:
    """Raise the soft open-file limit to ``n`` if the hard limit allows it
    (one descriptor per memory-mapped or held table, inherited by every
    worker);
    False when it cannot be reached."""
    import resource

    soft, hard = resource.getrlimit(resource.RLIMIT_NOFILE)
    if soft == resource.RLIM_INFINITY or soft >= n:
        return True
    if hard != resource.RLIM_INFINITY and hard < n:
        return False
    try:
        resource.setrlimit(resource.RLIMIT_NOFILE, (n, hard))
    except (ValueError, OSError):
        return False
    return True


def _stored_members(path: str) -> dict[str, tuple[np.dtype, tuple, int]]:
    """name -> (dtype, shape, byte offset of the array data) of every .npy
    member of an uncompressed .npz (np.savez stores without compression)."""
    out = {}
    with zipfile.ZipFile(path) as zf, open(path, "rb") as fh:
        for info in zf.infolist():
            if info.compress_type != zipfile.ZIP_STORED:
                raise ValueError(f"{path}: compressed member {info.filename} (use np.savez)")
            fh.seek(info.header_offset)
            local = fh.read(30)
            if local[:4] != b"PK\x03\x04":
                raise ValueError(f"{path}: bad zip member header ({info.filename})")
            name_len, extra_len = struct.unpack("<HH", local[26:30])
            fh.seek(info.header_offset + 30 + name_len + extra_len)
            pre = fh.read(10)
            if pre[:6] != b"\x93NUMPY":
                raise ValueError(f"{path}: {info.filename} is not a .npy member")
            if pre[6] == 1:
                hlen = struct.unpack("<H", pre[8:10])[0]
            else:
                hlen = struct.unpack("<I", pre[8:10] + fh.read(2))[0]
            raw = fh.read(hlen)
            # the header dict parsed once per distinct text (thousands of
            # tables of one cohort share their 18 headers)
            parsed = _HEADERS.get(raw)
            if parsed is None:
                fh.seek(-(hlen + (10 if pre[6] == 1 else 12)), 1)
                version = np.lib.format.read_magic(fh)
                parsed = (np.lib.format.read_array_header_1_0(fh) if version == (1, 0)
                          else np.lib.format.read_array_header_2_0(fh))
                _HEADERS[raw] = parsed
            shape, fortran, dtype = parsed
            if fortran and len(shape) > 1:
                raise ValueError(f"{path}: Fortran-ordered member {info.filename}")
            name = info.filename[:-4] if info.filename.endswith(".npy") else info.filename
            out[name] = (dtype, shape, fh.tell())
    return out


_HEADERS: dict[bytes, tuple] = {}


def tsv_to_table(tsv: str | Path, out: str | Path, site_idx: dict[str, int], n_sites: int,
                 sites_digest: str) -> str:
    """A text genotype table as a binary one (rows matched by site ID; rows
    of other sites dropped), with the values `cohort-filter` read from the
    text: returns the sample name ('' for a table without rows, which
    `cohort-filter` leaves out as it always has)."""
    cols = {k: np.full(n_sites, fill, dtype=dt) for k, (dt, fill) in ALL_COLUMNS.items()}
    nalt, gq, cn, rd = cols["nalt"], cols["gq"], cols["cn"], cols["rd"]
    pe, sr, rq, flags = cols["pe"], cols["sr"], cols["rq"], cols["flags"]
    sample = ""
    with open(tsv, newline="") as fh:
        head = fh.readline().rstrip("\r\n").split("\t")
        col = {name: k for k, name in enumerate(head)}
        c_site, c_sample, c_gt = col["site_id"], col["sample"], col["gt"]
        c_gq, c_cn, c_rd, c_pe, c_sr = col["gq"], col["cn"], col["rd"], col["pe"], col["sr"]
        c_rq = col.get("rq")
        c_pl = col.get("pl")
        c_srv = col.get("srv")
        for line in fh:
            if not line.strip("\r\n"):
                continue   # csv.DictReader skipped blank lines
            f = line.rstrip("\r\n").split("\t")
            sample = f[c_sample]
            i = site_idx.get(f[c_site])
            if i is None:
                continue
            flags[i] = FLAG_GENOTYPED
            g = f[c_gt]
            if g == "./.":
                continue
            nalt[i] = sum(int(a) for a in g.split("/"))
            gq[i] = min(int(f[c_gq]), 127)
            if f[c_cn] not in ("", "-1"):
                cn[i] = min(int(f[c_cn]), 127)
            if f[c_rd]:
                rd[i] = float(f[c_rd])
            pe[i] = min(int(f[c_pe]), 65535)
            sr[i] = min(int(f[c_sr]), 65535)
            if c_rq is not None and c_rq < len(f) and f[c_rq] not in ("", "-1"):
                rq[i] = min(int(f[c_rq]), 99)
            if c_pl is not None and c_pl < len(f) and f[c_pl]:
                for k, v in enumerate(f[c_pl].split(",")[:3]):
                    cols[f"pl{k}"][i] = min(int(v), 255)
            if c_srv is not None and c_srv < len(f) and f[c_srv]:
                cols["srv"][i] = min(int(f[c_srv]), 65534)
    save_table(out, cols, sample, sites_digest, int(flags.astype(bool).sum()))
    return sample
