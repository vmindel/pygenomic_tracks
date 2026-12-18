"""Readers that return plain pandas DataFrames in 0-based, half-open coordinates."""
from __future__ import annotations

import gzip
import os
import re
from pathlib import Path
from typing import Optional, Sequence

import numpy as np
import pandas as pd

from ._coords import RegionLike, alt_chroms, as_region
from .geometry import AGGREGATIONS, _validate_n_bins

BED_COLUMNS = [
    "chrom", "start", "end", "name", "score", "strand",
    "thickStart", "thickEnd", "itemRgb", "blockCount", "blockSizes", "blockStarts",
]

GTF_COLUMNS = ["chrom", "source", "feature", "start", "end", "score", "strand", "frame",
               "attributes"]

_GTF_DTYPES = {
    "chrom": str,
    "source": str,
    "feature": str,
    "score": str,
    "strand": str,
    "frame": str,
    "attributes": str,
}


class _SkipHeaderStream:
    """Binary stream wrapper skipping comment lines (and optional UCSC track/browser headers)."""

    def __init__(self, raw, skip_ucsc: bool = False):
        self._raw = raw
        self._skip_ucsc = skip_ucsc
        self._buf = bytearray()
        self._eof = False

    def _should_skip(self, line: bytes) -> bool:
        if line.startswith(b"#"):
            return True
        if self._skip_ucsc and (
            line.startswith((b"track ", b"track\t", b"browser ", b"browser\t"))
            or line.strip() in (b"track", b"browser")
        ):
            return True
        return False

    def read(self, size: int = -1) -> bytes:
        if size is None or size < 0:
            chunks = [bytes(self._buf)]
            self._buf.clear()
            for line in self._raw:
                if not self._should_skip(line):
                    chunks.append(line)
            self._eof = True
            return b"".join(chunks)
        while len(self._buf) < size and not self._eof:
            line = self._raw.readline()
            if not line:
                self._eof = True
                break
            if not self._should_skip(line):
                self._buf.extend(line)
        out = bytes(self._buf[:size])
        del self._buf[:size]
        return out

    def readline(self, size: int = -1) -> bytes:
        if size == 0:
            return b""
        while True:
            if self._buf:
                idx = self._buf.find(b"\n")
                if idx != -1:
                    end = idx + 1 if size < 0 else min(idx + 1, size)
                    out = bytes(self._buf[:end])
                    del self._buf[:end]
                    return out
                if size > 0 and len(self._buf) >= size:
                    out = bytes(self._buf[:size])
                    del self._buf[:size]
                    return out
            line = self._raw.readline()
            if not line:
                self._eof = True
                end = len(self._buf) if size < 0 else min(len(self._buf), size)
                out = bytes(self._buf[:end])
                del self._buf[:end]
                return out
            if not self._should_skip(line):
                self._buf.extend(line)

    def __iter__(self):
        while True:
            line = self.readline()
            if not line:
                break
            yield line

    def close(self):
        self._raw.close()

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()


def _is_local_path(path) -> bool:
    if isinstance(path, os.PathLike):
        return True
    return isinstance(path, str) and not path.startswith(("http://", "https://", "ftp://", "s3://"))


def _open_filtered(path, skip_ucsc: bool = False) -> _SkipHeaderStream:
    p = Path(path).expanduser()
    with open(p, "rb") as probe:
        magic = probe.read(2)
    raw = gzip.open(p, "rb") if magic == b"\x1f\x8b" else open(p, "rb")
    return _SkipHeaderStream(raw, skip_ucsc=skip_ucsc)


def read_bed(path, names: Optional[Sequence[str]] = None, **kwargs) -> pd.DataFrame:
    """Read a BED or bedGraph-like file into a DataFrame.

    Parameters
    ----------
    path : str or path
        Tab-separated file; gzip is detected automatically. Lines starting
        with ``#``, ``track`` or ``browser`` are skipped without truncating
        ``#`` inside field values.
    names : sequence of str, optional
        Column names. By default the standard BED names are used for the
        first 12 columns and ``colN`` after that, so a bedGraph gets
        ``chrom, start, end, name``; pass ``names=["chrom", "start", "end",
        "signal"]`` for a signal track.
    **kwargs
        Passed to :func:`pandas.read_csv`. Defaults ``sep="\\t"``,
        ``header=None`` and ``dtype={0: str}`` can be overridden here.

    Returns
    -------
    pandas.DataFrame
    """
    kw = dict(kwargs)
    kw.setdefault("sep", "\t")
    kw.setdefault("header", None)
    kw.setdefault("dtype", {0: str})

    try:
        if _is_local_path(path) and "comment" not in kw:
            kw.setdefault("compression", None)
            with _open_filtered(path, skip_ucsc=True) as stream:
                df = pd.read_csv(stream, **kw)
        else:
            kw.setdefault("comment", "#")
            df = pd.read_csv(path, **kw)
    except pd.errors.EmptyDataError:
        cols = list(names) if names is not None else BED_COLUMNS[:3]
        return pd.DataFrame(columns=cols)

    if names is not None:
        df.columns = list(names)
    elif kw["header"] is None:
        df.columns = BED_COLUMNS[: df.shape[1]] + [f"col{i}" for i in range(12, df.shape[1])]
    return df


def read_gtf(
    path,
    features: Optional[Sequence[str]] = ("exon", "CDS"),
    attributes: Sequence[str] = ("gene_id", "gene_name", "transcript_id"),
) -> pd.DataFrame:
    """Read a GTF into one row per feature, ready for :func:`genes`.

    Parameters
    ----------
    path : str or path
        GTF file, optionally gzipped.
    features : str, sequence of str or None
        Feature types to keep; ``None`` keeps all.
    attributes : str or sequence of str
        Attributes extracted into columns (NaN where absent).

    Returns
    -------
    pandas.DataFrame
        ``chrom, source, feature, start, end, score, strand, frame`` plus one
        column per attribute. ``start`` is shifted to 0-based.

    Notes
    -----
    Reading a full GENCODE GTF takes tens of seconds. For UCSC assemblies use
    :func:`annotation`, which caches the prepared table.
    """
    if isinstance(features, str):
        features = (features,)
    if isinstance(attributes, str):
        attributes = (attributes,)

    try:
        if _is_local_path(path):
            with _open_filtered(path) as stream:
                df = pd.read_csv(
                    stream, sep="\t", header=None, names=GTF_COLUMNS,
                    dtype=_GTF_DTYPES, compression=None,
                )
        else:
            df = pd.read_csv(
                path, sep="\t", header=None, names=GTF_COLUMNS, comment="#",
                dtype=_GTF_DTYPES,
            )
    except pd.errors.EmptyDataError:
        return pd.DataFrame(columns=GTF_COLUMNS[:-1] + list(attributes))

    if features is not None:
        df = df.loc[df["feature"].isin(features)].copy()
    df["start"] = df["start"] - 1
    for a in attributes:
        m = df["attributes"].str.extract(
            rf'(?:^|;)\s*{re.escape(a)}\s+(?:"([^"]*)"|([^;\s]+))', expand=True
        )
        df[a] = m[0].fillna(m[1])
    return df.drop(columns="attributes").reset_index(drop=True)


def from_bigwig(
    path,
    region: RegionLike,
    value: str = "signal",
    n_bins: Optional[int] = None,
    agg: str = "max",
) -> pd.DataFrame:
    """Read intervals or C-binned summary statistics from a bigWig (requires pyBigWig).

    Matches chromosome names with ``chr``-prefix and ``chrM``/``MT`` fallback,
    and clamps ``region.end`` to the chromosome length so regions extending
    past a chromosome end do not fail.

    Parameters
    ----------
    path : str or path
        bigWig file or URL.
    region : Region, str or tuple
    value : str
        Name of the value column.
    n_bins : int, optional
        If given, query ``n_bins`` summary bins directly via ``bw.stats()``
        using the bigWig's zoom levels (much faster than reading raw 1 bp
        intervals over wide windows). ``None`` reads native intervals.
    agg : {"max", "min", "mean"}
        Statistic used when ``n_bins`` is given.

    Returns
    -------
    pandas.DataFrame
        ``chrom, start, end, <value>``, ready for :func:`signal`.
    """
    if agg not in AGGREGATIONS:
        raise ValueError(f"agg must be one of {AGGREGATIONS}, got {agg!r}")
    if n_bins is not None:
        n_bins = _validate_n_bins(n_bins)
    try:
        import pyBigWig
    except ImportError as err:
        raise ImportError("from_bigwig needs pyBigWig: pip install 'pygenomic-tracks[bigwig]'") from err

    region = as_region(region)
    bw = pyBigWig.open(str(path))
    try:
        chroms = bw.chroms() or {}
        bw_chrom = None
        for cand in (region.chrom, *alt_chroms(region.chrom)):
            if cand in chroms:
                bw_chrom = cand
                break
        if bw_chrom is None:
            return pd.DataFrame({
                "chrom": pd.Series(dtype=str),
                "start": pd.Series(dtype=float),
                "end": pd.Series(dtype=float),
                value: pd.Series(dtype=float),
            })

        chrom_len = int(chroms[bw_chrom])
        start = max(0, region.start)
        end = min(region.end, chrom_len)
        if start >= end:
            return pd.DataFrame({
                "chrom": pd.Series(dtype=str),
                "start": pd.Series(dtype=float),
                "end": pd.Series(dtype=float),
                value: pd.Series(dtype=float),
            })

        if n_bins is not None:
            raw = bw.stats(bw_chrom, start, end, type=agg, nBins=n_bins) or []
            vals = np.array([np.nan if v is None else float(v) for v in raw], dtype=float)
            edges = np.linspace(start, end, len(vals) + 1)
            return pd.DataFrame({
                "chrom": region.chrom,
                "start": edges[:-1],
                "end": edges[1:],
                value: vals,
            })

        rows = bw.intervals(bw_chrom, start, end) or []
    finally:
        bw.close()

    if not rows:
        return pd.DataFrame({
            "chrom": pd.Series(dtype=str),
            "start": pd.Series(dtype=float),
            "end": pd.Series(dtype=float),
            value: pd.Series(dtype=float),
        })
    df = pd.DataFrame(rows, columns=["start", "end", value])
    df.insert(0, "chrom", region.chrom)
    return df
