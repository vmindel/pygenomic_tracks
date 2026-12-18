"""Region parsing and DataFrame selection.

All coordinates are 0-based, half-open (BED convention).
"""
from __future__ import annotations

import re
from dataclasses import dataclass
from typing import Optional, Sequence, Tuple, Union

import numpy as np
import pandas as pd

DEFAULT_COLS: Tuple[str, str, str] = ("chrom", "start", "end")

_REGION_RE = re.compile(r"^(?P<chrom>[^:\s]+):(?P<start>[\d,_]+)-(?P<end>[\d,_]+)$")

_MITO_ALTS = {
    "chrM": ("MT", "M"),
    "MT": ("chrM", "chrMT"),
    "M": ("chrM", "MT"),
    "chrMT": ("MT", "chrM"),
}


def alt_chroms(chrom: str) -> Tuple[str, ...]:
    """Fallback chromosome names to try when ``chrom`` has no exact match."""
    if chrom in _MITO_ALTS:
        return _MITO_ALTS[chrom]
    return (chrom[3:],) if chrom.startswith("chr") else ("chr" + chrom,)


def _chrom_matches(a: str, b: str) -> bool:
    return a == b or b in alt_chroms(a)


@dataclass(frozen=True)
class Region:
    """A genomic window, 0-based and half-open.

    Parameters
    ----------
    chrom : str
    start : int
    end : int
        Must be greater than ``start``.

    Examples
    --------
    >>> Region("chr2", 1_200_000, 1_350_000).length
    150000
    """

    chrom: str
    start: int
    end: int

    def __post_init__(self):
        if self.start < 0:
            raise ValueError(f"region start must be >= 0, got {self.start}")
        if self.end <= self.start:
            raise ValueError(f"region end ({self.end}) must be > start ({self.start})")

    @property
    def length(self) -> int:
        return self.end - self.start

    @property
    def center(self) -> int:
        """Midpoint of the region (integer floor)."""
        return (self.start + self.end) // 2

    def expand(self, flank: int, right: Optional[int] = None) -> Region:
        """Return a new :class:`Region` widened by ``flank`` bp on each side.

        Pass ``right`` for asymmetric padding (``flank`` on the left, ``right``
        on the right). ``start`` is clamped at 0. Negative values shrink the
        region.
        """
        left = int(flank)
        r = left if right is None else int(right)
        return Region(self.chrom, max(0, self.start - left), self.end + r)

    def overlaps(self, other: RegionLike) -> bool:
        """Whether this region overlaps ``other`` (with ``chr``/``MT`` matching)."""
        o = as_region(other)
        return _chrom_matches(self.chrom, o.chrom) and self.end > o.start and self.start < o.end

    def __str__(self) -> str:
        return f"{self.chrom}:{self.start:,}-{self.end:,}"


RegionLike = Union[Region, str, Sequence]


def as_region(region: RegionLike) -> Region:
    """Coerce a region specification to :class:`Region`.

    Parameters
    ----------
    region : Region, str or tuple
        ``"chr2:1,200,000-1,350,000"`` (commas and underscores in coordinates
        ignored), a ``(chrom, start, end)`` tuple, or a :class:`Region`.
        Strings are read as 0-based like BED; a coordinate copied from the
        UCSC browser bar is 1-based and so 1 bp off, which is invisible at
        track scale.

    Returns
    -------
    Region
    """
    if isinstance(region, Region):
        return region
    if isinstance(region, str):
        m = _REGION_RE.match(region.strip())
        if m is None:
            raise ValueError(f"cannot parse region {region!r}; expected 'chrom:start-end'")
        start_s = m["start"].replace(",", "").replace("_", "")
        end_s = m["end"].replace(",", "").replace("_", "")
        if not start_s or not end_s:
            raise ValueError(f"cannot parse region {region!r}; expected 'chrom:start-end'")
        return Region(m["chrom"], int(start_s), int(end_s))
    if isinstance(region, (tuple, list)) and len(region) == 3:
        chrom, start, end = region
        return Region(str(chrom), int(start), int(end))
    raise TypeError(f"cannot interpret {region!r} as a region")


def check_columns(df: pd.DataFrame, columns: Sequence[str]) -> None:
    missing = [c for c in columns if c not in df.columns]
    if missing:
        raise KeyError(f"DataFrame is missing column(s) {missing}; has {list(df.columns)}")


def _match_series(chroms: pd.Series, candidates: Tuple[str, ...]) -> pd.Series:
    for name in candidates:
        mask = (chroms == name).fillna(False).astype(bool)
        if mask.any():
            return mask
    return pd.Series(False, index=chroms.index, dtype=bool)


def chrom_mask(chroms: pd.Series, chrom: str) -> pd.Series:
    """Rows on ``chrom``; falls back to toggled ``chr`` prefix or ``chrM``/``MT``.

    misha databases differ in naming ("chr1" vs "1", "chrM" vs "MT"), so a
    region typed in one style still finds data stored in the other.
    """
    candidates = (chrom, *alt_chroms(chrom))
    if pd.api.types.is_numeric_dtype(chroms):
        chroms = chroms.astype(str)
    elif isinstance(chroms.dtype, pd.CategoricalDtype) and not pd.api.types.is_string_dtype(
        chroms.cat.categories
    ):
        chroms = chroms.astype(str)
    mask = _match_series(chroms, candidates)
    if not mask.any() and chroms.dtype == object and len(chroms):
        # Handle mixed int/str object columns (e.g. pd.read_csv on 1..22, X, Y).
        mask = _match_series(chroms.astype(str), candidates)
    return mask


def select(df: pd.DataFrame, region: RegionLike, cols: Sequence[str] = DEFAULT_COLS) -> pd.DataFrame:
    """Rows of ``df`` overlapping ``region``, sorted by start.

    If no row is on ``region.chrom``, the name with the ``chr`` prefix
    toggled (``chr2`` and ``2``) or ``chrM``/``MT`` is tried.

    Parameters
    ----------
    df : pandas.DataFrame
    region : Region, str or tuple
    cols : tuple of str
        Names of the chrom, start and end columns.

    Returns
    -------
    pandas.DataFrame
    """
    region = as_region(region)
    c, s, e = cols
    check_columns(df, cols)
    mask = chrom_mask(df[c], region.chrom) & (df[e] > region.start) & (df[s] < region.end)
    mask = mask.fillna(False).astype(bool)
    return df.loc[mask].sort_values(s, kind="stable")


def clipped(sub: pd.DataFrame, region: RegionLike, cols: Sequence[str] = DEFAULT_COLS):
    """Start/end arrays clipped to the region, as float."""
    region = as_region(region)
    _, s, e = cols
    starts = np.clip(sub[s].to_numpy(dtype=float), region.start, region.end)
    ends = np.clip(sub[e].to_numpy(dtype=float), region.start, region.end)
    return starts, ends
