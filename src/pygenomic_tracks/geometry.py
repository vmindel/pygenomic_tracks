"""What to draw, independent of how it is drawn.

These functions turn tables and a region into plain arrays and DataFrames
of steps, boxes, arches and rows. They take no matplotlib ``Axes``: decisions
that depend on the screen (bin count, how much room a label needs) take the
resolution as an argument (``n_bins``, ``bp_per_px``).

The matplotlib tracks in this package are built on them. Use this module to
inspect what a track will draw without creating a figure.
"""
from __future__ import annotations

from typing import Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from ._coords import (
    DEFAULT_COLS,
    Region,
    RegionLike,
    as_region,
    check_columns,
    chrom_mask,
    clipped,
    select,
)
from ._pack import pack_rows

__all__ = [
    "AGGREGATIONS",
    "Region",
    "as_region",
    "bin_signal",
    "clipped",
    "feature_rows",
    "gene_models",
    "genomic_unit",
    "link_arcs",
    "logo_stacks",
    "pack_rows",
    "position_totals",
    "select",
    "signal_steps",
    "text_width_bp",
    "to_stairs",
    "widen",
]

AGGREGATIONS = ("max", "min", "mean")


def _validate_n_bins(n_bins: int) -> int:
    if isinstance(n_bins, bool) or not isinstance(n_bins, (int, np.integer)) or n_bins < 1:
        raise ValueError(f"n_bins must be a positive integer, got {n_bins!r}")
    return int(n_bins)


# Signal


def to_stairs(starts, ends, values):
    """Edges and values for ``matplotlib.axes.Axes.stairs``.

    A NaN segment is inserted for every gap between consecutive intervals,
    so gaps stay empty instead of being bridged.

    Parameters
    ----------
    starts, ends, values : array-like
        Non-overlapping intervals sorted by start.

    Returns
    -------
    edges : numpy.ndarray
        ``len(values) + 1`` edges (empty array when input is empty).
    values : numpy.ndarray
    """
    starts = np.asarray(starts, dtype=float)
    ends = np.asarray(ends, dtype=float)
    values = np.asarray(values, dtype=float)
    n = len(starts)
    if n == 0:
        return np.array([], dtype=float), np.array([], dtype=float)
    gap = starts[1:] > ends[:-1]
    n_gaps_before = np.concatenate([[0], np.cumsum(gap)])
    pos = np.arange(n) + n_gaps_before
    total = n + int(n_gaps_before[-1])
    edges = np.empty(total + 1)
    out = np.full(total, np.nan)
    out[pos] = values
    edges[pos] = starts
    after_gap = np.nonzero(gap)[0] + 1
    edges[pos[after_gap] - 1] = ends[after_gap - 1]
    edges[-1] = ends[-1]
    return edges, out


def bin_signal(starts, ends, values, region: RegionLike, n_bins: int, agg: str):
    """Aggregate intervals onto ``n_bins`` equal bins spanning the region.

    Parameters
    ----------
    starts, ends, values : array-like
        Intervals (clipped to ``region`` if needed); they may overlap.
    region : Region, str or tuple
    n_bins : int
        Positive number of bins.
    agg : {"max", "min", "mean"}
        ``"mean"`` is weighted by overlap length.

    Returns
    -------
    edges : numpy.ndarray
        ``n_bins + 1`` bin edges.
    values : numpy.ndarray
        One value per bin; NaN where no interval overlaps.
    """
    if agg not in AGGREGATIONS:
        raise ValueError(f"agg must be one of {AGGREGATIONS}, got {agg!r}")
    region = as_region(region)
    n_bins = _validate_n_bins(n_bins)

    starts = np.clip(np.asarray(starts, dtype=float), region.start, region.end)
    ends = np.clip(np.asarray(ends, dtype=float), region.start, region.end)
    values = np.asarray(values, dtype=float)
    edges = np.linspace(region.start, region.end, n_bins + 1)

    valid = (ends > starts) & np.isfinite(values)
    if not valid.any():
        return edges, np.full(n_bins, np.nan)
    starts, ends, values = starts[valid], ends[valid], values[valid]

    # Exact bin indices against `edges` so floating-point division cannot bleed
    # an interval ending at edges[k] into bin k (or starting at edges[k] into k-1).
    b0 = np.clip(np.searchsorted(edges, starts, side="right") - 1, 0, n_bins - 1)
    b1 = np.clip(np.searchsorted(edges, ends, side="left") - 1, 0, n_bins - 1)
    ok = b1 >= b0
    if not ok.any():
        return edges, np.full(n_bins, np.nan)
    starts, ends, values, b0, b1 = starts[ok], ends[ok], values[ok], b0[ok], b1[ok]

    counts = b1 - b0 + 1
    rep = np.repeat(np.arange(len(starts)), counts)
    offset = np.arange(counts.sum()) - np.repeat(np.cumsum(counts) - counts, counts)
    bins = b0[rep] + offset
    v = values[rep]

    if agg == "max":
        seen = np.zeros(n_bins, dtype=bool)
        seen[bins] = True
        out = np.full(n_bins, -np.inf)
        np.maximum.at(out, bins, v)
        out[~seen] = np.nan
    elif agg == "min":
        seen = np.zeros(n_bins, dtype=bool)
        seen[bins] = True
        out = np.full(n_bins, np.inf)
        np.minimum.at(out, bins, v)
        out[~seen] = np.nan
    else:
        overlap = np.maximum(
            0.0, np.minimum(ends[rep], edges[bins + 1]) - np.maximum(starts[rep], edges[bins])
        )
        wsum = np.bincount(bins, weights=overlap, minlength=n_bins)
        vsum = np.bincount(bins, weights=v * overlap, minlength=n_bins)
        with np.errstate(invalid="ignore", divide="ignore"):
            out = np.where(wsum > 0, vsum / wsum, np.nan)
    return edges, out


def signal_steps(
    df: pd.DataFrame,
    region: RegionLike,
    value: str = "signal",
    cols: Sequence[str] = DEFAULT_COLS,
    n_bins: Optional[int] = None,
    agg: str = "max",
) -> pd.DataFrame:
    """Steps of a signal track within a region.

    Rows are clipped to the region. They are aggregated onto ``n_bins``
    equal bins when there are more rows than bins, or when rows overlap;
    otherwise every row is one step at its real extent.

    Parameters
    ----------
    df : pandas.DataFrame
        Intervals with the ``cols`` columns and a numeric ``value`` column.
    region : Region, str or tuple
    value : str
        Column holding the signal.
    cols : tuple of str
        Names of the chrom, start and end columns.
    n_bins : int, optional
        Maximum resolution, typically the panel width in pixels. ``None``
        never aggregates and raises on overlapping rows.
    agg : {"max", "min", "mean"}
        Aggregation used when binning.

    Returns
    -------
    pandas.DataFrame
        ``start``, ``end``, ``value``, sorted by start, one row per step.
        Gaps between steps, empty bins and NaN values are left out.

    Raises
    ------
    ValueError
        If ``agg`` is unknown, ``n_bins`` is invalid, or rows overlap with
        ``n_bins=None``.
    """
    if agg not in AGGREGATIONS:
        raise ValueError(f"agg must be one of {AGGREGATIONS}, got {agg!r}")
    if n_bins is not None:
        n_bins = _validate_n_bins(n_bins)
    region = as_region(region)
    check_columns(df, [value])
    sub = select(df, region, cols)
    starts, ends = clipped(sub, region, cols)
    values = sub[value].to_numpy(dtype=float)
    valid = ends > starts
    starts, ends, values = starts[valid], ends[valid], values[valid]
    overlapping = len(starts) > 1 and bool(np.any(starts[1:] < ends[:-1]))

    if n_bins is not None and len(starts) and (len(starts) > n_bins or overlapping):
        edges, values = bin_signal(starts, ends, values, region, n_bins, agg)
        starts, ends = edges[:-1], edges[1:]
    elif overlapping:
        raise ValueError(
            "signal intervals overlap; pass n_bins to aggregate them, or merge them first"
        )

    out = pd.DataFrame({"start": starts, "end": ends, "value": values})
    return out[np.isfinite(out["value"])].reset_index(drop=True)


# Features


def widen(starts, ends, min_bp: float):
    """Expand features narrower than ``min_bp`` symmetrically around their centre."""
    narrow = (ends - starts) < min_bp
    mid = (starts + ends) / 2
    return np.where(narrow, mid - min_bp / 2, starts), np.where(narrow, mid + min_bp / 2, ends)


def text_width_bp(
    labels: Sequence[str], fontsize: float, bp_per_px: float, dpi: float
) -> np.ndarray:
    """Approximate width of each label in bp.

    Glyphs are taken as 0.6 em wide, which avoids measuring text with a
    renderer.
    """
    char_px = 0.6 * fontsize * dpi / 72
    n_chars = np.array([len(t) for t in labels], dtype=float)
    return n_chars * char_px * bp_per_px


def feature_rows(
    starts,
    ends,
    bp_per_px: float,
    labels: Optional[Sequence[str]] = None,
    fontsize: float = 7,
    dpi: float = 100,
    pack: bool = True,
    gap_px: float = 4.0,
) -> np.ndarray:
    """Row index per feature so that features, and their labels, do not overlap.

    Parameters
    ----------
    starts, ends : array-like
    bp_per_px : float
        Resolution of the drawing; sets how much room a label and the gap
        between features need.
    labels : sequence of str, optional
        Labels centred under each feature; packing leaves room for them.
    fontsize : float
        Label size in points.
    dpi : float
        Pixels per inch of the drawing.
    pack : bool
        ``False`` puts everything on row 0.
    gap_px : float
        Minimum horizontal space between neighbours in one row.

    Returns
    -------
    numpy.ndarray of int
    """
    starts = np.asarray(starts, dtype=float)
    ends = np.asarray(ends, dtype=float)
    if not pack or len(starts) == 0:
        return np.zeros(len(starts), dtype=int)
    lo, hi = starts, ends
    if labels is not None:
        half = text_width_bp(labels, fontsize, bp_per_px, dpi) / 2
        mid = (starts + ends) / 2
        lo, hi = np.minimum(starts, mid - half), np.maximum(ends, mid + half)
    return pack_rows(lo, hi, gap=gap_px * bp_per_px)


def _merge_intervals(starts: np.ndarray, ends: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """Merge overlapping or adjacent intervals into sorted disjoint intervals."""
    if len(starts) == 0:
        return np.array([], dtype=float), np.array([], dtype=float)
    order = np.argsort(starts, kind="stable")
    s = starts[order]
    e = ends[order]
    ms = [s[0]]
    me = [e[0]]
    for si, ei in zip(s[1:], e[1:]):
        if si <= me[-1]:
            if ei > me[-1]:
                me[-1] = ei
        else:
            ms.append(si)
            me.append(ei)
    return np.asarray(ms), np.asarray(me)


def gene_models(
    df: pd.DataFrame,
    region: RegionLike,
    cols: Sequence[str] = DEFAULT_COLS,
    feature: str = "feature",
    transcript: str = "transcript_id",
    name: Optional[str] = "gene_name",
    strand: Optional[str] = "strand",
    transcripts: str = "all",
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Transcripts and their exon/CDS parts within a region.

    Parameters
    ----------
    df : pandas.DataFrame
        One row per exon/CDS, as :func:`pygenomic_tracks.read_gtf` or
        :func:`pygenomic_tracks.annotation` return. Rows with another
        ``feature`` are ignored.
    region : Region, str or tuple
    cols, feature, transcript, name, strand :
        Column names, as in :func:`pygenomic_tracks.genes`.
    transcripts : {"all", "longest", "collapse"}
        ``"longest"`` keeps one transcript per gene name (longest span,
        breaking ties by total CDS then exon length). ``"collapse"`` merges
        all exons and CDS of each gene into one meta-transcript.

    Returns
    -------
    spans : pandas.DataFrame
        One row per transcript (or gene when ``transcripts="collapse"``)
        overlapping the region, sorted by start, indexed by transcript id:
        ``start`` and ``end`` (unclipped), ``name``, and ``strand`` when
        ``strand`` is given.
    parts : pandas.DataFrame
        Exon and CDS rows of those transcripts: ``transcript``, ``start``,
        ``end``, ``feature`` and ``full``. ``full`` is True for CDS and
        for every part of a transcript without CDS; other parts are UTRs.
    """
    region = as_region(region)
    c, s, e = cols
    needed = list(cols) + [feature, transcript]
    needed += [x for x in (name, strand) if x is not None]
    check_columns(df, needed)
    if transcripts not in ("all", "longest", "collapse"):
        raise ValueError(
            f"transcripts must be 'all', 'longest' or 'collapse', got {transcripts!r}"
        )

    parts = df.loc[chrom_mask(df[c], region.chrom) & df[feature].isin(["exon", "CDS"])]
    if parts.empty:
        span_cols = ["start", "end", "name"] + (["strand"] if strand is not None else [])
        return (
            pd.DataFrame(columns=span_cols, index=pd.Index([], name=transcript)),
            pd.DataFrame(columns=["transcript", "start", "end", "feature", "full"]),
        )

    span = parts.groupby(transcript, sort=False, observed=True).agg(
        start=(s, "min"), end=(e, "max")
    )
    span = span[(span["end"] > region.start) & (span["start"] < region.end)]
    # Subset parts to overlapping transcripts immediately to avoid full-chrom groupbys.
    parts = parts[parts[transcript].isin(span.index)]

    if span.empty:
        span_cols = ["start", "end", "name"] + (["strand"] if strand is not None else [])
        return (
            pd.DataFrame(columns=span_cols, index=pd.Index([], name=transcript)),
            pd.DataFrame(columns=["transcript", "start", "end", "feature", "full"]),
        )

    sub_gb = parts.groupby(transcript, sort=False, observed=True)
    if name is not None:
        names = sub_gb[name].first().reindex(span.index).astype(object)
        if "gene_id" in parts.columns and name != "gene_id":
            names = names.fillna(sub_gb["gene_id"].first().reindex(span.index).astype(object))
        span["name"] = names.fillna(pd.Series(span.index.astype(str), index=span.index))
    else:
        span["name"] = span.index.astype(str)
    if strand is not None:
        span["strand"] = sub_gb[strand].first().reindex(span.index)

    if transcripts == "longest":
        lengths = (parts[e] - parts[s]).clip(lower=0)
        cds_bp = (
            lengths.where(parts[feature] == "CDS", 0)
            .groupby(parts[transcript], sort=False, observed=True)
            .sum()
            .reindex(span.index, fill_value=0)
        )
        exon_bp = (
            lengths.where(parts[feature] == "exon", 0)
            .groupby(parts[transcript], sort=False, observed=True)
            .sum()
            .reindex(span.index, fill_value=0)
        )
        span = span.assign(_len=span["end"] - span["start"], _cds=cds_bp, _exon=exon_bp)
        span = (
            span.sort_values(["_len", "_cds", "_exon"], ascending=False, kind="stable")
            .groupby("name", sort=False, observed=True)
            .head(1)
            .drop(columns=["_len", "_cds", "_exon"])
        )
        span = span.sort_values("start", kind="stable")
        parts = parts[parts[transcript].isin(span.index)]
    elif transcripts == "collapse":
        gene_of = span["name"].to_dict()
        parts_g = parts.assign(_gene=parts[transcript].map(gene_of))
        agg_spec = {"start": ("start", "min"), "end": ("end", "max")}
        if strand is not None:
            agg_spec["strand"] = ("strand", "first")
        cspan = span.groupby("name", sort=False, observed=True).agg(**agg_spec)
        cspan["name"] = cspan.index.astype(str)
        cspan = cspan.sort_values("start", kind="stable")
        col_order = ["start", "end", "name"] + (["strand"] if strand is not None else [])
        cspan = cspan[col_order]

        rows = []
        for gname, gdf in parts_g.groupby("_gene", sort=False, observed=True):
            has_cds = bool((gdf[feature] == "CDS").any())
            for feat in ("exon", "CDS"):
                sub_f = gdf[gdf[feature] == feat]
                if sub_f.empty:
                    continue
                ms, me = _merge_intervals(sub_f[s].to_numpy(), sub_f[e].to_numpy())
                full = (feat == "CDS") or (not has_cds)
                for si, ei in zip(ms, me):
                    rows.append(
                        {"transcript": gname, "start": si, "end": ei, "feature": feat, "full": full}
                    )
        out = pd.DataFrame(rows, columns=["transcript", "start", "end", "feature", "full"])
        return cspan, out
    else:
        span = span.sort_values("start", kind="stable")

    coding = set(parts.loc[parts[feature] == "CDS", transcript])
    out = pd.DataFrame(
        {
            "transcript": parts[transcript].to_numpy(),
            "start": parts[s].to_numpy(),
            "end": parts[e].to_numpy(),
            "feature": parts[feature].to_numpy(),
        }
    )
    out["full"] = (out["feature"] == "CDS") | ~out["transcript"].isin(coding)
    return span, out


# Links


def link_arcs(
    df: pd.DataFrame,
    region: RegionLike,
    cols1: Sequence[str] = ("chrom1", "start1", "end1"),
    cols2: Sequence[str] = ("chrom2", "start2", "end2"),
    mode: str = "any",
) -> pd.DataFrame:
    """Paired intra-chromosomal intervals overlapping a region, with anchor midpoints.

    Parameters
    ----------
    df : pandas.DataFrame
        BEDPE-like table (such as ``pymisha`` 2D intervals) with two sets of
        ``chrom, start, end`` columns.
    region : Region, str or tuple
    cols1, cols2 : tuple of str
        Column names of the first and second anchor.
    mode : {"any", "both"}
        ``"any"`` keeps links where at least one anchor overlaps ``region``;
        ``"both"`` requires both anchors to overlap ``region``.

    Returns
    -------
    pandas.DataFrame
        Filtered copy of ``df`` with added ``x1``, ``x2`` (anchor midpoints)
        and ``span`` (``abs(x2 - x1)``), sorted by ``min(x1, x2)``.
    """
    if mode not in ("any", "both"):
        raise ValueError(f"mode must be 'any' or 'both', got {mode!r}")
    region = as_region(region)
    c1, s1, e1 = cols1
    c2, s2, e2 = cols2
    check_columns(df, [*cols1, *cols2])
    on_chrom = chrom_mask(df[c1], region.chrom) & chrom_mask(df[c2], region.chrom)
    ov1 = (df[e1] > region.start) & (df[s1] < region.end)
    ov2 = (df[e2] > region.start) & (df[s2] < region.end)
    keep = on_chrom & (ov1 & ov2 if mode == "both" else ov1 | ov2)
    sub = df.loc[keep.fillna(False).astype(bool)].copy()
    x1 = (sub[s1].to_numpy(dtype=float) + sub[e1].to_numpy(dtype=float)) / 2
    x2 = (sub[s2].to_numpy(dtype=float) + sub[e2].to_numpy(dtype=float)) / 2
    sub["x1"] = x1
    sub["x2"] = x2
    sub["span"] = np.abs(x2 - x1)
    order = np.argsort(np.minimum(x1, x2), kind="stable")
    return sub.iloc[order].reset_index(drop=True)


# Logos


def _logo_values(df, region, bases, cols):
    region = as_region(region)
    bases = list(bases)
    check_columns(df, bases)
    sub = select(df, region, cols)
    starts, ends = clipped(sub, region, cols)
    valid = ends > starts
    starts, ends = starts[valid], ends[valid]
    if len(starts) > 1 and bool(np.any(starts[1:] < ends[:-1])):
        raise ValueError("logo rows overlap; each position must appear once")
    raw = sub.iloc[np.nonzero(valid)[0]][bases].to_numpy(dtype=float)
    values = np.where(np.isfinite(raw), raw, 0.0)
    return starts, ends, values


def logo_stacks(
    df: pd.DataFrame,
    region: RegionLike,
    bases: Sequence[str] = ("A", "C", "G", "T"),
    cols: Sequence[str] = DEFAULT_COLS,
) -> pd.DataFrame:
    """Letter boxes of a sequence logo within a region.

    At each position the positive values are stacked upward from zero in
    increasing order, so the largest is on top, and the negative values
    downward with the largest magnitude at the bottom.

    Parameters
    ----------
    df : pandas.DataFrame
        Rows with the ``cols`` columns and one numeric column per letter in
        ``bases``; non-finite values count as zero.
    region : Region, str or tuple
    bases : sequence of str
        Columns to stack; each column name is the letter.
    cols : tuple of str
        Names of the chrom, start and end columns.

    Returns
    -------
    pandas.DataFrame
        ``start``, ``end`` (clipped to the region), ``base``, ``bottom`` and
        ``top``, one row per non-zero letter, sorted by start and then from
        zero outward. ``bottom`` is the end nearer zero, so ``top < bottom``
        for letters below zero.

    Raises
    ------
    KeyError
        If a column is missing.
    ValueError
        If rows overlap.
    """
    starts, ends, values = _logo_values(df, region, bases, cols)
    names = np.asarray(list(bases), dtype=object)
    parts = []
    for sign in (1.0, -1.0):
        mag = np.where(sign * values > 0, np.abs(values), 0.0)
        order = np.argsort(mag, axis=1, kind="stable")
        m = np.take_along_axis(mag, order, axis=1)
        top = sign * np.cumsum(m, axis=1)
        bottom = top - sign * m
        row = np.repeat(np.arange(len(starts)), len(names))
        keep = m.ravel() > 0
        parts.append(pd.DataFrame({
            "_row": row[keep],
            "_sign": -sign,
            "start": starts[row[keep]],
            "end": ends[row[keep]],
            "base": names[order.ravel()[keep]],
            "bottom": bottom.ravel()[keep],
            "top": top.ravel()[keep],
        }))
    out = pd.concat(parts, ignore_index=True).sort_values(["_row", "_sign"], kind="stable")
    return out.drop(columns=["_row", "_sign"]).reset_index(drop=True)


def position_totals(
    df: pd.DataFrame,
    region: RegionLike,
    bases: Sequence[str] = ("A", "C", "G", "T"),
    cols: Sequence[str] = DEFAULT_COLS,
) -> pd.DataFrame:
    """Summed positive and negative logo values per position.

    This is what a logo track draws when zoomed out too far for letters.

    Parameters
    ----------
    df, region, bases, cols :
        As in :func:`logo_stacks`.

    Returns
    -------
    pandas.DataFrame
        ``start``, ``end`` (clipped to the region), ``pos`` (sum of positive
        values, >= 0) and ``neg`` (sum of negative values, <= 0), one row
        per position, sorted by start.

    Raises
    ------
    KeyError
        If a column is missing.
    ValueError
        If rows overlap.
    """
    starts, ends, values = _logo_values(df, region, bases, cols)
    return pd.DataFrame({
        "start": starts,
        "end": ends,
        "pos": np.where(values > 0, values, 0.0).sum(axis=1),
        "neg": np.where(values < 0, values, 0.0).sum(axis=1),
    })


# Axis


def genomic_unit(length: int) -> Tuple[str, float]:
    """Unit for labelling a window of ``length`` bp: ``("Mb", 1e6)``, ``("kb", 1e3)`` or ``("bp", 1.0)``."""
    if length >= 2_000_000:
        return "Mb", 1e6
    if length >= 2_000:
        return "kb", 1e3
    return "bp", 1.0
