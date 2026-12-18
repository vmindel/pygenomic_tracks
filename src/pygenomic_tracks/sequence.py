"""Reference sequence tracks: coloured nucleotide or residue tiles and letters."""
from __future__ import annotations

from typing import Mapping, Optional, Sequence, Union

import numpy as np
import pandas as pd
from matplotlib.collections import PatchCollection
from matplotlib.patches import Rectangle

from ._coords import DEFAULT_COLS, RegionLike, as_region, check_columns, clipped, select
from .layout import finish_track, hide_y
from .logo import BASE_COLORS, _sequence_chars


def sequence(
    seq,
    ax,
    region: RegionLike,
    start: Optional[int] = None,
    base: str = "base",
    cols: Sequence[str] = DEFAULT_COLS,
    colors: Optional[Mapping[str, str]] = None,
    color: str = "0.75",
    text_color: str = "white",
    letters: Union[bool, str] = "auto",
    min_letter_px: float = 5.0,
    fontsize: Optional[float] = None,
    label: Optional[str] = None,
):
    """Draw a reference sequence strip of coloured base tiles and letters.

    Useful right beneath a zoomed-in signal, interval or logo track to inspect
    motifs and sequence edits.

    Parameters
    ----------
    seq : str, bytes, array-like or pandas.DataFrame
        Either a sequence string/array (e.g. from ``pymisha.gseq_extract`` or
        ``pyfaidx``) starting at ``start`` (defaults to ``region.start``), or a
        DataFrame with ``chrom, start, end`` and a ``base`` column (e.g.
        ``example_attributions()`` with ``base="ref"``).
    ax : matplotlib.axes.Axes
    region : Region, str or tuple
        Window to draw, 0-based half-open.
    start : int, optional
        0-based coordinate of the first character when ``seq`` is a string or
        array. Defaults to ``region.start``. Ignored for DataFrames.
    base : str
        Column holding the base character when ``seq`` is a DataFrame.
    cols : tuple of str
        Names of the chrom, start and end columns for a DataFrame.
    colors : dict, optional
        ``{letter: colour}`` merged over the nucleotide defaults (A green, C
        blue, G orange, T/U red).
    color : matplotlib colour
        Fallback tile colour for unknown letters (e.g. ``N``) or non-nucleotide
        alphabets.
    text_color : matplotlib colour
        Colour of base letters drawn inside tiles.
    letters : "auto", True or False
        ``"auto"`` draws letters when one position spans at least
        ``min_letter_px`` pixels of ``ax`` and otherwise coloured tiles only.
    min_letter_px : float
        Minimum pixel width per position to draw letters under ``"auto"``.
    fontsize : float, optional
        Letter size in points; chosen automatically from tile width if omitted.
    label : str, optional
        Track label printed to the left of the axes.

    Returns
    -------
    matplotlib.axes.Axes
        ``ax``, for chaining.
    """
    if not (letters == "auto" or isinstance(letters, bool)):
        raise ValueError(f"letters must be 'auto', True or False, got {letters!r}")
    region = as_region(region)

    if isinstance(seq, pd.DataFrame):
        check_columns(seq, [base])
        sub = select(seq, region, cols)
        starts, ends = clipped(sub, region, cols)
        valid = ends > starts
        starts, ends = starts[valid], ends[valid]
        chars = [
            "" if pd.isna(v) else str(v).upper()
            for v in sub.iloc[np.nonzero(valid)[0]][base]
        ]
    else:
        arr = _sequence_chars(seq)
        seq_start = region.start if start is None else int(start)
        if seq_start < 0:
            raise ValueError(f"start must be >= 0, got {seq_start}")
        i0 = max(0, region.start - seq_start)
        i1 = min(len(arr), region.end - seq_start)
        if i1 > i0:
            starts = (seq_start + np.arange(i0, i1)).astype(float)
            ends = starts + 1.0
            chars = arr[i0:i1].tolist()
        else:
            starts = np.array([], dtype=float)
            ends = np.array([], dtype=float)
            chars = []

    unique = {c for c in chars if c}
    nucleotide = bool(unique) and unique <= set("ACGTUN")
    cmap = {**(BASE_COLORS if nucleotide else {}), **(colors or {})}
    tile_colors = [cmap.get(c, color) for c in chars]

    if len(starts):
        boxes = [Rectangle((s, 0.0), e - s, 1.0) for s, e in zip(starts, ends)]
        ax.add_collection(PatchCollection(
            boxes, facecolors=tile_colors, edgecolors="none", zorder=1
        ))
        px = max(1.0, ax.get_window_extent().width)
        px_per_bp = px / region.length
        draw_letters = (px_per_bp >= min_letter_px) if letters == "auto" else letters
        if draw_letters:
            fs = fontsize if fontsize is not None else min(
                9.0, max(5.0, px_per_bp * 0.65 * 72 / ax.figure.dpi)
            )
            for s, e, ch in zip(starts, ends, chars):
                if ch:
                    ax.text(
                        (s + e) / 2, 0.5, ch, ha="center", va="center",
                        fontsize=fs, weight="bold", color=text_color,
                        zorder=2, clip_on=True,
                    )

    ax.set_ylim(0.0, 1.0)
    ax._pygt_track = "sequence"
    finish_track(ax, region, label)
    hide_y(ax)
    return ax
