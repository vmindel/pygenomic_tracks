"""Figure layout and genomic axis formatting."""
from __future__ import annotations

from typing import List, Optional, Sequence, Tuple, Union

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import FixedLocator, FuncFormatter, MaxNLocator

from ._coords import Region, RegionLike, as_region
from .geometry import genomic_unit

_unit = genomic_unit


def _fmt_coord(val: float, scale: float, signed: bool = False) -> str:
    s = f"{val / scale:,.3f}".rstrip("0").rstrip(".")
    if s == "-0":
        s = "0"
    if signed and val > 0 and s != "0":
        return "+" + s
    return s


def format_genomic_axis(
    ax,
    region: RegionLike,
    xlabel: bool = True,
    origin: Optional[int] = None,
) -> None:
    """Set the x-limits to ``region`` and label ticks in bp, kb or Mb.

    Track functions call this themselves; use it directly for axes you draw
    on with plain matplotlib, or to switch to relative coordinates with
    ``origin=``.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
    region : Region, str or tuple
    xlabel : bool
        Also set the axis label, e.g. ``"chr2 (kb)"``.
    origin : int, optional
        If given, label ticks as signed distances from ``origin`` (e.g. a
        TSS coordinate: ``-5``, ``0``, ``+5``).
    """
    region = as_region(region)
    unit, scale = _unit(region.length)
    ax.set_xlim(region.start, region.end)
    if origin is None:
        if unit == "bp":
            nbins = 3 if region.end >= 10_000_000 else 5
            ax.xaxis.set_major_locator(MaxNLocator(nbins=nbins, integer=True))
        else:
            ax.xaxis.set_major_locator(MaxNLocator(nbins=5))
        ax.xaxis.set_major_formatter(FuncFormatter(lambda x, _: _fmt_coord(x, scale)))
        if xlabel:
            ax.set_xlabel(f"{region.chrom} ({unit})")
    else:
        origin = int(origin)
        rel_ticks = MaxNLocator(nbins=5, integer=(unit == "bp")).tick_values(
            region.start - origin, region.end - origin
        )
        abs_ticks = [t + origin for t in rel_ticks if region.start <= t + origin <= region.end]
        ax.xaxis.set_major_locator(FixedLocator(abs_ticks))
        ax.xaxis.set_major_formatter(
            FuncFormatter(lambda x, _: _fmt_coord(x - origin, scale, signed=True))
        )
        if xlabel:
            ax.set_xlabel(f"{region.chrom} relative to {origin:,} ({unit})")


def _nice_bar_length(window: int) -> int:
    target = max(1.0, window * 0.2)
    exp = int(np.floor(np.log10(target)))
    best = 1
    for e in (exp - 1, exp, exp + 1):
        base = 10 ** max(0, e)
        for mult in (1, 2, 5):
            cand = mult * base
            if cand <= window * 0.3:
                best = cand
    return max(1, int(best))


def _format_length(length: int) -> str:
    if length >= 1_000_000:
        return f"{length / 1e6:g} Mb"
    if length >= 1_000:
        return f"{length / 1e3:g} kb"
    return f"{length:g} bp"


def scalebar(
    ax,
    region: RegionLike,
    length: Optional[int] = None,
    loc: str = "upper right",
    pad: float = 0.04,
    color: str = "0.15",
    fontsize: float = 7,
    hide_axis: bool = False,
):
    """Draw a genomic scale bar on ``ax``.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
    region : Region, str or tuple
    length : int, optional
        Bar length in bp. Chosen automatically (~20% of the window, rounded
        to 1, 2 or 5 × 10^k) when omitted.
    loc : {"upper right", "upper left", "lower right", "lower left"}
        Corner of the axes.
    pad : float
        Horizontal inset from the axes edge, as a fraction of window length.
    color : matplotlib colour
    fontsize : float
    hide_axis : bool
        If ``True``, also hide the bottom spine, x-ticks and x-label on ``ax``
        (common for publication figures).

    Returns
    -------
    matplotlib.axes.Axes
        ``ax``, for chaining.
    """
    valid_locs = ("upper right", "upper left", "lower right", "lower left")
    if loc not in valid_locs:
        raise ValueError(f"loc must be one of {valid_locs}, got {loc!r}")
    region = as_region(region)
    bar_len = _nice_bar_length(region.length) if length is None else int(length)
    if bar_len <= 0:
        raise ValueError(f"length must be > 0, got {bar_len}")

    x_pad = pad * region.length
    if "right" in loc:
        x1 = region.end - x_pad
        x0 = x1 - bar_len
    else:
        x0 = region.start + x_pad
        x1 = x0 + bar_len
    if "upper" in loc:
        y_bar, y_txt, va = 0.90, 0.83, "top"
    else:
        y_bar, y_txt, va = 0.10, 0.17, "bottom"

    trans = ax.get_xaxis_transform()
    ax.plot(
        [x0, x1], [y_bar, y_bar], color=color, linewidth=1.5,
        solid_capstyle="butt", transform=trans, clip_on=False, gid="pygt-scalebar",
    )
    ax.text(
        (x0 + x1) / 2, y_txt, _format_length(bar_len), transform=trans,
        ha="center", va=va, fontsize=fontsize, color=color, gid="pygt-scalebar-label",
    )
    if hide_axis:
        for sib in ax.get_shared_x_axes().get_siblings(ax):
            sib.spines["bottom"].set_visible(False)
            sib.set_xlabel("")
        ax.set_xticks([])
    return ax


def _is_shared_x(ax) -> bool:
    return len(ax.get_shared_x_axes().get_siblings(ax)) > 1


def finish_track(ax, region: Region, label: Optional[str]) -> None:
    """Common end-of-track styling: x-axis, spines, track label."""
    # Shared axes get their x-label from figure(); a standalone ax labels itself.
    format_genomic_axis(ax, region, xlabel=not _is_shared_x(ax))
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    if label is not None:
        ax.set_ylabel(label, rotation=0, ha="right", va="center")


def hide_y(ax) -> None:
    ax.spines["left"].set_visible(False)
    ax.set_yticks([])


def figure(
    region: RegionLike,
    heights: Union[int, Sequence[float]] = 3,
    width: float = 8.0,
    track_height: float = 0.9,
    hspace: float = 0.15,
) -> Tuple[plt.Figure, List]:
    """Create stacked track axes sharing one genomic x-axis.

    Parameters
    ----------
    region : Region, str or tuple
        The window; sets the x-limits and the axis label of the bottom track.
    heights : int or sequence of float
        Number of tracks, or their relative heights (all positive).
    width : float
        Figure width in inches.
    track_height : float
        Inches per unit of ``heights``.
    hspace : float
        Vertical space between tracks, as a fraction of the mean track height.

    Returns
    -------
    fig : matplotlib.figure.Figure
    axes : list of matplotlib.axes.Axes
        One per track, top to bottom.
    """
    region = as_region(region)
    if isinstance(heights, bool):
        raise TypeError("heights must be a positive int or sequence of positive floats, not bool")
    if isinstance(heights, int):
        if heights < 1:
            raise ValueError(f"heights must be >= 1, got {heights}")
        heights = [1.0] * heights
    else:
        heights = [float(h) for h in heights]
        if not heights or any(h <= 0 for h in heights):
            raise ValueError(f"heights must be a non-empty sequence of positive numbers, got {heights!r}")
    fig, axes = plt.subplots(
        len(heights),
        1,
        figsize=(width, sum(heights) * track_height + 0.6),
        sharex=True,
        squeeze=False,
        gridspec_kw={"height_ratios": heights, "hspace": hspace},
    )
    axes = list(axes[:, 0])
    for ax in axes:
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
    for ax in axes[:-1]:
        ax.spines["bottom"].set_visible(False)
        ax.tick_params(axis="x", length=0)
    format_genomic_axis(axes[-1], region)
    fig.align_ylabels(axes)
    return fig, axes
