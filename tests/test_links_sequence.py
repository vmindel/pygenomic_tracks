"""Tests for pygt.links, pygt.sequence and mocked pygt.from_bigwig."""
import sys
import types

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest

import pygenomic_tracks as pygt
from pygenomic_tracks import geometry as G


@pytest.fixture
def ax():
    fig, ax = plt.subplots(figsize=(6, 1.5))
    yield ax
    plt.close(fig)


def test_link_arcs_modes_and_chrom_matching():
    df = pygt.example_links()
    region = pygt.Region("chr2", 1_220_000, 1_270_000)
    any_sub = G.link_arcs(df, region, mode="any")
    both_sub = G.link_arcs(df, region, mode="both")
    assert len(any_sub) > len(both_sub) >= 1
    assert (any_sub["span"] > 0).all()
    # chr-prefix fallback works on links too
    df_nochr = df.assign(chrom1="2", chrom2="2")
    assert len(G.link_arcs(df_nochr, region)) == len(any_sub)
    with pytest.raises(ValueError, match="mode"):
        G.link_arcs(df, region, mode="invalid")


def test_links_track_drawing_colors_and_flip(ax):
    df = pygt.example_links()
    region = pygt.example_region()
    pygt.links(df, ax, region, color_by="kind", legend=True, label="Loops")
    assert len(ax.collections) == 1
    assert [t.get_text() for t in ax.get_legend().get_texts()] == ["CTCF", "E-P"]
    assert ax.get_ylim()[1] > ax.get_ylim()[0]

    ax.clear()
    pygt.links(df, ax, region, color_by="score", height_by="score", flip=True)
    assert ax.get_ylim()[0] > ax.get_ylim()[1]

    # Empty region draws cleanly
    ax.clear()
    pygt.links(df, ax, "chr9:0-1000")
    assert not ax.collections


def test_sequence_track_from_string_and_dataframe(ax):
    region = ("chr2", 100, 110)
    pygt.sequence("ACGTNacgtn", ax, region, label="DNA")
    assert len(ax.collections) == 1
    assert [t.get_text() for t in ax.texts] == list("ACGTNACGTN")

    # Zoomed-out auto mode omits letters but keeps coloured tiles
    ax.clear()
    pygt.sequence("A" * 500, ax, ("chr2", 0, 500))
    assert len(ax.collections) == 1 and len(ax.texts) == 0

    # DataFrame input (example_attributions ref column)
    ax.clear()
    hyp = pygt.example_attributions()
    pygt.sequence(hyp, ax, ("chr2", 1_321_460, 1_321_470), base="ref")
    assert len(ax.texts) == 10

    # 1-element list as returned by pymisha.gseq_extract
    ax.clear()
    pygt.sequence(["ACGT"], ax, ("chr2", 0, 4))
    assert [t.get_text() for t in ax.texts] == list("ACGT")


def test_from_bigwig_chr_toggle_clamp_and_nbins(monkeypatch):
    class FakeBW:
        def chroms(self):
            return {"1": 1000}

        def intervals(self, chrom, start, end):
            assert chrom == "1" and start == 0 and end == 1000
            return [(0, 500, 2.5), (500, 1000, 5.0)]

        def stats(self, chrom, start, end, type="mean", nBins=1):
            assert chrom == "1" and start == 0 and end == 1000 and type == "max"
            return [2.5, None, 5.0, 1.0][:nBins]

        def close(self):
            pass

    fake_mod = types.SimpleNamespace(open=lambda path: FakeBW())
    monkeypatch.setitem(sys.modules, "pyBigWig", fake_mod)

    # Region requests chr1 and overshoots chrom length 1000 -> toggles to "1" and clamps end
    df = pygt.from_bigwig("fake.bw", "chr1:0-5000")
    assert len(df) == 2 and df["chrom"].iloc[0] == "chr1"

    # Fast C-binned stats path
    binned = pygt.from_bigwig("fake.bw", "chr1:0-5000", n_bins=4, agg="max")
    assert len(binned) == 4 and np.isnan(binned["signal"].iloc[1]) and binned["end"].iloc[-1] == 1000

    # Missing chrom returns empty DataFrame cleanly instead of RuntimeError
    empty = pygt.from_bigwig("fake.bw", "chr99:0-500")
    assert empty.empty and list(empty.columns) == ["chrom", "start", "end", "signal"]


def test_highlight_span_gaps_and_dataframe():
    region = pygt.example_region()
    fig, axes = pygt.figure(region, heights=[1, 0.5])
    pygt.signal(pygt.example_signal("chec"), axes[0], region)
    pygt.intervals(pygt.example_peaks(), axes[1], region)
    pygt.highlight(axes, [(1_260_000, 1_274_000)], color="gold", label="Enhancers")
    assert any(a.get_gid() == "pygt-highlight" for a in fig.artists)
    assert any(t.get_gid() == "pygt-highlight-label" for t in axes[0].texts)
    assert axes[0].patch.get_facecolor()[3] == 0.0

    # DataFrame input filters by chromosome and window; span_gaps=False uses axvspan
    df = pd.DataFrame({
        "chrom": ["chr2", "chr3"],
        "start": [1_318_000, 1_318_000],
        "end": [1_324_000, 1_324_000],
        "kind": ["P2", "other"],
    })
    pygt.highlight(axes, df, color_by="kind", label_by="kind", span_gaps=False)
    assert any(p.get_gid() == "pygt-highlight" for p in axes[0].patches)
    assert [t.get_text() for t in axes[0].texts if t.get_gid() == "pygt-highlight-label"] == [
        "Enhancers", "P2"
    ]
    plt.close(fig)


def test_zoom_figure_and_zoom_connect():
    wide = pygt.example_region()
    zoom = pygt.Region("chr2", 1_321_445, 1_321_555)
    hyp = pygt.example_attributions()
    fig, wide_axes, zoom_axes = pygt.zoom_figure(wide, zoom, [1.0, 0.6], [1.0, 0.3])
    pygt.signal(pygt.example_signal("chec"), wide_axes[0], wide)
    pygt.genes(pygt.example_gtf_path(), wide_axes[1], wide, transcripts="longest")
    pygt.logo(hyp, zoom_axes[0], zoom)
    pygt.sequence(hyp, zoom_axes[1], zoom, base="ref")

    # Top x-axis spine stays visible on wide_axes[0] after finish_track
    assert wide_axes[0].spines["top"].get_visible()
    assert wide_axes[0].xaxis.get_ticks_position() == "top"

    # zoom_connect infers zoom_region from zoom_axes automatically when omitted
    pygt.zoom_connect(wide_axes, zoom_axes)
    gids = {a.get_gid() for a in fig.artists}
    assert {"pygt-zoom-band", "pygt-zoom-cone", "pygt-zoom-edge"} <= gids
    plt.close(fig)


def test_mark_variants_across_logo_and_sequence():
    zoom = pygt.Region("chr2", 1_321_455, 1_321_510)
    hyp = pygt.example_attributions()
    fig, axes = pygt.figure(zoom, heights=[1.0, 0.3])
    pygt.logo(hyp, axes[0], zoom)
    pygt.sequence(hyp, axes[1], zoom, base="ref")
    pygt.mark_variants(axes, [
        (1_321_463, "SNP C>A"),
        (1_321_498, 1_321_500, "Edit"),
        1_321_480,
    ])
    # Logo axis gets shaded spans + dotted edges + top labels
    assert sum(p.get_gid() == "pygt-variant" for p in axes[0].patches) == 3
    assert sum(line.get_gid() == "pygt-variant-edge" for line in axes[0].lines) == 6
    assert [t.get_text() for t in axes[0].texts if t.get_gid() == "pygt-variant-label"] == [
        "SNP C>A", "Edit"
    ]
    # Sequence axis gets crisp frame rectangles and no duplicate labels
    assert sum(p.get_gid() == "pygt-variant" for p in axes[1].patches) == 3
    assert not any(t.get_gid() == "pygt-variant-label" for t in axes[1].texts)

    # DataFrame input with `pos` column + chrom filtering
    vdf = pd.DataFrame({
        "chrom": ["chr2", "chr9"],
        "pos": [1_321_470, 1_321_472],
        "id": ["rs1", "rs_other"],
    })
    pygt.mark_variants(axes[0], vdf, label_by="id")
    assert "rs1" in [t.get_text() for t in axes[0].texts if t.get_gid() == "pygt-variant-label"]
    assert "rs_other" not in [t.get_text() for t in axes[0].texts]
    plt.close(fig)
