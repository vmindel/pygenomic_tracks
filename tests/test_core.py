import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest

import pygenomic_tracks as pygt
from pygenomic_tracks._coords import Region
from pygenomic_tracks.signal import _bin_signal, _to_stairs


@pytest.fixture
def ax():
    fig, ax = plt.subplots(figsize=(6, 1.5))
    yield ax
    plt.close(fig)


# --- regions and selection -------------------------------------------------

def test_region_parsing():
    assert pygt.as_region("chr2:1,200,000-1,350,000") == Region("chr2", 1_200_000, 1_350_000)
    assert pygt.as_region(("chrX", 10, 20)) == Region("chrX", 10, 20)
    # Underscores in chromosome/scaffold names must be preserved
    assert pygt.as_region("chr1_KI270706v1_random:100_000-200_000") == Region(
        "chr1_KI270706v1_random", 100_000, 200_000
    )
    assert pygt.as_region("NC_000001.11:1_000-2_000") == Region("NC_000001.11", 1_000, 2_000)
    with pytest.raises(ValueError):
        pygt.as_region("chr2:100-50")
    with pytest.raises(ValueError):
        pygt.as_region("chr2-100-200")
    with pytest.raises(ValueError):
        pygt.as_region("chr2:,-100")


def test_region_helpers():
    r = Region("chr2", 100, 200)
    assert r.center == 150
    assert r.expand(50) == Region("chr2", 50, 250)
    assert r.expand(500) == Region("chr2", 0, 700)
    assert r.expand(10, 30) == Region("chr2", 90, 230)
    assert r.overlaps(("chr2", 190, 300))
    assert r.overlaps("2:190-300")
    assert not r.overlaps("chr2:200-300")
    assert not r.overlaps("chr3:100-200")
    assert Region("chrM", 0, 100).overlaps("MT:50-150")


def test_select_overlap_and_chr_prefix():
    df = pd.DataFrame({"chrom": ["1", "1", "1", "2"], "start": [0, 90, 200, 100],
                       "end": [10, 110, 300, 150]})
    sub = pygt.select(df, Region("chr1", 100, 250))
    assert sub["start"].tolist() == [90, 200]
    # select accepts RegionLike (str/tuple), not just Region
    assert pygt.select(df, "chr1:100-250")["start"].tolist() == [90, 200]
    assert pygt.select(df, ("chr1", 100, 250))["start"].tolist() == [90, 200]


def test_select_mito_mixed_and_nullable_na():
    mito = pd.DataFrame({"chrom": ["MT", "1"], "start": [10, 10], "end": [20, 20]})
    assert len(pygt.select(mito, "chrM:0-50")) == 1
    mixed = pd.DataFrame({"chrom": pd.Series([1, "X"], dtype=object),
                          "start": [10, 10], "end": [20, 20]})
    assert len(pygt.select(mixed, "chr1:0-50")) == 1
    nullable = pd.DataFrame({
        "chrom": pd.Series(["chr1", pd.NA], dtype="string"),
        "start": pd.Series([10, pd.NA], dtype="Int64"),
        "end": pd.Series([20, pd.NA], dtype="Int64"),
    })
    assert len(pygt.select(nullable, "chr1:0-50")) == 1


def test_select_categorical_chrom():
    df = pd.DataFrame({"chrom": pd.Categorical(["chr1", "chr2"]), "start": [0, 0], "end": [5, 5]})
    assert len(pygt.select(df, Region("chr2", 0, 10))) == 1


def test_missing_column_message():
    with pytest.raises(KeyError, match="missing"):
        pygt.select(pd.DataFrame({"chr": ["1"], "start": [0], "end": [1]}), Region("1", 0, 1))


# --- packing ----------------------------------------------------------------

def test_pack_rows():
    assert pygt.pack_rows([0, 20, 40], [10, 30, 50]).tolist() == [0, 0, 0]
    assert pygt.pack_rows([0, 5, 12], [10, 15, 20]).tolist() == [0, 1, 0]
    assert pygt.pack_rows([0, 11], [10, 20], gap=5).tolist() == [0, 1]


# --- signal ----------------------------------------------------------------

def test_to_stairs_inserts_nan_gaps():
    edges, vals = _to_stairs(np.array([0., 10, 30]), np.array([10., 20, 40]), np.array([1., 2, 3]))
    assert edges.tolist() == [0, 10, 20, 30, 40]
    assert vals[[0, 1, 3]].tolist() == [1, 2, 3]
    assert np.isnan(vals[2])


def test_bin_signal_max_and_weighted_mean():
    region = Region("c", 0, 100)
    starts = np.array([0., 25, 50])
    ends = np.array([25., 50, 100])
    vals = np.array([1., 3, 5])
    _, mx = _bin_signal(starts, ends, vals, region, 2, "max")
    assert mx.tolist() == [3, 5]
    _, mean = _bin_signal(starts, ends, vals, region, 2, "mean")
    assert mean.tolist() == [2, 5]


def test_bin_signal_empty_bins_are_nan():
    _, out = _bin_signal(np.array([0.]), np.array([10.]), np.array([1.]), Region("c", 0, 100), 10, "max")
    assert out[0] == 1 and np.isnan(out[1:]).all()


def test_signal_overlap_requires_binning(ax):
    df = pd.DataFrame({"chrom": "c", "start": [0, 5], "end": [10, 15], "signal": [1, 2]})
    with pytest.raises(ValueError, match="overlap"):
        pygt.signal(df, ax, ("c", 0, 20), n_bins=None)
    pygt.signal(df, ax, ("c", 0, 20))  # auto-binning handles it


def test_signal_draws_and_sets_limits(ax):
    df = pd.DataFrame({"chrom": "chr1", "start": np.arange(0, 1000, 10),
                       "end": np.arange(10, 1010, 10), "v": np.linspace(0, 9, 100)})
    pygt.signal(df, ax, "chr1:0-1000", value="v", n_bins=None, range_label=False)
    assert ax.get_xlim() == (0, 1000)
    assert ax.get_ylim()[1] == pytest.approx(9)


def test_signal_empty_region(ax):
    df = pd.DataFrame({"chrom": "chr1", "start": [0], "end": [10], "signal": [1.0]})
    pygt.signal(df, ax, "chr2:0-100")
    assert ax.get_ylim() == (0.0, 1.0)


def test_signal_empty_respects_ylim_and_name(ax):
    df = pd.DataFrame({"chrom": "chr1", "start": [0], "end": [10], "signal": [1.0]})
    pygt.signal(df, ax, "chr2:0-100", ylim=60, name="ko")
    assert ax.get_ylim() == (0.0, 60.0)
    lbl = next(t for t in ax.texts if t.get_gid() == "pygt-range")
    assert lbl.get_text() == "[0 - 60]"


def test_signal_inf_neg_color_flip_baseline_and_validation(ax):
    df = pd.DataFrame({
        "chrom": "chr1", "start": [0, 10, 20, 30], "end": [10, 20, 30, 40],
        "signal": [2.0, -3.0, np.inf, -np.inf],
    })
    pygt.signal(df, ax, "chr1:0-40", n_bins=None, color="red", neg_color="blue")
    assert ax.get_ylim() == pytest.approx((-3.0, 2.0))
    assert any(line.get_gid() == "pygt-baseline" for line in ax.lines)

    ax.clear()
    pygt.signal(df, ax, "chr1:0-40", n_bins=None, flip=True, ylim=10)
    assert ax.get_ylim() == (10.0, 0.0)

    with pytest.raises(ValueError, match="n_bins"):
        pygt.signal(df, ax, "chr1:0-40", n_bins="bogus")
    with pytest.raises(ValueError, match="n_bins"):
        pygt.signal(df, ax, "chr1:0-40", n_bins=0)


def test_signal_outline_has_no_baseline_fill(ax):
    df = pd.DataFrame({"chrom": "chr1", "start": [0, 20], "end": [10, 30], "signal": [5.0, 6.0]})
    pygt.signal(df, ax, "chr1:0-30", n_bins=None, fill=False)
    from matplotlib.patches import StepPatch

    patch = next(p for p in ax.patches if isinstance(p, StepPatch))
    assert patch.get_data().baseline is None


# --- intervals ---------------------------------------------------------------

def test_intervals_single_colour_default(ax):
    df = pd.DataFrame({"chrom": "c", "start": [0, 50], "end": [20, 70], "cre": ["a", "b"]})
    pygt.intervals(df, ax, ("c", 0, 100))
    faces = ax.collections[0].get_facecolors()
    assert len(faces) == 2 and np.allclose(faces[0], faces[1])
    assert ax.get_legend() is None


def test_intervals_categorical_and_numeric_colour(ax):
    df = pd.DataFrame({"chrom": "c", "start": [0, 50], "end": [20, 70],
                       "cre": ["a", "b"], "score": [1.0, 9.0]})
    pygt.intervals(df, ax, ("c", 0, 100), color_by="cre", legend=True)
    faces = ax.collections[0].get_facecolors()
    assert not np.allclose(faces[0], faces[1])
    assert [t.get_text() for t in ax.get_legend().get_texts()] == ["a", "b"]

    ax.clear()
    pygt.intervals(df, ax, ("c", 0, 100), color_by="score", palette="Greys")
    faces = ax.collections[0].get_facecolors()
    assert faces[1][:3].sum() < faces[0][:3].sum()  # higher score is darker in Greys


def test_intervals_min_width_keeps_short_features_visible(ax):
    df = pd.DataFrame({"chrom": "c", "start": [500_000], "end": [500_010]})
    pygt.intervals(df, ax, ("c", 0, 1_000_000), min_width_px=2)
    width = ax.collections[0].get_paths()[0].get_extents().width
    assert width > 10


def test_intervals_labels_and_packing(ax):
    df = pd.DataFrame({"chrom": "c", "start": [0, 5], "end": [10, 15], "name": ["x", "y"]})
    pygt.intervals(df, ax, ("c", 0, 100), label_by="name")
    assert {t.get_text() for t in ax.texts} == {"x", "y"}
    ys = [p.get_extents().y0 for p in ax.collections[0].get_paths()]
    assert ys[0] != ys[1]


def test_intervals_categorical_na_and_continuous_palette(ax):
    df = pd.DataFrame({
        "chrom": "c", "start": [0, 20, 40], "end": [10, 30, 50],
        "cat": pd.Categorical(["a", np.nan, "b"]),
        "lbl": ["p1", None, np.nan],
        "score": [np.nan, np.nan, np.nan],
    })
    # Categorical with NaN must not crash; NaN omitted from legend; None/NaN labels skipped
    pygt.intervals(df, ax, ("c", 0, 100), color_by="cat", palette="viridis",
                   label_by="lbl", legend=True)
    faces = ax.collections[0].get_facecolors()
    # Continuous cmap on categories must produce well-separated colours, not cmap(0) & cmap(1)
    assert not np.allclose(faces[0], faces[2], atol=0.1)
    assert [t.get_text() for t in ax.get_legend().get_texts()] == ["a", "b"]
    assert [t.get_text() for t in ax.texts] == ["p1"]

    # All-NaN numeric color_by must not warn or make boxes transparent
    ax.clear()
    pygt.intervals(df, ax, ("c", 0, 100), color_by="score", color="tab:red")
    assert np.all(ax.collections[0].get_facecolors()[:, 3] == 1.0)


# --- genes ---------------------------------------------------------------------

def _gtf():
    return pd.DataFrame({
        "chrom": "chr1",
        "feature": ["exon", "exon", "CDS", "CDS", "exon", "exon"],
        "start": [100, 400, 150, 400, 100, 400],
        "end": [200, 500, 200, 450, 200, 700],
        "strand": "+",
        "transcript_id": ["t1", "t1", "t1", "t1", "t2", "t2"],
        "gene_name": "G",
    })


def test_genes_draws_transcripts(ax):
    pygt.genes(_gtf(), ax, "chr1:0-1000")
    assert [t.get_text() for t in ax.texts] == ["G", "G"]


def test_genes_longest(ax):
    pygt.genes(_gtf(), ax, "chr1:0-1000", transcripts="longest")
    assert len(ax.texts) == 1


def test_genes_outside_region(ax):
    pygt.genes(_gtf(), ax, "chr1:5000-6000")
    assert len(ax.texts) == 0


def test_genes_collapse_highlight_and_single_exon_strand(ax):
    pygt.genes(_gtf(), ax, "chr1:0-1000", transcripts="collapse", highlight={"G": "crimson"})
    assert [t.get_text() for t in ax.texts] == ["G"]

    # Single-exon gene (e.g. yeast sacCer3) should draw white chevrons on top of the exon
    ax.clear()
    yeast = pd.DataFrame({
        "chrom": "chrI", "feature": ["exon", "CDS"],
        "start": [100, 100], "end": [900, 900],
        "strand": ["+", "+"], "transcript_id": ["YAL001C", "YAL001C"],
        "gene_name": ["TFC3", "TFC3"],
    })
    pygt.genes(yeast, ax, "chrI:0-1000")
    assert any(c.get_zorder() == 3 for c in ax.collections)

    # Missing gene_name in a Categorical column must not crash fillna or drop under longest
    ax.clear()
    unnamed = pd.DataFrame({
        "chrom": "chr1", "feature": ["exon"], "start": [100], "end": [300],
        "strand": ["+"], "transcript_id": ["t_unnamed"],
        "gene_name": pd.Categorical([np.nan], categories=["Known"]),
    })
    pygt.genes(unnamed, ax, "chr1:0-500", transcripts="longest", color=np.array([0.2, 0.2, 0.2, 1.0]))
    assert [t.get_text() for t in ax.texts] == ["t_unnamed"]


# --- io and layout ---------------------------------------------------------------

def test_read_gtf(tmp_path):
    p = tmp_path / "a.gtf"
    p.write_text(
        "#!genome-build test\n"
        'chr1\tsrc\tgene\t1\t100\t.\t+\t.\tgene_id "g1"; gene_name "G";\n'
        'chr1\tsrc\texon\t1\t100\t.\t+\t.\tgene_id "g1"; transcript_id "t1"; gene_name "G#1"; exon_number 1;\n'
        'chr1\tsrc\tCDS\t11\t50\t.\t+\t0\tgene_id "g1"; transcript_id "t1"; havana_gene_name "H";\n'
    )
    df = pygt.read_gtf(p, attributes=("gene_id", "gene_name", "transcript_id", "exon_number"))
    assert df["feature"].tolist() == ["exon", "CDS"]
    assert df["start"].tolist() == [0, 10] and df["end"].tolist() == [100, 50]
    assert df["transcript_id"].tolist() == ["t1", "t1"]
    assert df["gene_name"].iloc[0] == "G#1" and pd.isna(df["gene_name"].iloc[1])
    assert df["exon_number"].iloc[0] == "1"
    # Single-string features/attributes work without TypeError or char splitting
    ex_only = pygt.read_gtf(p, features="exon", attributes="gene_name")
    assert len(ex_only) == 1 and "gene_name" in ex_only.columns


def test_read_bed(tmp_path):
    p = tmp_path / "a.bed"
    p.write_text(
        "# header\n"
        "browser position chr1:0-100\n"
        "track type=bedGraph name=test\n"
        "chr1\t0\t10\tp#1\t5\t+\n"
        "chr1\t20\t30\tp2\t7\t-\n"
    )
    df = pygt.read_bed(p)
    assert list(df.columns) == ["chrom", "start", "end", "name", "score", "strand"]
    assert df["name"].iloc[0] == "p#1"

    # Overriding sep, header=0, or reading empty BED must not fail or clobber headers
    sp = tmp_path / "space.bed"
    sp.write_text("chr1 0 10\nchr1 20 30\n")
    assert len(pygt.read_bed(sp, sep=r"\s+")) == 2
    hdr = tmp_path / "hdr.bed"
    hdr.write_text("chrom\tstart\tend\tmy_val\nchr1\t0\t10\t42\n")
    assert list(pygt.read_bed(hdr, header=0).columns) == ["chrom", "start", "end", "my_val"]
    empty = tmp_path / "empty.bed"
    empty.write_text("# only comment\n")
    assert list(pygt.read_bed(empty).columns) == ["chrom", "start", "end"]


def test_figure_shares_x():
    fig, axes = pygt.figure("chr1:1,000,000-3,500,000", heights=[1, 0.5])
    assert len(axes) == 2
    assert axes[0].get_xlim() == (1_000_000, 3_500_000)
    assert axes[-1].get_xlabel() == "chr1 (Mb)"
    plt.close(fig)
    with pytest.raises(ValueError):
        pygt.figure("chr1:0-100", heights=[])
    with pytest.raises(TypeError):
        pygt.figure("chr1:0-100", heights=True)


def test_format_axis_integer_origin_and_scalebar(ax):
    # Tiny bp window gets integer ticks only
    pygt.format_genomic_axis(ax, "chr1:100-103")
    ticks = ax.get_xticks()
    assert np.all(ticks == np.floor(ticks))

    # Relative origin formatting
    pygt.format_genomic_axis(ax, "chr2:1,210,000-1,220,000", origin=1_215_000)
    assert "relative to 1,215,000" in ax.get_xlabel()
    fmt = ax.xaxis.get_major_formatter()
    assert fmt(1_215_000) == "0"
    assert fmt(1_220_000) == "+5"
    assert fmt(1_210_000) == "-5"

    # Scalebar helper on stacked figure hides bottom axis across shared siblings
    fig, axes = pygt.figure("chr2:1,210,000-1,220,000", heights=[1, 1])
    pygt.scalebar(axes[0], "chr2:1,210,000-1,220,000", hide_axis=True)
    assert any(line.get_gid() == "pygt-scalebar" for line in axes[0].lines)
    assert any(t.get_gid() == "pygt-scalebar-label" for t in axes[0].texts)
    assert not axes[-1].spines["bottom"].get_visible()
    assert axes[-1].get_xlabel() == ""
    plt.close(fig)


def test_signal_overlay_shares_range(ax):
    region = pygt.example_region()
    pygt.signal(pygt.example_signal("control"), ax, region, name="ctrl")
    low = ax.get_ylim()[1]
    pygt.signal(pygt.example_signal("chec"), ax, region, name="chec")
    assert ax.get_ylim()[1] > low
    pygt.signal(pygt.example_signal("control"), ax, region)
    assert ax.get_ylim()[1] > low  # a smaller third series does not shrink the range
    assert len([t for t in ax.texts if t.get_gid() == "pygt-range"]) == 1
    assert [t.get_text() for t in ax.get_legend().get_texts()] == ["ctrl", "chec"]


def test_signal_after_clear_resets_range(ax):
    region = pygt.example_region()
    pygt.signal(pygt.example_signal("chec"), ax, region)
    ax.clear()
    pygt.signal(pygt.example_signal("control"), ax, region)
    assert ax.get_ylim()[1] < 20


def test_shared_ylim_rescales_and_updates_range_labels():
    region = pygt.example_region()
    fig, axes = pygt.figure(region, heights=[1, 1, 1])
    pygt.signal(pygt.example_signal("chec"), axes[0], region)
    pygt.signal(pygt.example_signal("control"), axes[1], region)
    pygt.signal(pygt.example_signal("control"), axes[2], region, flip=True)
    lo, hi = pygt.shared_ylim(axes)
    assert lo == 0.0 and hi > 50
    assert axes[0].get_ylim() == (lo, hi)
    assert axes[1].get_ylim() == (lo, hi)
    assert axes[2].get_ylim() == (hi, lo)  # flipped orientation preserved
    for a in axes:
        lbl = next(t for t in a.texts if t.get_gid() == "pygt-range")
        assert lbl.get_text() == f"[{lo:.3g} - {hi:.3g}]"
    # symmetric mode + positional args
    s_lo, s_hi = pygt.shared_ylim(axes[0], axes[1], symmetric=True)
    assert s_lo == -s_hi and s_hi == hi
    plt.close(fig)
    with pytest.raises(ValueError):
        pygt.shared_ylim()
