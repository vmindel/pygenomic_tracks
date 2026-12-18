import gzip

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pytest

import pygenomic_tracks as pygt
from pygenomic_tracks import annotations
from pygenomic_tracks.__main__ import main

GTF = """\
chr1\ttest\ttranscript\t1001\t5000\t.\t+\t.\tgene_id "Myc"; transcript_id "NM_1"; gene_name "Myc";
chr1\ttest\texon\t1001\t1500\t.\t+\t.\tgene_id "Myc"; transcript_id "NM_1"; exon_number "1"; gene_name "Myc";
chr1\ttest\texon\t4001\t5000\t.\t+\t.\tgene_id "Myc"; transcript_id "NM_1"; exon_number "2"; gene_name "Myc";
chr1\ttest\tCDS\t1201\t1500\t.\t+\t0\tgene_id "Myc"; transcript_id "NM_1"; gene_name "Myc";
chr1\ttest\tCDS\t4001\t4600\t.\t+\t0\tgene_id "Myc"; transcript_id "NM_1"; gene_name "Myc";
chr2\ttest\texon\t101\t300\t.\t-\t.\tgene_id "NR_9"; transcript_id "NR_9";
"""


@pytest.fixture
def ucsc(tmp_path, monkeypatch):
    """Fake UCSC served from file:// with only the refGene track for genome 'tg1'."""
    server = tmp_path / "server"
    (server / "tg1").mkdir(parents=True)
    with gzip.open(server / "tg1" / "tg1.refGene.gtf.gz", "wt") as fh:
        fh.write(GTF)
    monkeypatch.setattr(annotations, "UCSC_URL",
                        server.as_uri() + "/{genome}/{genome}.{track}.gtf.gz")
    monkeypatch.setenv("PYGT_CACHE_DIR", str(tmp_path / "cache"))
    annotations._memory.clear()
    return tmp_path


def test_download_falls_back_to_available_track(ucsc):
    table = pygt.download("tg1")
    assert table.name.startswith("tg1.refGene.pd") and table.suffix == ".pkl"
    assert (ucsc / "cache" / "tg1" / "tg1.refGene.gtf.gz").exists()


def test_unknown_genome_lists_tracks_tried(ucsc):
    with pytest.raises(FileNotFoundError, match="ncbiRefSeq"):
        pygt.download("nope1")


def test_annotation_table(ucsc):
    df = pygt.annotation("tg1")
    assert set(df["feature"]) == {"exon", "CDS"}
    assert df["start"].min() == 100  # 0-based
    # transcripts without gene_name fall back to gene_id
    assert df.loc[df["chrom"] == "chr2", "gene_name"].iloc[0] == "NR_9"
    assert pygt.annotation("tg1") is df  # in-memory cache


def test_offline_without_cache(ucsc):
    with pytest.raises(FileNotFoundError, match="python -m pygenomic_tracks download"):
        pygt.annotation("tg1", download_missing=False)


def test_gene_region(ucsc):
    assert pygt.gene_region("tg1", "Myc", flank=500) == pygt.Region("chr1", 500, 5500)
    assert pygt.gene_region("tg1", "MYC").start == 1000  # case-insensitive fallback
    with pytest.raises(KeyError):
        pygt.gene_region("tg1", "Sox2")


def test_genes_accepts_genome_name(ucsc):
    fig, ax = plt.subplots()
    pygt.genes("tg1", ax, pygt.gene_region("tg1", "Myc", flank=1000), track="refGene")
    assert [t.get_text() for t in ax.texts] == ["Myc"]
    plt.close(fig)


def test_corrupt_table_is_rebuilt_and_cached_in_memory(ucsc):
    table = pygt.download("tg1")
    table.write_bytes(b"not a pickle")
    annotations._memory.clear()
    df1 = pygt.annotation("tg1")
    assert len(df1) == 5
    # Rebuilt pickle's new mtime is stored in _memory, so second call returns the same object
    assert pygt.annotation("tg1") is df1


def test_offline_with_raw_gtf_and_readonly_cache(ucsc, monkeypatch):
    table = pygt.download("tg1")
    table.unlink()
    annotations._memory.clear()
    # Even if cache is read-only and download_missing=False, local .gtf.gz still loads
    def fail_write(*args, **kwargs):
        raise PermissionError("read-only cache")
    monkeypatch.setattr(annotations, "_atomic_write", fail_write)
    df = pygt.annotation("tg1", download_missing=False)
    assert len(df) == 5


def test_gene_region_custom_df_and_primary_chrom_preference():
    import pandas as pd

    df = pd.DataFrame({
        "chrom": ["chr6_GL000255v2_alt", "chr6_GL000255v2_alt", "chr6_GL000255v2_alt", "chr6"],
        "start": [100, 200, 300, 1000],
        "end": [150, 250, 350, 2000],
        "gene_name": ["HLA-A"] * 4,
    })
    with pytest.warns(UserWarning, match="chr6"):
        reg = pygt.gene_region(df, "HLA-A")
    assert reg == pygt.Region("chr6", 1000, 2000)


def test_annotation_from_gtf_and_pickle_path(tmp_path):
    p = tmp_path / "x.gtf"
    p.write_text(GTF)
    df = pygt.annotation(p)
    assert len(df) == 5
    pkl = tmp_path / "x.pkl"
    df.to_pickle(pkl)
    assert len(pygt.annotation(pkl)) == 5


def test_cli(ucsc, capsys):
    assert main(["download", "tg1"]) == 0
    assert main(["list"]) == 0
    out = capsys.readouterr().out
    assert "tg1" in out and "refGene" in out
