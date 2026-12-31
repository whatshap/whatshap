import pysam
from pytest import mark, raises
from whatshap.bam import (
    SampleBamReader,
    SampleNotFoundError,
    AlignmentFileNotIndexedError,
    UnreadableAlignmentFileError,
)


def test_read():
    sbr = SampleBamReader("tests/data/oneread.bam")
    reads = list(sbr.fetch("ref", "sample"))
    assert len(reads) == 1
    read = reads[0]
    assert read.bam_alignment.opt("RG") == "1"


def test_read_sample_not_found():
    sbr = SampleBamReader("tests/data/oneread.bam")
    with raises(SampleNotFoundError):
        list(sbr.fetch("ref", "non-existing-sample"))


def test_read_cram():
    sbr = SampleBamReader("tests/data/oneread.cram", reference="tests/data/oneread-ref.fasta")
    reads = list(sbr.fetch("ref", "sample"))
    assert len(reads) == 1
    assert reads[0].bam_alignment.opt("RG") == "1"


def test_no_index():
    with raises(AlignmentFileNotIndexedError):
        SampleBamReader("tests/data/not-indexed.bam")


@mark.parametrize("name,mode", [("empty.bam", "wb"), ("empty.cram", "wc")])
def test_file_without_reads(tmp_path, name, mode):
    path = str(tmp_path / name)
    reference = "tests/data/oneread-ref.fasta"
    with (
        pysam.AlignmentFile("tests/data/oneread.bam") as infile,
        pysam.AlignmentFile(path, mode=mode, template=infile, reference_filename=reference),
    ):
        pass
    pysam.index(path)

    sbr = SampleBamReader(path, reference=reference)
    assert list(sbr.fetch("ref", "sample")) == []


def test_cram_missing_reference(monkeypatch):
    # If REF_PATH is not set, htslib tries to retrieve the reference via the internet
    monkeypatch.setenv("REF_PATH", "/does/not/exist")
    with raises(UnreadableAlignmentFileError):
        SampleBamReader("tests/data/oneread.cram")
