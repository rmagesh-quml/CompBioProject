import gzip

import pytest

from assembler.io import (
    read_fasta,
    read_fastq,
    read_reads,
    read_reference,
    read_sequences,
    write_fasta,
)

FASTQ_TEXT = "@r1 extra\nacgt\n+\nIIII\n@r2\nGGNC\n+r2\nIIII\n"


def test_fasta_roundtrip(tmp_path):
    path = tmp_path / "c.fa"
    seqs = ["ACGT" * 50, "TTGCA"]
    write_fasta(path, seqs, width=60)
    assert [s for _, s in read_fasta(path)] == seqs
    assert path.read_text().splitlines()[0] == ">contig_1 len=200"


def test_fasta_multiline_and_lowercase(tmp_path):
    path = tmp_path / "r.fa"
    path.write_text(">chr1 description\nacgt\nACGT\n\n>chr2\nGGG\n")
    assert read_fasta(path) == [("chr1", "ACGTACGT"), ("chr2", "GGG")]


def test_reference_joins_records_with_n(tmp_path):
    path = tmp_path / "r.fa"
    path.write_text(">a\nACGT\n>b\nGGG\n")
    assert read_reference(path) == "ACGTNGGG"


def test_fastq(tmp_path):
    path = tmp_path / "r.fq"
    path.write_text(FASTQ_TEXT)
    # N is kept; count_kmers skips it later.
    assert read_fastq(path) == [("r1", "ACGT"), ("r2", "GGNC")]


def test_gzip_same_as_plain(tmp_path):
    plain = tmp_path / "r.fq"
    plain.write_text(FASTQ_TEXT)
    gz = tmp_path / "r.fq.gz"
    with gzip.open(gz, "wt") as fh:
        fh.write(FASTQ_TEXT)
    assert read_reads(gz) == read_reads(plain) == ["ACGT", "GGNC"]


def test_format_detection(tmp_path):
    fa, fq = tmp_path / "x.fa", tmp_path / "x.fq"
    fa.write_text("\n>s\nAC\n")  # leading blank line is fine
    fq.write_text(FASTQ_TEXT)
    assert read_sequences(fa) == [("s", "AC")]
    assert len(read_sequences(fq)) == 2


@pytest.mark.parametrize("text", ["hello\n", "ACGT\n>s\nAC\n", "@r1\nACGT\n+\n"])
def test_bad_files_rejected(tmp_path, text):
    path = tmp_path / "bad.txt"
    path.write_text(text)
    with pytest.raises(ValueError):
        read_sequences(path)


def test_empty_reference_rejected(tmp_path):
    path = tmp_path / "empty.fa"
    path.write_text("")
    with pytest.raises(ValueError):
        read_reference(path)