import gzip
import os
import sys

import pytest

main_path = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "scripts"))
sys.path.insert(0, main_path)
from split_fasta import chunk_of_records
from test_nls import run_rule  # noqa: F401 (fixture)

FASTA = ">T1 gene=A\nACGT\nACGT\n>T2\nAC\n>T3\nACGTACGTACGTACGT\n>T4\nACGTAC\n"


def test_chunk_of_records_balances_bases():
    """The chunks are consecutive and get about the same number of bases, not of records."""
    assert chunk_of_records([10, 10, 10, 10], 2) == [0, 0, 1, 1]
    assert chunk_of_records([30, 2, 2, 2, 2, 2], 2) == [0, 1, 1, 1, 1, 1]
    assert chunk_of_records([5, 5], 4) == [0, 2]
    assert chunk_of_records([], 3) == []


@pytest.mark.parametrize("gzipped", [False, True])
def test_split_fasta_keeps_every_record_in_order(run_script, tmp_path, gzipped):
    """Joining the chunks gives the input back, also from a gzipped FASTA."""
    fasta = tmp_path / ("transcripts.fa.gz" if gzipped else "transcripts.fa")
    if gzipped:
        with gzip.open(fasta, "wt") as handle:
            handle.write(FASTA)
    else:
        fasta.write_text(FASTA)
    chunks = [tmp_path / f"chunk_{n}.fa" for n in range(3)]
    result = run_script("split_fasta.py", "--fasta", fasta, "--chunks", *chunks)
    assert result.returncode == 0, result.stderr
    assert "".join(chunk.read_text() for chunk in chunks) == FASTA
    # T3 has half of the bases and starts in the first third, so the second chunk stays empty
    assert [chunk.read_text().count(">") for chunk in chunks] == [3, 0, 1]


def test_split_fasta_fewer_records_than_chunks(run_script, tmp_path):
    """Every chunk file is created, so Snakemake finds all the outputs of the rule."""
    fasta = tmp_path / "transcripts.fa"
    fasta.write_text(">T1\nACGT\n")
    chunks = [tmp_path / f"chunk_{n}.fa" for n in range(3)]
    result = run_script("split_fasta.py", "--fasta", fasta, "--chunks", *chunks)
    assert result.returncode == 0, result.stderr
    assert [chunk.read_text() for chunk in chunks] == [">T1\nACGT\n", "", ""]


def test_run_utrscan_joins_the_chunks_in_order(run_rule, tmp_path):
    """utrscan.txt has the output of every chunk in the order of the transcripts, and an empty chunk adds nothing."""
    output_dir = tmp_path / "data" / "Hsapiens" / "output" / "ensembl"
    (output_dir / "utrscan").mkdir(parents=True)
    for n, text in enumerate(["T1 100 : uORF [5,20] : ATG TGA\n", "", "T2 80 : PAS [60,80] : AATAAA\n"]):
        (output_dir / "utrscan" / f"utrscan_chunk_{n}.txt").write_text(text)
    result = run_rule("run_utrscan", [output_dir / "utrscan.txt"], "utrscan_chunks=3")
    assert result.returncode == 0, result.stdout + result.stderr
    assert (output_dir / "utrscan.txt").read_text() == "T1 100 : uORF [5,20] : ATG TGA\nT2 80 : PAS [60,80] : AATAAA\n"


def test_run_utrscan_chunk_empty(run_rule, tmp_path):
    """An empty chunk gets an empty output without starting UtrScan."""
    chunk_dir = tmp_path / "data" / "Hsapiens" / "output" / "ensembl" / "utrscan"
    chunk_dir.mkdir(parents=True)
    (chunk_dir / "chunk_0.fa").write_text("")
    result = run_rule("run_utrscan_chunk", [chunk_dir / "utrscan_chunk_0.txt"], "utrscan_chunks=1")
    assert result.returncode == 0, result.stdout + result.stderr
    assert (chunk_dir / "utrscan_chunk_0.txt").read_text() == ""
