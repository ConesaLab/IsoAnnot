import re

import pytest

NCBI_TABLE = "#Chromosome\tAccession.version\n1\tNC_000001.11\n22\tNC_000022.11\nMT\tNC_012920.1\n"


def write_genome(path, names):
    path.write_text("".join(f">{name} description\nACGT\n" for name in names))
    return path


def table_rows(path):
    return [line.split("\t") for line in path.read_text().splitlines() if not line.startswith("#")]


@pytest.mark.parametrize("genome_names, expected", [
    (["1", "22", "MT", "GL000195.1"], [["1", "NC_000001.11"], ["22", "NC_000022.11"], ["MT", "NC_012920.1", "M"]]),
    (["chr1", "chr22", "chrM"], [["chr1", "1", "NC_000001.11"], ["chr22", "22", "NC_000022.11"], ["chrM", "MT", "NC_012920.1", "M"]]),
    (["NC_000001.11", "NC_000022.11", "NC_012920.1"], [["NC_000001.11", "1"], ["NC_000022.11", "22"], ["NC_012920.1", "MT", "M"]]),
])
def test_the_genome_decides_the_first_column(run_script, tmp_path, genome_names, expected):
    """NCBI's table on an Ensembl, a UCSC and an NCBI genome: the name of the genome goes first in each row."""
    ncbi = tmp_path / "chr2acc"
    ncbi.write_text(NCBI_TABLE)
    output = tmp_path / "chromosome_names.tsv"
    result = run_script("chromosome_names.py", "--genome", write_genome(tmp_path / "genome.fa", genome_names),
                        "--ncbi_table", ncbi, "--user_table", "--output", output)
    assert result.returncode == 0, result.stderr
    # The scaffold of the genome has no row: with a database the rows are the chromosomes of the tables
    assert table_rows(output) == expected


def test_table_of_the_user_is_joined_with_the_ncbi_one(run_script, tmp_path):
    """A row of the user that shares a name with NCBI's table is the same sequence, so all the names go together."""
    ncbi = tmp_path / "chr2acc"
    ncbi.write_text(NCBI_TABLE)
    user = tmp_path / "names.tsv"
    user.write_text("#genome\tncbi\tmine\nChr01\t1\tgroupA\nChr22\tNC_000022.11\t\nmito\tMT\n")
    output = tmp_path / "chromosome_names.tsv"
    result = run_script("chromosome_names.py", "--genome", write_genome(tmp_path / "genome.fa", ["Chr01", "Chr22", "mito", "scaffold_9"]),
                        "--ncbi_table", ncbi, "--user_table", user, "--all_sequences", "--output", output)
    assert result.returncode == 0, result.stderr
    assert table_rows(output) == [["Chr01", "1", "NC_000001.11", "groupA"], ["Chr22", "22", "NC_000022.11"],
                                  ["mito", "MT", "NC_012920.1", "M"], ["scaffold_9"]]


def test_sequences_of_the_tables_that_the_genome_lacks_are_reported(run_script, tmp_path):
    ncbi = tmp_path / "chr2acc"
    ncbi.write_text(NCBI_TABLE)
    output = tmp_path / "chromosome_names.tsv"
    result = run_script("chromosome_names.py", "--genome", write_genome(tmp_path / "genome.fa", ["1", "22"]),
                        "--ncbi_table", ncbi, "--output", output)
    assert result.returncode == 0, result.stderr
    assert "1 sequences of the tables of chromosome names are not in the genome" in result.stderr
    assert "for example MT." in result.stderr
    assert table_rows(output) == [["1", "NC_000001.11"], ["22", "NC_000022.11"]]


def test_stops_when_no_name_of_the_tables_is_in_the_genome(run_script, tmp_path):
    """The genome names the chromosomes in a way of its own: the run asks for the table instead of going on."""
    ncbi = tmp_path / "chr2acc"
    ncbi.write_text(NCBI_TABLE)
    output = tmp_path / "chromosome_names.tsv"
    result = run_script("chromosome_names.py", "--genome", write_genome(tmp_path / "genome.fa", ["Chr01", "groupB"]),
                        "--ncbi_table", ncbi, "--all_sequences", "--output", output)
    assert result.returncode != 0
    assert "None of the chromosome names of" in result.stderr and "--chromosome_names table.tsv" in result.stderr
    assert not output.exists()


@pytest.mark.parametrize("user_table, message", [
    ("Chr01\t1\nscaffold_1\t1\n", "The name 1 is in two rows of"),
    ("Chr01\tChr02\tx\n", "say that Chr01 and Chr02 are the same sequence"),
    ("Chr01\ta\nchr01\tb\n", "Two rows of the tables of chromosome names are the sequence Chr01"),
])
def test_stops_on_a_table_that_gives_one_name_to_two_sequences(run_script, tmp_path, user_table, message):
    user = tmp_path / "names.tsv"
    user.write_text(user_table)
    output = tmp_path / "chromosome_names.tsv"
    result = run_script("chromosome_names.py", "--genome", write_genome(tmp_path / "genome.fa", ["Chr01", "Chr02"]),
                        "--user_table", user, "--output", output)
    assert result.returncode != 0
    assert message in result.stderr
    assert not output.exists()


def test_refseq_annotation_on_a_genome_with_ncbi_names(run_script, synthetic_dir, tmp_path):
    """
    RefSeq with the genome that NCBI gives next to it: the annotation keeps its NC_ names, because they are the
    ones of the genome. With the plain chr2acc it was moved to 1, away from the genome.
    """
    genome = write_genome(tmp_path / "genome.fa", ["NC_000001.11"])
    table = tmp_path / "chromosome_names.tsv"
    result = run_script("chromosome_names.py", "--genome", genome, "--ncbi_table", synthetic_dir / "chr2acc",
                        "--all_sequences", "--output", table)
    assert result.returncode == 0, result.stderr
    merged = tmp_path / "reference.gtf"
    result = run_script("merge_reference_gtfs.py", "--gtfs", synthetic_dir / "refseq.gtf", synthetic_dir / "ensembl.gtf",
                        "--chr_ref", table, "--output", merged)
    assert result.returncode == 0, result.stderr
    # The Ensembl lines, on 1, are moved to the genome too
    assert {line.split("\t")[0] for line in merged.read_text().splitlines()} == {"NC_000001.11"}
    refseq = [line for line in open(synthetic_dir / "refseq.gtf") if not line.startswith("#")]
    assert merged.read_text().startswith("".join(refseq))


def test_refseq_annotation_on_a_genome_with_chr_names(run_script, synthetic_dir, tmp_path):
    genome = write_genome(tmp_path / "genome.fa", ["chr1"])
    table = tmp_path / "chromosome_names.tsv"
    result = run_script("chromosome_names.py", "--genome", genome, "--ncbi_table", synthetic_dir / "chr2acc",
                        "--all_sequences", "--output", table)
    assert result.returncode == 0, result.stderr
    merged = tmp_path / "reference.gtf"
    result = run_script("merge_reference_gtfs.py", "--gtfs", synthetic_dir / "refseq.gtf", "--chr_ref", table, "--output", merged)
    assert result.returncode == 0, result.stderr
    refseq = [line for line in open(synthetic_dir / "refseq.gtf") if not line.startswith("#")]
    assert merged.read_text() == "".join(re.sub(r"^NC_000001\.11\t", "chr1\t", line) for line in refseq)
