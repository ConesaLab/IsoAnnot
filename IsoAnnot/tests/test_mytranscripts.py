import gzip
import os
import shutil
import subprocess
import sys

import pytest

main_path = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "scripts"))
sys.path.insert(0, main_path)

ISOANNOT_DIR = os.path.dirname(main_path)
# ISOANNOT_SNAKEMAKE, or snakemake on PATH
SNAKEMAKE = os.environ.get("ISOANNOT_SNAKEMAKE") or shutil.which("snakemake")

from transcript2reference import group_exons_by_transcript, _retrieve_pacbio_info


def exon_line(transcript_id, start, end, strand="+", chrom="1"):
    return f'{chrom}\tPacBio\texon\t{start}\t{end}\t.\t{strand}\t.\ttranscript_id "{transcript_id}"; gene_id "PB.1";\n'


# PB.1.1 has its exons apart in the file, with those of PB.2.1 in between
GTF_LINES = [exon_line("PB.1.1", 101, 200), exon_line("PB.2.1", 1101, 1200, "-"), exon_line("PB.1.1", 301, 400),
             exon_line("PB.2.1", 1301, 1400, "-"), exon_line("PB.1.1", 501, 600)]


def test_group_exons_by_transcript():
    """Every exon of a transcript is found, also when other transcripts' exons are in between, in file order."""
    assert group_exons_by_transcript(GTF_LINES) == {
        "PB.1.1": [GTF_LINES[0], GTF_LINES[2], GTF_LINES[4]],
        "PB.2.1": [GTF_LINES[1], GTF_LINES[3]],
    }


def test_retrieve_pacbio_info():
    """
    CDS and NMD of each isoform, the same as the per-isoform scan of the whole GTF gave.
    PB.1.1: CDS 111-200 in its first exon, stop more than 55 nt before the last junction, so NMD.
    PB.2.1: minus strand, CDS from 1380 down to 1200, across the junction into the last exon, so not NMD.
    """
    orfs = {"PB.1.1\tPB.1.1.p1|30_aa|0.9|complete|11|100": "M" * 29 + "*",
            "PB.2.1\tPB.2.1.p1|27_aa|0.9|complete|21|101": "M" * 26 + "*"}
    assert _retrieve_pacbio_info(GTF_LINES, orfs) == {
        "PB.1.1": {"start": [111], "end": [200], "len": 90, "nmd": "NMD", "chr": "1"},
        "PB.2.1": {"start": [1200, 1301], "end": [1200, 1380], "len": 81, "nmd": "nonNMD", "chr": "1"},
    }


@pytest.mark.parametrize("name", ["isoforms.fna", "isoforms.fas", "isoforms.fna.gz"])
def test_check_chromosomes_fasta_any_name(run_script, tmp_path, name):
    """A FASTA is recognised by its content: .fna or .fas were read as a GTF and stopped the run with a naming error."""
    user_input = tmp_path / name
    opener = gzip.open if name.endswith(".gz") else open
    with opener(user_input, "wt") as h:
        h.write(">PB.1.1\nACGTACGT\n")
    result = run_script("check_chromosomes.py", "--user_input", user_input,
                        "--ref_gtf", tmp_path / "missing.gtf", "--ref_fasta", tmp_path / "missing.fa")
    assert result.returncode == 0, result.stderr
    assert result.stderr == ""


def test_check_chromosomes_gtf_naming_error(run_script, tmp_path):
    """A GTF with chr1 against a genome with 1 still stops with the naming error."""
    (tmp_path / "user.gtf").write_text(exon_line("PB.1.1", 101, 200, chrom="chr1"))
    (tmp_path / "ref.gtf").write_text(exon_line("ENST1", 101, 200))
    (tmp_path / "genome.fa").write_text(">1 dna:chromosome\nACGT\n")
    result = run_script("check_chromosomes.py", "--user_input", tmp_path / "user.gtf",
                        "--ref_gtf", tmp_path / "ref.gtf", "--ref_fasta", tmp_path / "genome.fa")
    assert result.returncode == 1
    assert "Transcriptome IDs: ['chr1'] ... NOT found in Reference FASTA: ['1']" in result.stderr


def test_check_chromosome_consistency_log(tmp_path):
    """The check writes its messages to a log, like the other rules, instead of only to the Snakemake output."""
    if not SNAKEMAKE or not os.path.isfile(SNAKEMAKE):
        pytest.skip("Snakemake not found (set ISOANNOT_SNAKEMAKE or put snakemake on PATH)")
    ref_dir = tmp_path / "data" / "Hsapiens" / "config" / "ensembl"
    ref_dir.mkdir(parents=True)
    (ref_dir / "ref.gtf").write_text(exon_line("ENST1", 101, 200))
    (ref_dir / "genome.fa").write_text(">1\nACGT\n>2\nACGT\n")
    (tmp_path / "data" / "Hsapiens" / "config" / "refseq").mkdir()
    (tmp_path / "data" / "Hsapiens" / "config" / "refseq" / "chr2acc").write_text("#Chromosome\tAccession.version\n1\tNC_000001.11\n")
    user_gtf = tmp_path / "isoforms.gtf"
    user_gtf.write_text(exon_line("PB.1.1", 101, 200, chrom="NC_000001.11") + exon_line("PB.2.1", 101, 200, chrom="chr2")
                        + exon_line("PB.3.1", 101, 200, chrom="SIRV1"))
    config_dir = os.path.join(ISOANNOT_DIR, "config", "mytranscripts", "hsapiens")
    cmd = [SNAKEMAKE, "-p", "--snakefile", os.path.join(config_dir, "Snakefile.smk"),
           "--configfile", os.path.join(config_dir, "config.yaml"),
           "--config", "db=mytranscripts", f"path_output={tmp_path}", f"gtf_cdna={user_gtf}",
           "ensembl_gtf=https://host/p/ref.gtf.gz", "ensembl_reference=https://host/p/genome.fa.gz",
           "--directory", str(tmp_path), "--cores", "1", "--allowed-rules", "check_chromosome_consistency", "chromosome_names",
           "--nolock", "--drop-metadata", str(tmp_path / "data" / "Hsapiens" / "config" / "check_chromosomes.done")]
    result = subprocess.run(cmd, capture_output=True, text=True)
    assert result.returncode == 0, result.stdout + result.stderr
    log = (tmp_path / "logs" / "Hsapiens" / "check_chromosomes.log").read_text()
    assert "WARNING: Only 50.00% of your transcriptome IDs are in the reference GTF." in log
    # The rule also writes the isoforms with the chromosome names of the genome, which is what SQANTI3 gets
    config_dir = tmp_path / "data" / "Hsapiens" / "config"
    assert (config_dir / "isoforms_genome_names.gtf").read_text() == exon_line("PB.1.1", 101, 200) + exon_line("PB.2.1", 101, 200, chrom="2")
    assert (config_dir / "isoforms_not_in_genome.tsv").read_text() == "transcript_id\tsequence\nPB.3.1\tSIRV1\n"
    assert (f"WARNING: 1 of the 3 transcripts of {user_gtf} were left out, because they are on 1 sequences that the genome "
            f"does not have (spike-ins, scaffolds). They are listed in {config_dir}/isoforms_not_in_genome.tsv") in log


@pytest.fixture
def check_chromosomes(run_script, tmp_path):
    """
    Runs check_chromosomes.py as the rule does for a GTF: with the genome, the reference GTF and the two
    outputs. Returns the CompletedProcess, the GTF written and the table of transcripts left out (None when
    they were not written).
    """
    def _run(user_gtf_text, genome_names=("1", "2", "MT"), chr_ref_text=None, filename="user.gtf"):
        user_gtf = tmp_path / filename
        with (gzip.open if filename.endswith(".gz") else open)(user_gtf, "wt") as handle:
            handle.write(user_gtf_text)
        (tmp_path / "ref.gtf").write_text(exon_line("ENST1", 101, 200, chrom=genome_names[0]))
        (tmp_path / "genome.fa").write_text("".join(f">{name} dna:chromosome\nACGT\n" for name in genome_names))
        chr_ref = []
        if chr_ref_text:
            (tmp_path / "chr2acc").write_text(chr_ref_text)
            chr_ref = [tmp_path / "chr2acc"]
        outputs = [tmp_path / "isoforms_genome_names.gtf", tmp_path / "isoforms_not_in_genome.tsv"]
        result = run_script("check_chromosomes.py", "--user_input", user_gtf, "--ref_gtf", tmp_path / "ref.gtf",
                            "--ref_fasta", tmp_path / "genome.fa", "--chr_ref", *chr_ref,
                            "--output_gtf", outputs[0], "--output_left_out", outputs[1])
        return (result, *[output.read_text() if output.exists() else None for output in outputs])
    return _run


@pytest.mark.parametrize("filename", ["user.gtf", "user.gtf.gz"])
def test_check_chromosomes_writes_the_names_of_the_genome(check_chromosomes, tmp_path, filename):
    """
    A GTF built on a UCSC genome with spike-ins, as the WTC11 set: chr1 and chrM become 1 and MT, the NCBI
    name is translated with the table, and the transcripts on a spike-in and on a scaffold of UCSC are left
    out with one warning and listed. The comment and the other columns are kept. A gzipped GTF is read too.
    """
    result, gtf, left_out = check_chromosomes(
        "# made on hg38\n" + exon_line("PB.1.1", 101, 200, chrom="chr1") + exon_line("PB.1.1", 301, 400, chrom="chr1")
        + exon_line("PB.2.1", 101, 200, "-", chrom="chrM") + exon_line("PB.3.1", 101, 200, chrom="NC_000002.12")
        + exon_line("PB.4.1", 101, 200, chrom="SIRV1") + exon_line("PB.4.2", 101, 200, chrom="SIRV1")
        + exon_line("PB.5.1", 101, 200, chrom="chr22_KI270734v1_random") + exon_line("PB.6.1", 101, 200, chrom="2"),
        chr_ref_text="#Chromosome\tAccession.version\n1\tNC_000001.11\n2\tNC_000002.12\n", filename=filename)
    assert result.returncode == 0, result.stderr
    assert gtf == ("# made on hg38\n" + exon_line("PB.1.1", 101, 200) + exon_line("PB.1.1", 301, 400)
                   + exon_line("PB.2.1", 101, 200, "-", chrom="MT") + exon_line("PB.3.1", 101, 200, chrom="2")
                   + exon_line("PB.6.1", 101, 200, chrom="2"))
    assert left_out == "transcript_id\tsequence\nPB.4.1\tSIRV1\nPB.4.2\tSIRV1\nPB.5.1\tchr22_KI270734v1_random\n"
    assert [line for line in result.stderr.splitlines() if "left out" in line] == [
        f"[!] WARNING: 3 of the 7 transcripts of {tmp_path / filename} were left out, because they are on 2 sequences "
        f"that the genome does not have (spike-ins, scaffolds). They are listed in {tmp_path}/isoforms_not_in_genome.tsv"]


def test_check_chromosomes_names_of_the_genome_are_copied(check_chromosomes):
    """A GTF that already has the names of the genome is written as it is, with no warning and an empty table."""
    text = exon_line("PB.1.1", 101, 200) + "\n" + exon_line("PB.2.1", 101, 200, chrom="MT")
    result, gtf, left_out = check_chromosomes(text)
    assert result.returncode == 0, result.stderr
    assert gtf == text
    assert left_out == "transcript_id\tsequence\n"
    assert "left out" not in result.stderr


def test_check_chromosomes_genome_with_chr_names(check_chromosomes):
    """The names go to those of the genome whatever they are: a genome of the user with chr1 and chrM, and no table."""
    result, gtf, left_out = check_chromosomes(exon_line("PB.1.1", 101, 200) + exon_line("PB.2.1", 101, 200, chrom="MT")
                                              + exon_line("PB.3.1", 101, 200, chrom="Chr2"), genome_names=("chr1", "chr2", "chrM"))
    assert result.returncode == 0, result.stderr
    assert gtf == (exon_line("PB.1.1", 101, 200, chrom="chr1") + exon_line("PB.2.1", 101, 200, chrom="chrM")
                   + exon_line("PB.3.1", 101, 200, chrom="chr2"))
    assert left_out == "transcript_id\tsequence\n"


def test_check_chromosomes_stops_when_most_transcripts_are_not_in_the_genome(check_chromosomes, tmp_path):
    """More than half of the transcripts on sequences the genome does not have: the names do not match, so the run stops."""
    half = exon_line("PB.1.1", 101, 200) + exon_line("PB.2.1", 101, 200, chrom="chrI")
    result, gtf, left_out = check_chromosomes(half)
    assert result.returncode == 0, result.stderr
    assert left_out == "transcript_id\tsequence\nPB.2.1\tchrI\n"

    result, gtf, left_out = check_chromosomes(half + exon_line("PB.3.1", 101, 200, chrom="chrII"))
    assert result.returncode == 1
    assert (f"CHROMOSOME CONSISTENCY ERROR: 2 of the 3 transcripts of {tmp_path}/user.gtf are on sequences that are not in "
            f"the genome {tmp_path}/genome.fa: chrI, chrII ... The genome has: 1, 2, MT ...") in result.stderr
    assert (gtf, left_out) == (None, None)
