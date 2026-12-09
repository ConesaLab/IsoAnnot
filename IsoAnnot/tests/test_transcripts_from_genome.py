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


def read_fasta(path):
    seqs = {}
    with open(path) as handle:
        for line in handle:
            line = line.rstrip("\n")
            if line.startswith(">"):
                name = line[1:].split()[0]
                seqs[name] = []
            else:
                seqs[name].append(line)
    return {name: "".join(lines) for name, lines in seqs.items()}


def test_refseq_transcripts_are_spliced_from_the_genome(run_script, synthetic_dir, tmp_path):
    """
    The synthetic rna.fna is the spliced exons, so the output must be identical to it, on both strands.
    The GTF has RefSeq chromosome names (NC_000001.11) and the genome Ensembl ones (1).
    """
    output = tmp_path / "refseq_transcripts.fa"
    result = run_script("transcripts_from_genome.py", "--gtf", synthetic_dir / "refseq.gtf",
                        "--genome", synthetic_dir / "genome.fa", "--chr_ref", synthetic_dir / "chr2acc",
                        "--output", output)
    assert result.returncode == 0, result.stderr
    assert read_fasta(output) == read_fasta(synthetic_dir / "refseq_rna.fna")
    assert max(len(line) for line in output.read_text().splitlines()) == 60
    assert not os.path.exists(f"{output}.tmp")


def test_transcripts_off_the_genome_are_left_out(run_script, synthetic_dir, tmp_path):
    """A transcript on a chromosome the genome does not have is skipped with one warning, not written empty."""
    gtf = tmp_path / "refseq.gtf"
    gtf.write_text((synthetic_dir / "refseq.gtf").read_text()
                   + 'NC_000002.12\tBestRefSeq\texon\t1\t100\t.\t+\t.\tgene_id "OTHER"; transcript_id "NM_999999.1";\n')
    output = tmp_path / "refseq_transcripts.fa"
    result = run_script("transcripts_from_genome.py", "--gtf", gtf, "--genome", synthetic_dir / "genome.fa",
                        "--chr_ref", synthetic_dir / "chr2acc", "--output", output)
    assert result.returncode == 0, result.stderr
    assert sorted(read_fasta(output)) == ["NM_900001.1", "NM_900002.1", "NM_900003.2", "NM_900004.1",
                                          "NM_900006.3", "NR_900005.1"]
    assert "1 transcripts are on chromosomes that are not in the genome (NC_000002.12)" in result.stderr


def test_ensembl_transcripts_are_spliced_from_the_genome(run_script, synthetic_dir, tmp_path):
    """
    Without --chr_ref the chromosome names of the GTF are those of the genome. Every transcript of the Ensembl
    GTF gets its sequence, the lncRNA that the real cdna.all.fa leaves out too, with the ID of the GTF (no
    version), which is the ID of the classification. The sequences are those of the synthetic cdna.all.fa.
    """
    output = tmp_path / "ensembl_transcripts.fa"
    result = run_script("transcripts_from_genome.py", "--gtf", synthetic_dir / "ensembl.gtf",
                        "--genome", synthetic_dir / "genome.fa", "--output", output)
    assert result.returncode == 0, result.stderr
    transcripts = read_fasta(output)
    cdna = read_fasta(synthetic_dir / "ensembl_cdna.fa")
    assert transcripts == {name.split(".")[0]: seq for name, seq in cdna.items()}
    assert "ENST00000000005" in transcripts  # the lncRNA
    with open(synthetic_dir / "ensembl_sqanti_classification.txt") as handle:
        classified = [line.split("\t")[0] for line in handle][1:]
    assert sorted(transcripts) == sorted(classified)


def test_no_chr_ref_takes_the_chromosome_names_as_they_are(run_script, synthetic_dir, tmp_path):
    """Without --chr_ref a GTF with other chromosome names stops the run, instead of writing an empty FASTA."""
    output = tmp_path / "refseq_transcripts.fa"
    result = run_script("transcripts_from_genome.py", "--gtf", synthetic_dir / "refseq.gtf",
                        "--genome", synthetic_dir / "genome.fa", "--output", output)
    assert result.returncode == 1
    assert "No transcript of" in result.stderr


def test_prepare_ensembl_transcripts_rule(synthetic_dir, tmp_path):
    """The rule of ensembl mode builds the transcript FASTA from the Ensembl GTF and genome, without chr2acc."""
    if not SNAKEMAKE or not os.path.isfile(SNAKEMAKE):
        pytest.skip("Snakemake not found (set ISOANNOT_SNAKEMAKE or put snakemake on PATH)")
    config_dir = os.path.join(ISOANNOT_DIR, "config", "ensembl", "hsapiens")
    ensembl_dir = tmp_path / "data" / "Hsapiens" / "config" / "ensembl"
    ensembl_dir.mkdir(parents=True)
    for name, source in [("Homo_sapiens.GRCh38.115.chr.gtf.gz", "ensembl.gtf"),
                         ("Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz", "genome.fa")]:
        with gzip.open(ensembl_dir / name, "wt") as handle:
            handle.write((synthetic_dir / source).read_text())
    target = ensembl_dir / "ensembl_transcripts.fa"
    result = subprocess.run([SNAKEMAKE, "--snakefile", os.path.join(config_dir, "Snakefile.smk"),
                             "--configfile", os.path.join(config_dir, "config.yaml"),
                             "--config", "db=ensembl", f"path_output={tmp_path}",
                             "--directory", str(tmp_path), "--cores", "1", "--nolock", str(target)],
                            capture_output=True, text=True)
    assert result.returncode == 0, result.stdout + result.stderr
    assert sorted(read_fasta(target)) == [f"ENST0000000000{n}" for n in range(1, 7)]
    assert not (tmp_path / "data" / "Hsapiens" / "config" / "refseq").exists()
