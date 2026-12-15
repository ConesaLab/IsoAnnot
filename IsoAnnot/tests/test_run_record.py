import gzip
import hashlib
import os
import shutil
import subprocess
import sys

import pytest
import yaml

ISOANNOT_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.join(ISOANNOT_DIR, "scripts"))
# ISOANNOT_SNAKEMAKE, or snakemake on PATH
SNAKEMAKE = os.environ.get("ISOANNOT_SNAKEMAKE") or shutil.which("snakemake")

from run_record import describe_references, isoannot_version, write_run_record


def test_describe_references_gives_date_size_and_checksum(tmp_path):
    genome = tmp_path / "genome.fa.gz"
    genome.write_bytes(b"ACGT\n")
    described = describe_references([("ensembl_genome", "https://host/genome.fa.gz", str(genome))])
    assert len(described) == 1
    entry = described[0]
    assert entry["name"] == "ensembl_genome"
    assert entry["source"] == "https://host/genome.fa.gz"
    assert entry["path"] == str(genome)
    assert entry["size"] == 5
    assert entry["md5"] == hashlib.md5(b"ACGT\n").hexdigest()
    assert len(entry["file_date"]) == 10


def test_describe_references_leaves_out_missing_files(tmp_path):
    """The files of a layer that is off are not downloaded, so they are not listed."""
    assert describe_references([("reactome", "https://host/reactome.txt", str(tmp_path / "reactome.txt")),
                                ("biomart_table", "given by the user", None)]) == []


def test_describe_references_folder_has_no_checksum(tmp_path):
    """A tool is a folder: only its source and its path are recorded."""
    described = describe_references([("repeatmasker", "https://host/RepeatMasker.tar.gz", str(tmp_path))])
    assert described == [{"name": "repeatmasker", "source": "https://host/RepeatMasker.tar.gz", "path": str(tmp_path)}]


def test_write_run_record(tmp_path):
    gtf = tmp_path / "annotation.gtf"
    gtf.write_text("chr1\n")
    record_file = tmp_path / "isoannot_run.yaml"
    write_run_record(str(record_file), ISOANNOT_DIR, {"db": "ensembl", "nls_chunks": 50, "uniprot_dat": ["a", "b"]},
                     [("ensembl_gtf", "https://host/annotation.gtf", str(gtf))], "finished", "isoannot.sh --species hsapiens --databases ensembl")
    assert record_file.read_text().startswith("# Written by IsoAnnot")
    record = yaml.safe_load(record_file.read_text())
    assert list(record) == ["isoannot_version", "status", "written", "command", "install_folder", "settings", "references"]
    assert record["isoannot_version"] == isoannot_version(ISOANNOT_DIR)
    assert record["status"] == "finished"
    assert record["command"] == "isoannot.sh --species hsapiens --databases ensembl"
    assert record["install_folder"] == ISOANNOT_DIR
    assert record["settings"] == {"db": "ensembl", "nls_chunks": 50, "uniprot_dat": ["a", "b"]}
    assert [entry["name"] for entry in record["references"]] == ["ensembl_gtf"]
    assert not os.path.exists(f"{record_file}.tmp")


def test_write_run_record_without_the_launcher(tmp_path):
    record_file = tmp_path / "isoannot_run.yaml"
    write_run_record(str(record_file), ISOANNOT_DIR, {}, [], "running")
    assert yaml.safe_load(record_file.read_text())["command"] == "not started with isoannot.sh"


def run_gunzip_rule(tmp_path, gz_content):
    """Runs the rule that decompresses the Ensembl GTF in tmp_path. Returns the Snakemake result and the record."""
    with open(os.path.join(ISOANNOT_DIR, "config", "species", "hsapiens.yaml")) as handle:
        species_config = yaml.safe_load(handle)
    ensembl_dir = tmp_path / "data" / "Hsapiens" / "config" / "ensembl"
    ensembl_dir.mkdir(parents=True)
    gtf_gz = ensembl_dir / os.path.basename(species_config["ensembl_gtf"])
    gtf_gz.write_bytes(gz_content)
    result = subprocess.run([SNAKEMAKE, "--snakefile", os.path.join(ISOANNOT_DIR, "config", "generic", "Snakefile_ensembl.smk"),
                             "--configfile", os.path.join(ISOANNOT_DIR, "config", "species", "hsapiens.yaml"),
                             "--config", f"outputdir={tmp_path}", "species=hsapiens", "nls_chunks=7",
                             "--directory", str(tmp_path), "--cores", "1", "--nolock", str(gtf_gz)[:-3]],
                            capture_output=True, text=True, env=dict(os.environ, ISOANNOT_COMMAND="isoannot.sh --species hsapiens --databases ensembl"))
    record = yaml.safe_load((tmp_path / "isoannot_run.yaml").read_text())
    return result, record, species_config, gtf_gz


def test_record_of_a_finished_run(tmp_path):
    """The record has the settings after --config, and the references that are in the run folder when it ends."""
    if not SNAKEMAKE or not os.path.isfile(SNAKEMAKE):
        pytest.skip("Snakemake not found (set ISOANNOT_SNAKEMAKE or put snakemake on PATH)")
    result, record, species_config, gtf_gz = run_gunzip_rule(tmp_path, gzip.compress(b"gtf\n"))
    assert result.returncode == 0, result.stdout + result.stderr
    assert record["status"] == "finished"
    assert record["command"] == "isoannot.sh --species hsapiens --databases ensembl"
    assert record["settings"]["nls_chunks"] == 7
    assert record["settings"]["outputdir"] == str(tmp_path)
    assert [(entry["name"], entry["source"], entry["path"]) for entry in record["references"]] == \
        [("ensembl_gtf", species_config["ensembl_gtf"], str(gtf_gz))]
    assert record["references"][0]["md5"] == hashlib.md5(gtf_gz.read_bytes()).hexdigest()


def test_record_of_a_failed_run(tmp_path):
    """A run that fails keeps its record, written when it started, and says that it failed."""
    if not SNAKEMAKE or not os.path.isfile(SNAKEMAKE):
        pytest.skip("Snakemake not found (set ISOANNOT_SNAKEMAKE or put snakemake on PATH)")
    result, record, species_config, gtf_gz = run_gunzip_rule(tmp_path, b"not a gzip file")
    assert result.returncode != 0
    assert record["status"] == "failed"
    assert record["settings"]["nls_chunks"] == 7
