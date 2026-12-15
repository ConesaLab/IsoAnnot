import os
import sys

import pytest

main_path = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "scripts"))
sys.path.insert(0, main_path)

from config_check import CHOICES, FRACTIONS, SWITCHES, USER_FILES, WHOLE_NUMBERS, LAYER_ADDRESSES, config_problems, stop_on_problems
from config_keys import KNOWN_KEYS
from IsoAnnot import UNIPROT_ANCHORS

ENSEMBL = {"ensembl_genome": "https://host/p/genome.fa.gz", "ensembl_gtf": "https://host/p/a.gtf.gz",
           "ensembl_proteins": "https://host/p/pep.fa.gz"}
REFSEQ = {"refseq_gtf": "https://host/p/r.gtf.gz", "refseq_proteins": "https://host/p/r.faa.gz",
          "refseq_chromosome_names": "https://host/p/chr2acc"}


def problems(config, mode="ensembl", databases=("ensembl",), skip_layers=(), install_dir="/install"):
    return config_problems(dict(ENSEMBL, **config), mode, list(databases), list(skip_layers), install_dir)


def test_keys_of_the_check_are_known_keys():
    """The check only looks at keys that exist, and takes the UniProt matches from where the script has them."""
    checked = set(CHOICES) | set(SWITCHES) | set(WHOLE_NUMBERS) | set(FRACTIONS) | set(USER_FILES)
    checked |= {key for keys in LAYER_ADDRESSES.values() for key in keys}
    assert checked - KNOWN_KEYS == set()
    assert CHOICES["uniprot_match"] == tuple(UNIPROT_ANCHORS)


def test_right_configuration_has_no_problem():
    config = {"uniprot_match": "links", "repeatmasker_dfam": "ALL", "nls_cache": False, "utrscan_noncoding": "yes",
              "nls_chunks": 20, "utrscan_chunks": "4", "nls_threshold_import": 0.7, "mirna_min_score": "0.95",
              "nls_java_memory": "512m", "taxonomy_lineage": [2759, 33208], "mirna_regions": ["3UTR", "noncoding"],
              "mirna_mirwalk_sites": {"3UTR": "http://host/3UTR.zip"}, "uniprot_fasta": ["https://host/up.fasta.gz"],
              "reactome_pathways": "https://reactome.org/file.txt", "scratch": None, "biomart_table": ""}
    assert problems(config) == []
    assert problems(dict(config, taxonomy_lineage="2759,33208", mirna_regions="3UTR,noncoding")) == []


@pytest.mark.parametrize("config, message", [
    ({"uniprot_match": "both"}, "uniprot_match is both, and it has to be id_first, links or sequence."),
    ({"repeatmasker_dfam": "uncurated"}, "repeatmasker_dfam is uncurated, and it has to be curated or all."),
    ({"mirna_mirbase_set": "best"}, "mirna_mirbase_set is best, and it has to be high_confidence or all."),
    ({"mirna_site_types": "strong"}, "mirna_site_types is strong, and it has to be canonical, canonical_6mer or all."),
    ({"nls_cache": "maybe"}, "nls_cache is maybe, and it has to be True or False."),
    ({"nls_chunks": 0}, "nls_chunks is 0, and it has to be a whole number from 1."),
    ({"utrscan_chunks": "many"}, "utrscan_chunks is many, and it has to be a whole number from 1."),
    ({"nls_chunks": 2.5}, "nls_chunks is 2.5, and it has to be a whole number from 1."),
    ({"nls_threshold_cnls": 30}, "nls_threshold_cnls is 30, and it has to be a number from 0 to 1."),
    ({"mirna_min_score": "high"}, "mirna_min_score is high, and it has to be a number from 0 to 1."),
    ({"nls_java_memory": "2"}, "nls_java_memory is 2, and it has to be a number and a unit, as Java takes it after -Xmx: 2g, 512m."),
    ({"taxonomy_lineage": "2759,Metazoa"}, "taxonomy_lineage has values that are not NCBI taxonomy IDs, which are numbers: Metazoa."),
    ({"reactome_pathways": False}, "reactome_pathways is False, and it has to be the address of the Reactome file of pathways. "
                                   "To leave the Reactome layer out, use --skip reactome."),
    ({"ensembl_gtf": "/data/annotation.gtf.gz"}, "ensembl_gtf is /data/annotation.gtf.gz, and it has to be a web address (https://..., ftp://...)."),
    ({"pfam_clan_url": "Pfam-A.clans.tsv.gz"}, "pfam_clan_url is Pfam-A.clans.tsv.gz, and it has to be a web address (https://..., ftp://...)."),
    ({"mirna_regions": ["3UTR", "UTR5"]}, "mirna_regions takes 3UTR, 5UTR, CDS and noncoding, and this is not one of them: UTR5."),
    ({"mirna_regions": ["3UTR", "CDS"], "mirna_mirwalk_sites": {"3UTR": "http://host/3UTR.zip"}},
     "mirna_regions has CDS, and mirna_mirwalk_sites has no address of the miRWalk file of that region."),
    ({"genome": __file__}, "genome is for runs without the Ensembl database. This run uses the Ensembl genome of the species "
                           "config (ensembl_genome), so leave genome out, or leave Ensembl out of --databases."),
    ({"biomart_table": "/data/missing.tsv"}, "The biomart_table file does not exist: /data/missing.tsv"),
    ({"annotation": f"{__file__},/data/missing.gff3"}, "The annotation file does not exist: /data/missing.gff3"),
    ({"uniprot_dat": ["https://host/up.dat.gz", "/data/missing.dat"]},
     "The uniprot_dat file /data/missing.dat does not exist. Give a web address, or the full path of a file on disk."),
])
def test_one_problem(config, message):
    assert problems(config) == [message]


def test_values_of_a_layer_left_out_are_not_checked():
    """The addresses and the regions of a layer the run leaves out are not read, so they stop nothing."""
    config = {"pfam_clan_url": "Pfam-A.clans.tsv.gz", "dfam_url": "dfam", "mirna_regions": ["UTR5"], "mirna_refseq_gtf": "x.gtf"}
    assert len(problems(config)) == 4
    assert problems(config, skip_layers=("interproscan", "repeatmasker", "mirna")) == []


def test_refseq_needs_the_table_of_chromosome_names():
    refseq = {key: value for key, value in REFSEQ.items() if key != "refseq_chromosome_names"}
    assert problems(refseq, mode="refseq", databases=("refseq", "ensembl")) == [
        "The configuration has the RefSeq addresses but no refseq_chromosome_names: the address of NCBI's table of the "
        "chromosomes of the assembly (chr2acc), which the RefSeq annotation is read with."]
    assert problems(REFSEQ, mode="refseq", databases=("refseq", "ensembl")) == []
    # The addresses of a database that the run does not use are not checked
    assert problems({"refseq_gtf": "not an address"}) == []


def test_run_with_no_database_needs_genome_and_annotation(tmp_path):
    found = config_problems({}, "mytranscripts", [], [], "/install")
    assert len(found) == 2
    assert found[0].startswith("The run uses no database") and found[1].startswith("The run does not use the Ensembl database")
    genome = tmp_path / "genome.fa"
    genome.write_text(">1\nACGT\n")
    assert config_problems({"genome": str(genome), "annotation": __file__}, "mytranscripts", [], [], "/install") == []
    assert config_problems({"genome": f"{genome}.gz", "annotation": __file__}, "mytranscripts", [], [], "/install") == [
        f"The genome file does not exist: {genome}.gz",
        f"genome has to be a plain FASTA, because SQANTI3 does not read a gzipped genome. Decompress it first: gunzip -k {genome}.gz"]


def test_interproscan_is_checked_in_a_run_that_executes_jobs(tmp_path):
    """check_install comes from the launcher, which does not set it in a dry run."""
    config = {"interproscan_path": "software/interproscan/interproscan.sh"}
    assert problems(config, install_dir=str(tmp_path)) == []
    message = (f"InterProScan is not installed: {tmp_path}/software/interproscan/interproscan.sh does not exist or cannot "
               f"be run. Install it with InterproScan_install.sh, give its place with interproscan_path, or leave the layer "
               f"out with --skip interproscan.")
    assert problems(dict(config, check_install=True), install_dir=str(tmp_path)) == [message]
    assert problems(dict(config, check_install="true"), install_dir=str(tmp_path), skip_layers=("interproscan",)) == []
    script = tmp_path / "software" / "interproscan" / "interproscan.sh"
    script.parent.mkdir(parents=True)
    script.write_text("#!/bin/sh\n")
    assert problems(dict(config, check_install=True), install_dir=str(tmp_path)) == [message]
    script.chmod(0o755)
    assert problems(dict(config, check_install=True), install_dir=str(tmp_path)) == []
    # An absolute path is kept
    assert problems({"interproscan_path": str(script), "check_install": True}, install_dir="/install") == []


def test_one_problem_is_one_line():
    with pytest.raises(SystemExit) as stop:
        stop_on_problems(["nls_chunks is 0, and it has to be a whole number from 1."])
    assert str(stop.value) == "ERROR: nls_chunks is 0, and it has to be a whole number from 1."
    stop_on_problems([])


def test_every_problem_is_in_one_message():
    with pytest.raises(SystemExit) as stop:
        stop_on_problems(problems({"nls_chunks": 0, "uniprot_match": "both", "biomart_table": "/data/missing.tsv"}))
    assert str(stop.value).splitlines() == [
        "ERROR: The configuration of the run has 3 problems, so the run is not started:",
        "  1. uniprot_match is both, and it has to be id_first, links or sequence.",
        "  2. nls_chunks is 0, and it has to be a whole number from 1.",
        "  3. The biomart_table file does not exist: /data/missing.tsv"]
