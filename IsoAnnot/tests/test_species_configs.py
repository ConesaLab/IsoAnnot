import glob
import os
import sys

import pytest
import yaml

main_path = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "scripts"))
sys.path.insert(0, main_path)

CONFIG_DIR = os.path.join(os.path.dirname(main_path), "config")
REFSEQ_KEYS = ["refseq_proteins", "refseq_cdna", "refseq_gtf", "refseq_chr_accessions"]
SPECIES_IN_BOTH = sorted(set(os.path.basename(os.path.dirname(p)) for p in glob.glob(os.path.join(CONFIG_DIR, "ensembl", "*", "config.yaml")))
                         & set(os.path.basename(os.path.dirname(p)) for p in glob.glob(os.path.join(CONFIG_DIR, "refseq", "*", "config.yaml"))))


def read_config(database, species):
    with open(os.path.join(CONFIG_DIR, database, species, "config.yaml")) as h:
        return yaml.safe_load(h)


def assembly_folder(url):
    """The NCBI assembly folder of a RefSeq URL, e.g. GCF_000002035.6_GRCz11."""
    return next(part for part in url.split("/") if part.startswith("GCF_") and "." in part and not part.endswith(".gz"))


@pytest.mark.parametrize("species", SPECIES_IN_BOTH)
def test_ensembl_and_refseq_configs_use_same_assemblies(species):
    """The genome is always the Ensembl one, so refseq mode must use the RefSeq files of the same assembly as ensembl mode."""
    ensembl, refseq = read_config("ensembl", species), read_config("refseq", species)
    for key in ["ensembl_reference"] + REFSEQ_KEYS:
        assert refseq[key] == ensembl[key], key


def test_drerio_refseq_is_grcz11():
    """config/refseq/drerio used the GRCz12tu RefSeq annotation with the GRCz11 Ensembl genome."""
    config = read_config("refseq", "drerio")
    assert "GRCz11" in os.path.basename(config["ensembl_reference"])
    assert {assembly_folder(config[key]) for key in REFSEQ_KEYS} == {"GCF_000002035.6_GRCz11"}


# config/mytranscripts/custom is the configuration of a run with no database: it has no Ensembl files and no BioMart
ALL_CONFIGS = sorted(config_file for config_file in glob.glob(os.path.join(CONFIG_DIR, "*", "*", "config.yaml"))
                     if os.path.basename(os.path.dirname(config_file)) != "custom")


@pytest.mark.parametrize("config_file", ALL_CONFIGS, ids=lambda p: "/".join(p.split(os.sep)[-3:-1]))
def test_biomart_host_is_the_release_of_the_files(config_file):
    """
    biomart_host names the Ensembl release of the downloaded files (e115.ensembl.org, eg62-plants.ensembl.org),
    so gene names and GO terms are not taken from a newer release than the GTF.
    """
    from save_biomart_tables import release_of_url
    with open(config_file) as h:
        config = yaml.safe_load(h)
    release = release_of_url(config["ensembl_gtf"])
    plants = "/plants/" in config["ensembl_gtf"]
    assert config["biomart_host"] == (f"eg{release}-plants.ensembl.org" if plants else f"e{release}.ensembl.org")
    # The UniProt scripts tell a plant species by the word "plants" in biomart_host
    assert ("plants" in config["biomart_host"]) == plants


def test_custom_config_has_no_database():
    """The shipped configuration of a run with no database gives no Ensembl, RefSeq, BioMart or miRWalk address."""
    config = read_config("mytranscripts", "custom")
    assert not [key for key in config if key.startswith(("ensembl_", "refseq_", "biomart_", "mirwalk", "mirna_", "reactome", "layer_go"))]
    assert config["db"] == "mytranscripts"


# Checked against the lineage NCBI Taxonomy gives for each species (taxonomy IDs 9606, 10090, 7955, 7227 and 3702)
LINEAGES = {"hsapiens": [2759, 33208, 7742, 40674],      # Eukaryota, Metazoa, Vertebrata, Mammalia
            "mmusculus": [2759, 33208, 7742, 40674],
            "drerio": [2759, 33208, 7742],
            "dmelanogaster": [2759, 33208, 6656, 50557],  # Arthropoda, Insecta
            "athaliana": [2759, 33090]}                   # Viridiplantae


@pytest.mark.parametrize("config_file", ALL_CONFIGS, ids=lambda p: "/".join(p.split(os.sep)[-3:-1]))
def test_taxonomy_lineage_of_each_species(config_file):
    """Every shipped species has the UTRsite groups it belongs to, so the motifs of other organisms are left out."""
    with open(config_file) as h:
        config = yaml.safe_load(h)
    assert config["taxonomy_lineage"] == LINEAGES[os.path.basename(os.path.dirname(config_file))]


def test_taxonomy_lineages_cover_the_utrsite_groups():
    """Every group of the UTRsite catalogue is one the lineages were checked for: a new group needs a new check."""
    from layer_utrscan import UTRSITE_FILE, read_utrsite_taxa
    assert set(read_utrsite_taxa(UTRSITE_FILE).values()) == {"2759", "33090", "33208", "6656", "50557", "7742", "40674"}


def test_custom_config_has_no_lineage():
    """The species of a run with no database is not known: the user gives taxonomy_lineage."""
    assert "taxonomy_lineage" not in read_config("mytranscripts", "custom")
