import glob
import os
import sys

import pytest
import yaml

main_path = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "scripts"))
sys.path.insert(0, main_path)

CONFIG_DIR = os.path.join(os.path.dirname(main_path), "config")
REFSEQ_KEYS = ["refseq_proteins", "refseq_gtf", "refseq_chr_accessions"]


def read_config(species):
    with open(os.path.join(CONFIG_DIR, "species", f"{species}.yaml")) as h:
        return yaml.safe_load(h)


def species_of(config_file):
    return os.path.basename(config_file)[:-len(".yaml")]


ALL_CONFIGS = sorted(glob.glob(os.path.join(CONFIG_DIR, "species", "*.yaml")))


def read_new_species_config():
    """config/generic/new_species.yaml, the defaults of a species without a configuration, which runs with the files of the user."""
    with open(os.path.join(CONFIG_DIR, "generic", "new_species.yaml")) as h:
        return yaml.safe_load(h)


def assembly_folder(url):
    """The NCBI assembly folder of a RefSeq URL, e.g. GCF_000002035.6_GRCz11."""
    return next(part for part in url.split("/") if part.startswith("GCF_") and "." in part and not part.endswith(".gz"))


def test_one_config_file_per_species():
    """
    Each species has one configuration file, read by the three modes. The files of a mode (db) or of a
    database would be read by no run, so the folder only has the species files and the generic folder.
    """
    assert sorted(os.listdir(CONFIG_DIR)) == ["generic", "species"]
    assert sorted(os.listdir(os.path.join(CONFIG_DIR, "species"))) == [
        "athaliana.yaml", "dmelanogaster.yaml", "drerio.yaml", "hsapiens.yaml", "mmusculus.yaml"]
    for config_file in ALL_CONFIGS:
        with open(config_file) as h:
            assert not {"db", "transcript_versioned"} & set(yaml.safe_load(h)), config_file


@pytest.mark.parametrize("config_file", ALL_CONFIGS, ids=species_of)
def test_scientific_name_is_the_only_species_key(config_file):
    """
    --species names the output file and the folders, so the configuration only keeps the scientific name, which
    RepeatMasker and Reactome need: two words, the genus with a capital letter.
    """
    config = read_config(species_of(config_file))
    assert not {"species", "species_name", "prefix"} & set(config)
    genus, species = config["scientific_name"].split()
    assert genus.istitle() and species.islower()
    # The file is named as the species is written in the commands: the first letter of the genus and the species
    assert species_of(config_file) == (genus[0] + species).lower()


def test_only_arabidopsis_keeps_the_version_of_ensembl_ids():
    """The version is part of the TAIR transcript IDs (AT1G01010.1). The Ensembl IDs of the other species are written without it."""
    versioned = [species_of(config_file) for config_file in ALL_CONFIGS
                 if read_config(species_of(config_file)).get("ensembl_transcript_versioned")]
    assert versioned == ["athaliana"]


def test_drerio_refseq_is_grcz11():
    """The zebrafish configuration used the GRCz12tu RefSeq annotation with the GRCz11 Ensembl genome."""
    config = read_config("drerio")
    assert "GRCz11" in os.path.basename(config["ensembl_reference"])
    assert {assembly_folder(config[key]) for key in REFSEQ_KEYS} == {"GCF_000002035.6_GRCz11"}




@pytest.mark.parametrize("config_file", ALL_CONFIGS, ids=species_of)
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
    config = read_new_species_config()
    assert not [key for key in config if key.startswith(("ensembl_", "refseq_", "biomart_", "mirwalk", "mirna_", "reactome", "layer_go"))]
    assert not {"species", "species_name", "prefix", "scientific_name"} & set(config)


# Checked against the lineage NCBI Taxonomy gives for each species (taxonomy IDs 9606, 10090, 7955, 7227 and 3702)
LINEAGES = {"hsapiens": [2759, 33208, 7742, 40674],      # Eukaryota, Metazoa, Vertebrata, Mammalia
            "mmusculus": [2759, 33208, 7742, 40674],
            "drerio": [2759, 33208, 7742],
            "dmelanogaster": [2759, 33208, 6656, 50557],  # Arthropoda, Insecta
            "athaliana": [2759, 33090]}                   # Viridiplantae


@pytest.mark.parametrize("config_file", ALL_CONFIGS, ids=species_of)
def test_taxonomy_lineage_of_each_species(config_file):
    """Every shipped species has the UTRsite groups it belongs to, so the motifs of other organisms are left out."""
    with open(config_file) as h:
        config = yaml.safe_load(h)
    assert config["taxonomy_lineage"] == LINEAGES[species_of(config_file)]


def test_taxonomy_lineages_cover_the_utrsite_groups():
    """Every group of the UTRsite catalogue is one the lineages were checked for: a new group needs a new check."""
    from layer_utrscan import UTRSITE_FILE, read_utrsite_taxa
    assert set(read_utrsite_taxa(UTRSITE_FILE).values()) == {"2759", "33090", "33208", "6656", "50557", "7742", "40674"}


def test_custom_config_has_no_lineage():
    """The species of a run with no database is not known: the user gives taxonomy_lineage."""
    assert "taxonomy_lineage" not in read_new_species_config()
