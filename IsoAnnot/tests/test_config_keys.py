import glob
import os
import re
import sys

import pytest
import yaml

main_path = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "scripts"))
sys.path.insert(0, main_path)

from config_keys import KNOWN_KEYS, check_config_keys, unknown_keys

ISOANNOT_DIR = os.path.dirname(main_path)

# The ways the Snakefiles read a key: config["key"], config.get("key"), "key" in config, and the helper functions
# that take the name of a key. No key switches a layer: skip_layers is the only one, so layer_go=no stops the run
KEY_READS = [r"""config\[["'](\w+)["']\]""", r"""config\.get\(["'](\w+)["']""", r"""["'](\w+)["'] (?:not )?in config\b""",
             r"""(?:is_feature_enabled|_optional_param|config_list|download_file|mirwalk_reference|_uniprot_files)\(["'](\w+)["']"""]


def keys_read_by_the_rules():
    keys = set()
    for snakefile in glob.glob(os.path.join(ISOANNOT_DIR, "config", "generic", "*.smk")):
        with open(snakefile) as handle:
            # Commented lines are rules that are not used any more
            text = "\n".join(line for line in handle if not line.lstrip().startswith("#"))
        for pattern in KEY_READS:
            keys.update(re.findall(pattern, text))
    return keys


def test_every_key_the_rules_read_is_known():
    """A key that a rule reads and the list does not have would stop every run that sets it."""
    assert keys_read_by_the_rules() - KNOWN_KEYS == set()


def test_every_key_of_the_config_files_is_known():
    """The configuration files that come with IsoAnnot only have known keys, so none of them stops a run."""
    config_files = glob.glob(os.path.join(ISOANNOT_DIR, "config", "species", "*.yaml"))
    config_files += glob.glob(os.path.join(ISOANNOT_DIR, "config", "generic", "*.yaml"))
    assert len(config_files) == 7
    for config_file in config_files:
        with open(config_file) as handle:
            assert set(yaml.safe_load(handle)) - KNOWN_KEYS == set(), config_file


def test_unknown_keys_come_with_the_closest_known_key():
    config = {"nls_chunks": 4, "nls_chunk": 4, "skip_layers": "go", "repeatmasker_dfm": "all", "dir_sqanti": "x"}
    assert unknown_keys(config) == [("dir_sqanti", None), ("nls_chunk", "nls_chunks"), ("repeatmasker_dfm", "repeatmasker_dfam")]


@pytest.mark.parametrize("key", ["layer_go", "repeat_masker", "db", "species_name", "prefix", "transcript_versioned"])
def test_keys_of_older_versions_are_unknown(key):
    """The switches and names of v0.9.3 are not kept: they stop the run as any other unknown key."""
    assert [name for name, _ in unknown_keys({key: "no"})] == [key]


def test_known_keys_do_not_stop():
    check_config_keys({"skip_layers": "go", "databases": "ensembl"})


def test_unknown_key_stops_and_is_named():
    """The message names every unknown key, the closest known one and the configuration files of the run."""
    with pytest.raises(SystemExit) as stop:
        check_config_keys({"nls_chunk": 4, "dir_sqanti": "x", "databases": "ensembl"}, ["/abs/config.yaml", "/abs/config.yaml"])
    assert str(stop.value).splitlines() == [
        "ERROR: The configuration has keys that IsoAnnot does not know, so the run is not started:",
        "  dir_sqanti",
        "  nls_chunk (did you mean nls_chunks?)",
        "They come from --config or from a configuration file (/abs/config.yaml). The keys are explained in "
        "docs/Configuration-files.md."]


DOCS_DIR = os.path.join(os.path.dirname(ISOANNOT_DIR), "docs")


def documented_keys():
    """The keys of the table of docs/Configuration-files.md: the names in backticks of the first column of its rows."""
    keys = set()
    with open(os.path.join(DOCS_DIR, "Configuration-files.md")) as handle:
        for line in handle:
            if line.startswith("| `"):
                keys.update(re.findall(r"`(\w+)`", line.split("|")[1]))
    return keys


def test_every_known_key_is_in_the_documentation():
    """The table of the configuration page has every key, and no key that IsoAnnot does not know."""
    assert KNOWN_KEYS - documented_keys() == set()
    assert documented_keys() - KNOWN_KEYS == set()


def test_documentation_has_no_key_of_older_versions():
    """Outside the version history, which lists them, the pages do not use the names that v1.0 changed."""
    old_names = ["gtf_cdna", "fasta_cdna", "custom_annotation", "genome_fasta", "path_output", "shared_dir", "scratch_dir",
                 "ensembl_reference", "refseq_chr_accessions", "uniprot_anchor", "ptm_both_sources", "mirna_regions_to_use",
                 "mirna_db_evidence_score_threshold", "mirwalk_urls", "rna_fasta_mirwalk", "gtf_mirwalk", "transcript_gtf",
                 "genomic_gtf", "protein_gtf", "species_name", "biomart_schema"]
    pages = glob.glob(os.path.join(DOCS_DIR, "*.md")) + [os.path.join(os.path.dirname(ISOANNOT_DIR), "README.md")]
    assert len(pages) > 5
    for page in pages:
        if os.path.basename(page) == "Version-history.md":
            continue
        with open(page) as handle:
            text = handle.read()
        found = [name for name in old_names if re.search(rf"(?<![\w-]){name}\b", text)]
        assert found == [], page
        assert not re.search(r"--database\b|--name\b", text), page
