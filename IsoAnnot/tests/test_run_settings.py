import os
import sys

import pytest

main_path = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "scripts"))
sys.path.insert(0, main_path)

from run_settings import asked_databases, databases_in_config, run_databases, run_mode

ENSEMBL = {"ensembl_reference": "g.fa.gz", "ensembl_gtf": "a.gtf.gz", "ensembl_proteins": "p.fa.gz"}
REFSEQ = {"refseq_gtf": "r.gtf.gz", "refseq_proteins": "r.faa.gz"}
BOTH = {**ENSEMBL, **REFSEQ}


def stop_message(function, *args):
    with pytest.raises(SystemExit) as stop:
        function(*args)
    return str(stop.value)


@pytest.mark.parametrize("value, expected", [
    (None, None), ("", None), ("ensembl", ["ensembl"]), ("refseq,ensembl", ["refseq", "ensembl"]),
    ("Ensembl, RefSeq", ["ensembl", "refseq"]), (["refseq", "ensembl"], ["refseq", "ensembl"]), ("none", []),
    (["none"], []),
])
def test_asked_databases(value, expected):
    """--databases is a list or names separated by commas, in the order given. none is a run without databases."""
    assert asked_databases({"databases": value}) == expected


@pytest.mark.parametrize("value, message", [
    ("ensmbl", "ERROR: --databases takes ensembl, refseq or none, and this is not one of them: ensmbl."),
    ("ensembl,none", "ERROR: --databases takes ensembl, refseq or none, and this is not one of them: none. "
                     "none cannot be given with a database."),
    ("ensembl,ensembl", "ERROR: --databases names a database twice: ensembl."),
])
def test_wrong_databases_stop(value, message):
    assert stop_message(asked_databases, {"databases": value}) == message


def test_databases_in_config():
    """The databases whose addresses are in the configuration, Ensembl first. An address without a value does not count."""
    assert databases_in_config(BOTH) == ["ensembl", "refseq"]
    assert databases_in_config(REFSEQ) == ["refseq"]
    assert databases_in_config({**BOTH, "refseq_gtf": "", "refseq_proteins": None}) == ["ensembl"]
    assert databases_in_config({}) == []
    assert stop_message(databases_in_config, {**ENSEMBL, "refseq_proteins": "r.faa.gz"}) == (
        "ERROR: The configuration has refseq_proteins but not refseq_gtf. Give all the refseq addresses of the species, "
        "or none of them.")


@pytest.mark.parametrize("config, mode, expected", [
    # Without --databases: the databases of the configuration, the one of the mode first
    (BOTH, "mytranscripts", ["ensembl", "refseq"]), (BOTH, "ensembl", ["ensembl", "refseq"]),
    (BOTH, "refseq", ["refseq", "ensembl"]), (REFSEQ, "mytranscripts", ["refseq"]), ({}, "mytranscripts", []),
    # With --databases: the ones named, in their order
    ({**BOTH, "databases": "refseq,ensembl"}, "mytranscripts", ["refseq", "ensembl"]),
    ({**BOTH, "databases": "ensembl"}, "mytranscripts", ["ensembl"]),
    ({**BOTH, "databases": "ensembl"}, "ensembl", ["ensembl"]),
    ({**BOTH, "databases": "none"}, "mytranscripts", []),
])
def test_run_databases(config, mode, expected):
    assert run_databases(config, mode) == expected


@pytest.mark.parametrize("config, mode, message", [
    ({**ENSEMBL, "databases": "ensembl,refseq"}, "mytranscripts",
     "ERROR: The run asks for the refseq database (--databases), and the configuration of the species does not have "
     "its addresses: refseq_gtf, refseq_proteins."),
    (REFSEQ, "ensembl",
     "ERROR: This run annotates the transcripts of ensembl, and the configuration of the species has no "
     "ensembl_reference, ensembl_gtf, ensembl_proteins. Only a run with isoforms (--isoforms) runs without a database."),
    ({**BOTH, "databases": "refseq,ensembl"}, "ensembl",
     "ERROR: This run annotates the transcripts of ensembl, so ensembl has to be the first database of --databases."),
])
def test_run_databases_stop(config, mode, message):
    assert stop_message(run_databases, config, mode) == message


@pytest.mark.parametrize("config, mode", [
    ({"gtf_cdna": "/abs/iso.gtf"}, "mytranscripts"), ({"fasta_cdna": "/abs/iso.fa", "databases": "ensembl"}, "mytranscripts"),
    ({"databases": "ensembl,refseq"}, "ensembl"), ({"databases": "refseq,ensembl"}, "refseq"),
    ({"databases": ["refseq"]}, "refseq"),
])
def test_run_mode(config, mode):
    """Isoforms are what is annotated when the run has them. Without them, the first database is annotated."""
    assert run_mode(config) == mode


@pytest.mark.parametrize("config", [{}, {"databases": "none"}, {"gtf_cdna": "", "databases": ""}])
def test_run_without_isoforms_names_its_database(config):
    """A run without isoforms does not choose a database by itself: annotating a reference takes days."""
    assert stop_message(run_mode, config).startswith(
        "ERROR: The run has no isoforms, so it annotates the transcripts of a database, and it has to say which one: "
        "--databases ensembl")
