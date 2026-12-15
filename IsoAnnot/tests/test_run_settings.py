import os
import sys

import pytest

main_path = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "scripts"))
sys.path.insert(0, main_path)

import gzip

from run_settings import SKIPPABLE_LAYERS, STRUCTURAL_LAYERS, asked_databases, isoforms_format, databases_in_config, run_databases, run_mode, skipped_layers

ENSEMBL = {"ensembl_genome": "g.fa.gz", "ensembl_gtf": "a.gtf.gz", "ensembl_proteins": "p.fa.gz"}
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
     "ensembl_genome, ensembl_gtf, ensembl_proteins. Only a run with isoforms (--isoforms) runs without a database."),
    ({**BOTH, "databases": "refseq,ensembl"}, "ensembl",
     "ERROR: This run annotates the transcripts of ensembl, so ensembl has to be the first database of --databases."),
])
def test_run_databases_stop(config, mode, message):
    assert stop_message(run_databases, config, mode) == message


@pytest.mark.parametrize("config, mode", [
    ({"isoforms": "/abs/iso.gtf"}, "mytranscripts"), ({"isoforms": "/abs/iso.fa", "databases": "ensembl"}, "mytranscripts"),
    ({"databases": "ensembl,refseq"}, "ensembl"), ({"databases": "refseq,ensembl"}, "refseq"),
    ({"databases": ["refseq"]}, "refseq"),
])
def test_run_mode(config, mode):
    """Isoforms are what is annotated when the run has them. Without them, the first database is annotated."""
    assert run_mode(config) == mode


@pytest.mark.parametrize("config", [{}, {"databases": "none"}, {"isoforms": "", "databases": ""}])
def test_run_without_isoforms_names_its_database(config):
    """A run without isoforms does not choose a database by itself: annotating a reference takes days."""
    assert stop_message(run_mode, config).startswith(
        "ERROR: The run has no isoforms, so it annotates the transcripts of a database, and it has to say which one: "
        "--databases ensembl")


@pytest.mark.parametrize("value, expected", [
    (None, []),
    ("", []),
    ("go", ["go"]),
    ("go,reactome", ["go", "reactome"]),
    (" GO , Reactome,go ", ["go", "reactome"]),
    (["nls", "mirna"], ["nls", "mirna"]),
])
def test_skipped_layers(value, expected):
    """skip_layers is a list or names separated by commas; capitals, spaces and a layer given twice do not matter."""
    assert skipped_layers({} if value is None else {"skip_layers": value}) == expected


def test_every_layer_can_be_skipped_but_the_structure():
    assert skipped_layers({"skip_layers": ",".join(SKIPPABLE_LAYERS)}) == list(SKIPPABLE_LAYERS)
    assert not set(SKIPPABLE_LAYERS) & set(STRUCTURAL_LAYERS)


@pytest.mark.parametrize("value, message", [
    ("nmd", "ERROR: --skip cannot leave out nmd: the exons, junctions, nmd layers describe the structure of the isoforms "
            "and are always written. The layers it can leave out are: go, reactome, interproscan, uniprot, nls, utrscan, "
            "repeatmasker, mirna."),
    ("go,layer_nls", "ERROR: --skip takes the layers go, reactome, interproscan, uniprot, nls, utrscan, repeatmasker, mirna, "
                     "and this is not one of them: layer_nls."),
])
def test_wrong_skipped_layers_stop(value, message):
    with pytest.raises(SystemExit) as stop:
        skipped_layers({"skip_layers": value})
    assert str(stop.value) == message


GTF_LINE = '1\tPacBio\texon\t101\t200\t.\t+\t.\ttranscript_id "PB.1.1"; gene_id "PB.1";\n'


@pytest.mark.parametrize("filename, text, expected", [
    ("isoforms.gtf", GTF_LINE, "gtf"),
    ("isoforms.gtf.gz", GTF_LINE, "gtf"),
    ("isoforms.txt", "# a comment\n\n" + GTF_LINE, "gtf"),
    ("isoforms.fasta", ">PB.1.1\nACGT\n", "fasta"),
    ("isoforms.gtf", "\n>PB.1.1\nACGT\n", "fasta"),
])
def test_isoforms_format(tmp_path, filename, text, expected):
    """The first line that is not empty and not a comment says what the file is. A GTF can be gzipped."""
    isoforms = tmp_path / filename
    with (gzip.open if filename.endswith(".gz") else open)(isoforms, "wt") as handle:
        handle.write(text)
    assert isoforms_format({"isoforms": str(isoforms)}) == expected


@pytest.mark.parametrize("filename, text, message", [
    ("isoforms.fastq", "@PB.1.1\nACGT\n+\nIIII\n", "looks like a FASTQ (starts with '@')"),
    ("isoforms.fasta.gz", ">PB.1.1\nACGT\n", "is a gzipped FASTA, and SQANTI3 does not read a gzipped one. Decompress it first: gunzip -k "),
    ("isoforms.bed", "1\t100\t200\tPB.1.1\n", "is not a GTF and not a FASTA"),
    ("isoforms.gtf", "", "is not a GTF and not a FASTA"),
    ("isoforms.gtf.gz", None, "ERROR: Could not read the isoforms file"),
    (None, None, "ERROR: A run that annotates your isoforms needs them: --isoforms isoforms.gtf"),
])
def test_isoforms_format_stops(tmp_path, filename, text, message):
    config = {}
    if filename:
        isoforms = tmp_path / filename
        config["isoforms"] = str(isoforms)
        if text is not None:
            with (gzip.open if filename.endswith(".gz") else open)(isoforms, "wt") as handle:
                handle.write(text)
    with pytest.raises(SystemExit) as stop:
        isoforms_format(config)
    assert message in str(stop.value)
