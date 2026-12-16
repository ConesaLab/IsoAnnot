import os
import re
import shutil
import subprocess
import sys

import pytest

main_path = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "scripts"))
sys.path.insert(0, main_path)

from IsoAnnot import UNIPROT_ANCHOR_DEFAULT

ISOANNOT_DIR = os.path.dirname(main_path)
# ISOANNOT_SNAKEMAKE, or snakemake on PATH
SNAKEMAKE = os.environ.get("ISOANNOT_SNAKEMAKE") or shutil.which("snakemake")


PHOSPHOSITE_TABLES = ["Acetylation_site_dataset", "Methylation_site_dataset", "O-GalNAc_site_dataset", "O-GlcNAc_site_dataset",
                      "Phosphorylation_site_dataset", "Sumoylation_site_dataset", "Ubiquitination_site_dataset"]


@pytest.fixture
def dry_run(tmp_path):
    """
    Runs snakemake -n with the arguments isoannot.sh builds, for the hsapiens config of a database.
    --use-conda is left out because a dry run does not need the environments. The output folder is a
    fresh tmp_path. Returns the CompletedProcess, with the planned commands (-p) in stdout.
    """
    if not SNAKEMAKE or not os.path.isfile(SNAKEMAKE):
        pytest.skip("Snakemake not found (set ISOANNOT_SNAKEMAKE or put snakemake on PATH)")

    def _run(database, *config, snakefile=None, configfile=None, species="hsapiens", phosphosite=True):
        # As isoannot.sh does: the configuration of the species, then the file of the user, which changes or adds
        # values. A test that gives its own snakefile gives the whole configuration, to take a key out of it
        # A species without a configuration starts from the defaults of a new species
        species_config = os.path.join(ISOANNOT_DIR, "config", "species", f"{species}.yaml")
        if not os.path.isfile(species_config):
            species_config = os.path.join(ISOANNOT_DIR, "config", "generic", "new_species.yaml")
        species_config = [] if snakefile and configfile else [species_config]
        # The PhosphoSitePlus tables are the user's to download: the run gets a folder with the seven, as a user
        # who has them, unless the test is about them
        if phosphosite and not any(str(item).startswith("uniprot_phosphosite_dir=") for item in config):
            tables = tmp_path / "phosphosite_tables"
            tables.mkdir(exist_ok=True)
            for table in PHOSPHOSITE_TABLES:
                (tables / table).write_text("")
            config = (*config, f"uniprot_phosphosite_dir={tables}")
        cmd = [SNAKEMAKE, "-n", "-p",
               "--snakefile", snakefile or os.path.join(ISOANNOT_DIR, "config", "generic", f"Snakefile_{database}.smk"),
               "--configfile", *species_config, *([configfile] if configfile else []),
               "--config", f"outputdir={tmp_path}", f"species={species}", *config,
               "--directory", str(tmp_path), "--cores", "8", "all",
               "--rerun-incomplete", "--nolock", "--resources", "n_downloads=1"]
        return subprocess.run(cmd, capture_output=True, text=True)
    return _run


def job_counts(output):
    """Rule name -> number of jobs, from the first "Job stats" table of a dry run."""
    lines = output.splitlines()
    start = lines.index("Job stats:") + 3
    counts = {}
    for line in lines[start:]:
        if not line.strip():
            break
        rule, count = line.split()
        counts[rule] = int(count)
    return counts


@pytest.mark.parametrize("database", ["ensembl", "refseq"])
def test_dry_run_reference_modes(dry_run, database):
    """Reference modes build the classification with referenceSQANTI and reach the final GFF3."""
    result = dry_run(database)
    assert result.returncode == 0, result.stdout + result.stderr
    jobs = job_counts(result.stdout)
    assert jobs["run_refsqanti"] == 1
    assert jobs["tappas_annotation"] == 1
    assert jobs["renameFeatures"] == 1
    assert "run_sqanti" not in jobs
    assert "transcript_to_reference" not in jobs
    assert jobs[f"prepare_{database}_gtf"] == 1


@pytest.mark.parametrize("database", ["ensembl", "refseq"])
def test_dry_run_plain_urls(dry_run, tmp_path, database):
    """URLs without .gz are downloaded and used as they are, instead of crashing at parse time."""
    result = dry_run(database,
                     "ensembl_proteins=https://host/p/Homo_sapiens.GRCh38.pep.all.fa",
                     "ensembl_gtf=https://host/p/Homo_sapiens.GRCh38.115.chr.gtf",
                     "refseq_proteins=https://host/p/GCF_1_protein.faa",
                     "refseq_gtf=https://host/p/GCF_1_genomic.gtf")
    assert result.returncode == 0, result.stdout + result.stderr
    jobs = job_counts(result.stdout)
    assert "prepare_ensembl_gtf" not in jobs
    assert jobs["get_ensembl_gtf"] == 1
    assert jobs["get_ensembl_proteins"] == 1
    assert jobs["prepare_refseq_gtf"] == 1
    planned = " ".join(result.stdout.split())
    ensembl_dir = tmp_path / "data" / "Hsapiens" / "config" / "ensembl"
    refseq_dir = tmp_path / "data" / "Hsapiens" / "config" / "refseq"
    assert f"TMP=$(mktemp -d {ensembl_dir}/Homo_sapiens.GRCh38.pep.all.fa.XXXXXX)" in planned
    assert f'mv "$TMP.fa" {ensembl_dir}/ensembl_proteins.fa mv "$TMP"/* {ensembl_dir}/Homo_sapiens.GRCh38.pep.all.fa' in planned
    assert f"zcat -f {refseq_dir}/GCF_1_genomic.gtf | grep -v -F 'partial=true' | awk " in planned


def test_dry_run_plain_uniprot_urls(dry_run, tmp_path, synthetic_dir):
    """UniProt URLs without .gz are passed to the scripts, instead of being dropped by a .dat.gz/.fasta.gz filter."""
    configfile = tmp_path / "plain_uniprot.yaml"
    configfile.write_text("uniprot_fasta:\n  - https://host/p/UP1_9606.fasta\n"
                          "uniprot_dat:\n  - https://host/p/UP1_9606.dat\n")
    # mytranscripts, because parse_protein_databases only runs in that mode
    result = dry_run("mytranscripts", f"isoforms={synthetic_dir / 'ensembl_cdna.fa'}", configfile=str(configfile))
    assert result.returncode == 0, result.stdout + result.stderr
    uniprot_dir = tmp_path / "data" / "Hsapiens" / "config" / "uniprot"
    assert f"--uniprot_files {uniprot_dir}/UP1_9606.dat --output " in planned_command(result.stdout, "uniprot_parse.py")
    assert f"--uniprot_fasta {uniprot_dir}/UP1_9606.fasta --ensembl_fasta " in planned_command(result.stdout, "parse_protein_databases.py")
    assert f"--uniprot_fasta {uniprot_dir}/UP1_9606.fasta --refseq_fasta " in planned_command(result.stdout, "uniprotPhosphosite_genomicCoordinates.py")


def uniprot_files_on_disk(folder):
    """A UniProt proteome on disk, gzipped and plain as the downloads can be. The dry run only needs the files to exist."""
    files = [folder / "my_proteome.fasta.gz", folder / "my_proteome.dat"]
    for uniprot_file in files:
        uniprot_file.write_text("")
    return files


@pytest.mark.parametrize("database", ["ensembl", "mytranscripts"])
def test_dry_run_uniprot_files_from_disk(dry_run, tmp_path, synthetic_dir, database):
    """
    uniprot_fasta and uniprot_dat take the path of a file as well as an address: the file is read where it
    is, gzipped or not, and nothing is downloaded from UniProt.
    """
    fasta, dat = uniprot_files_on_disk(tmp_path)
    config = [f"isoforms={synthetic_dir / 'ensembl_cdna.fa'}"] if database == "mytranscripts" else []
    # One file can be given without the list, after --config
    result = dry_run(database, *config, f"uniprot_fasta={fasta}", f"uniprot_dat={dat}")
    assert result.returncode == 0, result.stdout + result.stderr
    jobs = job_counts(result.stdout)
    assert "get_uniprot_data" not in jobs
    assert jobs["prepare_uniprot_data"] == 1 and jobs["layer_uniprot"] == 1
    assert f"--uniprot_files {dat} --output " in planned_command(result.stdout, "uniprot_parse.py")
    assert f"--uniprot_fasta {fasta} --refseq_fasta " in planned_command(result.stdout, "uniprotPhosphosite_genomicCoordinates.py")
    if database == "mytranscripts":
        assert f"--uniprot_fasta {fasta} --ensembl_fasta " in planned_command(result.stdout, "parse_protein_databases.py")


def test_dry_run_uniprot_files_from_disk_and_addresses(dry_run, tmp_path):
    """A list can mix addresses and files: the addresses are downloaded as before, and the files are used where they are."""
    fasta, dat = uniprot_files_on_disk(tmp_path)
    configfile = tmp_path / "mixed_uniprot.yaml"
    configfile.write_text(f"uniprot_fasta:\n  - https://host/p/UP1_9606.fasta.gz\n  - {fasta}\n"
                          f"uniprot_dat:\n  - {dat}\n  - https://host/p/UP1_9606.dat.gz\n")
    result = dry_run("ensembl", configfile=str(configfile))
    assert result.returncode == 0, result.stdout + result.stderr
    assert job_counts(result.stdout)["get_uniprot_data"] == 1
    uniprot_dir = tmp_path / "data" / "Hsapiens" / "config" / "uniprot"
    download = next(job for rule, job in planned_jobs(result.stdout) if rule == "get_uniprot_data")
    assert re.search(rf"output: {uniprot_dir}/UP1_9606.dat.gz, {uniprot_dir}/UP1_9606.fasta.gz\n", download)
    assert str(tmp_path / "my_proteome") not in download
    assert f"--uniprot_files {dat} {uniprot_dir}/UP1_9606.dat.gz --output " in planned_command(result.stdout, "uniprot_parse.py")
    assert (f"--uniprot_fasta {uniprot_dir}/UP1_9606.fasta.gz {fasta} --refseq_fasta "
            in planned_command(result.stdout, "uniprotPhosphosite_genomicCoordinates.py"))


def test_dry_run_uniprot_file_that_does_not_exist(dry_run, tmp_path):
    result = dry_run("ensembl", f"uniprot_dat={tmp_path}/typo.dat.gz")
    assert result.returncode != 0
    assert (f"ERROR: The uniprot_dat file {tmp_path}/typo.dat.gz does not exist. Give a web address, or the full path of "
            f"a file on disk.") in " ".join((result.stdout + result.stderr).split())


@pytest.mark.parametrize("config, anchor", [([], UNIPROT_ANCHOR_DEFAULT), (["uniprot_match=links"], "links"), (["uniprot_match=sequence"], "sequence")])
def test_dry_run_uniprot_anchor(dry_run, tmp_path, config, anchor):
    """
    uniprot_match reaches the script, and the default matches the proteins in tiers. Only then the proteins
    without a match get features by position: with links, the command of the second script is the one of v0.9.3.
    """
    result = dry_run("ensembl", *config)
    assert result.returncode == 0, result.stdout + result.stderr
    match_table = f"{tmp_path}/data/Hsapiens/config/uniprot/uniprot_protein_match.tsv"
    assert f" --anchor {anchor} --output_match {match_table} &> " in planned_command(result.stdout, "uniprotPhosphosite_genomicCoordinates.py")
    by_position = f" --protein_match {match_table} " in planned_command(result.stdout, "uniprotPhosphosite_annotation.py")
    assert by_position == (anchor == UNIPROT_ANCHOR_DEFAULT)


@pytest.mark.parametrize("value", ["both", "tiered"])
def test_dry_run_stops_with_a_match_that_is_not_one(dry_run, value):
    """uniprot_match takes three values. The names of the development versions (both, tiered) are not among them."""
    result = dry_run("ensembl", f"uniprot_match={value}")
    assert result.returncode != 0
    output = " ".join((result.stdout + result.stderr).split())
    assert f"ERROR: uniprot_match is {value}, and it has to be {UNIPROT_ANCHOR_DEFAULT}, links or sequence." in output


def planned_command(output, script):
    """The planned shell command (-p) that runs scripts/<script>, as one line."""
    blocks = output.split("\n\n")
    return next(" ".join(block.split()) for block in blocks if f"scripts/{script}" in block)


@pytest.mark.parametrize("database", ["ensembl", "refseq"])
def test_dry_run_reference_protein_ids(dry_run, database, tmp_path):
    """Reference modes give t2goAnnotationFile.py the same-sequence protein IDs (GitHub #10)."""
    result = dry_run(database)
    assert result.returncode == 0, result.stdout + result.stderr
    jobs = job_counts(result.stdout)
    assert jobs["reference_protein_assoc"] == 1
    assert jobs["parse_protein_databases"] == 1
    assoc = tmp_path / "data" / "Hsapiens" / "output" / database / "reference_protein_assoc_data.txt"
    assert f"--protein_association {assoc}" in planned_command(result.stdout, "t2goAnnotationFile.py")
    assert f"--database {database} --output {assoc}" in planned_command(result.stdout, "reference_protein_assoc.py")


def test_dry_run_tappas_annotation_keeps_line_order(dry_run, tmp_path):
    """
    The GFF3 keeps the order written by t2goAnnotationFile.py. sort -V -k1,1 -k4,4n moved GO, gene and
    protein lines before the transcript line. tappAS needs the transcript line first in each block.
    """
    result = dry_run("ensembl")
    assert result.returncode == 0, result.stdout + result.stderr
    command = planned_command(result.stdout, "t2goAnnotationFile.py")
    gff3 = tmp_path / "data" / "Hsapiens" / "output" / "ensembl" / "annotation_without_postype.gff3"
    assert command.endswith(f"mv {gff3}.tmp {gff3}")
    assert "sort" not in command


def test_dry_run_mytranscripts_fasta(dry_run, synthetic_dir, tmp_path):
    """mytranscripts with a FASTA input runs SQANTI3 with a GMAP index and transcript2reference."""
    cdna = synthetic_dir / "ensembl_cdna.fa"
    result = dry_run("mytranscripts", f"isoforms={cdna}")
    assert result.returncode == 0, result.stdout + result.stderr
    jobs = job_counts(result.stdout)
    assert jobs["run_sqanti"] == 1
    assert jobs["run_gmap_index"] == 1
    assert jobs["transcript_to_reference"] == 1
    assert jobs["tappas_annotation"] == 1
    assert "run_refsqanti" not in jobs
    assert f"--isoforms {cdna}" in result.stdout
    # Protein IDs come from transcript2reference.py, not reference_protein_assoc
    assert "reference_protein_assoc" not in jobs
    assoc = tmp_path / "data" / "Hsapiens" / "output" / "mytranscripts" / "protein_assoc_data.txt"
    assert f"--protein_association {assoc}" in planned_command(result.stdout, "t2goAnnotationFile.py")


# The jobs that only a layer needs: none of them is planned when the layer is left out
LAYER_JOBS = {
    "go": ["layer_go"],
    "reactome": ["layer_reactome", "get_reactome"],
    "interproscan": ["layer_interproscan", "run_interproscan", "get_pfam_clan", "get_pfam_clan_desc"],
    # The UniProt proteome is still downloaded without the layer: it gives the protein IDs of the GFF3
    "uniprot": ["layer_uniprot", "get_genomic_coordinates", "get_uniprot_phosphosite_annotation"],
    "nls": ["layer_nls", "run_nucimport", "nls_cache_lookup", "nls_cache_store"],
    "utrscan": ["layer_utrscan", "run_utrscan"],
    "repeatmasker": ["layer_repeatmasker", "run_repeatmasker", "get_dfam", "install_repeatmasker"],
    "mirna": ["layer_mirna_bs", "get_mirwalk"],
}


@pytest.mark.parametrize("database", ["ensembl", "refseq", "mytranscripts"])
def test_dry_run_every_layer_by_default(dry_run, synthetic_dir, database):
    """Without --skip a run of a species with a configuration makes every layer, and warns about none."""
    config = [f"isoforms={synthetic_dir / 'ensembl.gtf'}"] if database == "mytranscripts" else []
    result = dry_run(database, *config)
    assert result.returncode == 0, result.stdout + result.stderr
    jobs = job_counts(result.stdout)
    for layer, rules in LAYER_JOBS.items():
        for rule in rules:
            assert rule in jobs, f"{layer}: {rule}"
    assert jobs["layer_exons"] == 1 and jobs["layer_junctions"] == 1 and jobs["layer_nmd"] == 1
    assert [line for line in result.stderr.splitlines() if line.startswith("WARNING")] == []


@pytest.mark.parametrize("layer", sorted(LAYER_JOBS))
def test_dry_run_skipped_layer_plans_no_job(dry_run, layer):
    """A layer left out with --skip runs none of its jobs and downloads none of its files; the others are made."""
    result = dry_run("ensembl", f"skip_layers={layer}")
    assert result.returncode == 0, result.stdout + result.stderr
    jobs = job_counts(result.stdout)
    for rule in LAYER_JOBS[layer]:
        assert rule not in jobs, rule
    for other in set(LAYER_JOBS) - {layer}:
        assert LAYER_JOBS[other][0] in jobs, other
    assert jobs["tappas_annotation"] == 1
    assert f"layers/layer_{'mirna_bs' if layer == 'mirna' else layer}.gtf" not in planned_command(result.stdout, "t2goAnnotationFile.py")
    # A layer that the run leaves out itself gives no warning
    assert [line for line in result.stderr.splitlines() if line.startswith("WARNING")] == []


def test_dry_run_several_skipped_layers(dry_run):
    """skip_layers takes several layers separated by commas, as the launcher writes them."""
    result = dry_run("ensembl", "skip_layers=go,reactome,repeatmasker")
    assert result.returncode == 0, result.stdout + result.stderr
    jobs = job_counts(result.stdout)
    for layer in ("go", "reactome", "repeatmasker"):
        for rule in LAYER_JOBS[layer]:
            assert rule not in jobs, rule
    assert "get_biomart_table" not in jobs
    assert jobs["layer_nls"] == 1 and jobs["layer_uniprot"] == 1


@pytest.mark.parametrize("value, message", [
    ("exons", "ERROR: --skip cannot leave out exons: the exons, junctions, nmd layers describe the structure of the isoforms "
              "and are always written."),
    ("go,pfam", "ERROR: --skip takes the layers go, reactome, interproscan, uniprot, nls, utrscan, repeatmasker, mirna, "
                "and this is not one of them: pfam."),
])
def test_dry_run_skip_layers_stops_on_a_wrong_name(dry_run, value, message):
    result = dry_run("ensembl", f"skip_layers={value}")
    assert result.returncode != 0
    assert message in result.stdout + result.stderr


@pytest.mark.parametrize("config, key", [
    (["layer_go=no"], "layer_go"),
    (["repeat_masker=False"], "repeat_masker"),
])
def test_dry_run_old_layer_switches_stop_the_run(dry_run, config, key):
    """The switches of v0.9.3 are unknown keys now, so they stop the run instead of being taken and doing nothing."""
    result = dry_run("ensembl", *config)
    assert result.returncode != 0
    assert f"  {key}" in result.stdout + result.stderr


@pytest.mark.parametrize("value", ["no", "False"])
def test_dry_run_reactome_no_stops_the_run(dry_run, value):
    """reactome takes the address of the pathways only: a value that used to turn the layer off stops the run and names --skip."""
    result = dry_run("ensembl", f"reactome_pathways={value}")
    assert result.returncode != 0
    assert "--skip reactome" in result.stdout + result.stderr


@pytest.mark.parametrize("config, dfam_files, uncurated", [
    ([], ["dfam40.0.h5", "dfam40.curated.consensus.0.h5"], False),
    (["repeatmasker_dfam=all"], ["dfam40.0.h5", "dfam40.curated.consensus.0.h5",
                                 "dfam40.uncurated.consensus.0.h5", "dfam40.uncurated.consensus.1.h5"], True),
])
def test_dry_run_repeatmasker_dfam(dry_run, tmp_path, config, dfam_files, uncurated):
    """The curated Dfam files by default; repeatmasker_dfam=all adds the uncurated ones and RepeatMasker -uncurated."""
    result = dry_run("ensembl", *config)
    assert result.returncode == 0, result.stdout + result.stderr
    jobs = job_counts(result.stdout)
    assert jobs["get_dfam"] == len(dfam_files)
    for dfam_file in dfam_files:
        assert f"{tmp_path}/data/global/dfam/{dfam_file}" in result.stdout
    # The command is split over two lines in the rule
    lines = result.stdout.splitlines()
    n = next(i for i, line in enumerate(lines) if line.strip().startswith(f"{tmp_path}/data/global/repeatmasker/RepeatMasker "))
    repeatmasker_command = lines[n] + lines[n + 1]
    assert ("-uncurated" in repeatmasker_command) == uncurated
    assert f"-famdb_data_dir {tmp_path}/data/global/dfam " in repeatmasker_command
    # The libraries are cached in the scratch folder while RepeatMasker runs, and copied to the output folder after
    assert "-cache_dir cache " in repeatmasker_command
    assert f"kept={tmp_path}/data/global/dfam/cache/$library" in result.stdout
    assert "-pa 2" in repeatmasker_command  # 8 cores in the dry run, 4 per RMBlast job


def test_dry_run_repeatmasker_dfam_invalid(dry_run):
    """A repeatmasker_dfam value other than curated or all stops the run and names the valid values."""
    result = dry_run("ensembl", "repeatmasker_dfam=uncurated")
    assert result.returncode != 0
    assert "ERROR: repeatmasker_dfam is uncurated, and it has to be curated or all." in result.stdout + result.stderr


def test_dry_run_refseq_transcripts_from_genome(dry_run, tmp_path):
    """
    RefSeq mode gives UtrScan, RepeatMasker and the miRNA layer the transcripts spliced from the genome, not
    NCBI's rna.fna, whose poly(A) tails and insertions shifted the positions against the GFF3 exons.
    """
    result = dry_run("refseq")
    assert result.returncode == 0, result.stdout + result.stderr
    jobs = job_counts(result.stdout)
    assert jobs["prepare_refseq_transcripts"] == 1
    assert "get_refseq_cdna" not in jobs
    transcripts = tmp_path / "data" / "Hsapiens" / "config" / "refseq" / "refseq_transcripts.fa"
    assert f"--fasta {transcripts} " in planned_command(result.stdout, "split_fasta.py")
    assert f"shorten --fasta {transcripts} " in planned_command(result.stdout, "repeatmasker_ids.py")
    assert f"--isoform_fasta {transcripts} " in planned_command(result.stdout, "get_mirna_bs_annotation.py")


def test_dry_run_ensembl_transcripts_from_genome(dry_run, tmp_path):
    """
    Ensembl mode gives UtrScan, RepeatMasker and the miRNA layer the transcripts spliced from the genome, not
    Ensembl's cdna.all.fa, which has no lncRNAs.
    """
    result = dry_run("ensembl")
    assert result.returncode == 0, result.stdout + result.stderr
    jobs = job_counts(result.stdout)
    assert jobs["prepare_ensembl_transcripts"] == 1
    assert "cdna.all" not in result.stdout
    ensembl_dir = tmp_path / "data" / "Hsapiens" / "config" / "ensembl"
    transcripts = ensembl_dir / "ensembl_transcripts.fa"
    # The Ensembl GTF has the chromosome names of the genome, so no chr2acc
    assert planned_command(result.stdout, "transcripts_from_genome.py").endswith(
        f"--gtf {ensembl_dir}/Homo_sapiens.GRCh38.115.chr.gtf --genome {ensembl_dir}/Homo_sapiens.GRCh38.dna.primary_assembly.fa "
        f"--output {transcripts} &> {tmp_path}/logs/Hsapiens/prepare_ensembl_transcripts.log")
    assert f"--fasta {transcripts} " in planned_command(result.stdout, "split_fasta.py")
    assert f"shorten --fasta {transcripts} " in planned_command(result.stdout, "repeatmasker_ids.py")
    assert f"--isoform_fasta {transcripts} " in planned_command(result.stdout, "get_mirna_bs_annotation.py")
    assert f"--repeatmasker_file {tmp_path}/data/Hsapiens/output/ensembl/repeat_masker/ensembl_transcripts.fa.out " in \
        planned_command(result.stdout, "layer_repeatmasker.py")


@pytest.mark.parametrize("key", ["ensembl_cdna", "refseq_cdna", "biomart_schema"])
def test_dry_run_keys_that_nothing_reads_stop_the_run(dry_run, key):
    """No rule reads these keys since the transcripts are built from the genome, so they are unknown keys now."""
    result = dry_run("ensembl", f"{key}=https://host/p/file.fa.gz")
    assert result.returncode != 0
    assert f"  {key}" in (result.stdout + result.stderr).splitlines()


@pytest.mark.parametrize("filename", ["ensembl_cdna.fa", "ensembl.gtf"])
def test_dry_run_mytranscripts_builds_no_reference_transcripts(dry_run, synthetic_dir, filename):
    """A long-read run annotates the isoforms of the user: it downloads no cDNA and builds no reference transcripts."""
    result = dry_run("mytranscripts", f"isoforms={synthetic_dir / filename}")
    assert result.returncode == 0, result.stdout + result.stderr
    assert "cdna.all" not in result.stdout
    assert "transcripts_from_genome.py" not in result.stdout


@pytest.mark.parametrize("config, score_option", [
    ([], "--score 0.95 "),
    (["mirna_min_score="], ""),
])
def test_dry_run_mirna_score_threshold(dry_run, config, score_option):
    """An empty mirna_min_score leaves the --score option out instead of giving it no value."""
    result = dry_run("ensembl", *config)
    assert result.returncode == 0, result.stdout + result.stderr
    command = planned_command(result.stdout, "filter_mirna_bs.py")
    assert f"--species 'Homo sapiens' {score_option}--site_types canonical --mirwalk_output " in command


def test_dry_run_mirna_score_threshold_missing(dry_run, tmp_path):
    """A species config without mirna_min_score gave --score None."""
    species_config = os.path.join(ISOANNOT_DIR, "config", "species", "hsapiens.yaml")
    with open(species_config) as h:
        lines = [line for line in h if not line.startswith("mirna_min_score:")]
    configfile = tmp_path / "config.yaml"
    configfile.write_text("".join(lines))
    # The species Snakefile loads its own config.yaml, which has the key, so include the generic one directly
    snakefile = tmp_path / "Snakefile.smk"
    snakefile.write_text(f'configfile: "{configfile}"\n\n'
                         f'include: "{os.path.join(ISOANNOT_DIR, "config", "generic", "Snakefile_ensembl.smk")}"\n')
    result = dry_run("ensembl", snakefile=str(snakefile), configfile=str(configfile))
    assert result.returncode == 0, result.stdout + result.stderr
    command = planned_command(result.stdout, "filter_mirna_bs.py")
    assert "--species 'Homo sapiens' --site_types canonical --mirwalk_output " in command
    assert "None" not in command


@pytest.mark.parametrize("config, mirbase_file, site_types", [
    ([], "miRNA_high_conf.dat", "canonical"),
    (["mirna_mirbase_set=all", "mirna_site_types=canonical_6mer"], "miRNA.dat", "canonical_6mer"),
    (["mirna_site_types=all"], "miRNA_high_conf.dat", "all"),
])
def test_dry_run_mirna_options(dry_run, config, mirbase_file, site_types):
    """mirna_mirbase_set picks the miRBase file and mirna_site_types the seed match types kept."""
    result = dry_run("ensembl", *config)
    assert result.returncode == 0, result.stdout + result.stderr
    command = planned_command(result.stdout, "filter_mirna_bs.py")
    assert f"--mirbase_file {ISOANNOT_DIR}/data/global/miRNA/{mirbase_file} " in command
    assert f"--site_types {site_types} " in command


def test_dry_run_mirna_bad_option(dry_run):
    result = dry_run("ensembl", "mirna_site_types=strong")
    assert result.returncode != 0
    assert "ERROR: mirna_site_types is strong, and it has to be canonical, canonical_6mer or all." in result.stdout + result.stderr


def test_dry_run_mirna_regions(dry_run, tmp_path):
    """Only the 3'UTR miRWalk file is downloaded by default; noncoding is a region of the isoforms, not a download."""
    result = dry_run("ensembl")
    assert result.returncode == 0, result.stdout + result.stderr
    assert job_counts(result.stdout)["get_mirwalk"] == 1
    assert os.path.join(tmp_path, "data", "Hsapiens", "config", "mirna", "3UTR.zip") in result.stdout
    command = planned_command(result.stdout, "get_mirna_bs_annotation.py")
    classification = tmp_path / "data" / "Hsapiens" / "config" / "ensembl" / "sqanti_classification.txt"
    assert f"--classification {classification} " in command
    assert "--regions 3UTR noncoding --output " in command


def test_dry_run_reactome_missing(dry_run, tmp_path):
    """A species config without the reactome key has the Reactome layer left out with a warning, instead of a KeyError."""
    species_config = os.path.join(ISOANNOT_DIR, "config", "species", "hsapiens.yaml")
    with open(species_config) as h:
        lines = [line for line in h if not line.startswith("reactome_pathways:")]
    configfile = tmp_path / "config.yaml"
    configfile.write_text("".join(lines))
    # The species Snakefile loads its own config.yaml, which has the key, so include the generic one directly
    snakefile = tmp_path / "Snakefile.smk"
    snakefile.write_text(f'configfile: "{configfile}"\n\n'
                         f'include: "{os.path.join(ISOANNOT_DIR, "config", "generic", "Snakefile_ensembl.smk")}"\n')
    result = dry_run("ensembl", snakefile=str(snakefile), configfile=str(configfile))
    assert result.returncode == 0, result.stdout + result.stderr
    jobs = job_counts(result.stdout)
    assert "layer_reactome" not in jobs
    assert "get_reactome" not in jobs
    assert jobs["tappas_annotation"] == 1


def test_dry_run_biomart_table(dry_run, tmp_path):
    """With biomart_table set, layer_go and layer_reactome read that table and nothing is downloaded from BioMart."""
    table = tmp_path / "biomart_table.tsv"
    table.write_text("Gene stable ID\tGene name\tGO term accession\tGO term name\tGO domain\n")
    result = dry_run("ensembl", f"biomart_table={table}")
    assert result.returncode == 0, result.stdout + result.stderr
    assert "get_biomart_table" not in job_counts(result.stdout)
    assert f"--db ensembl --biomart_table {table} " in planned_command(result.stdout, "layer_go.py")
    assert f"--db ensembl --biomart_table {table} --output " in planned_command(result.stdout, "layer_reactome.py")


@pytest.mark.parametrize("database", ["ensembl", "refseq", "mytranscripts"])
def test_dry_run_downloads_the_biomart_table_once(dry_run, tmp_path, synthetic_dir, database):
    """
    Without biomart_table, one job saves the BioMart table of the release in the config and both layers
    read it. The GTF URL goes with it, so its release can be compared with the one BioMart serves.
    """
    config = [f"isoforms={synthetic_dir / 'ensembl_cdna.fa'}"] if database == "mytranscripts" else []
    result = dry_run(database, *config)
    assert result.returncode == 0, result.stdout + result.stderr
    assert job_counts(result.stdout)["get_biomart_table"] == 1
    table = tmp_path / "data" / "Hsapiens" / "config" / "biomart" / "hsapiens_gene_ensembl_biomart.tsv"
    command = planned_command(result.stdout, "save_biomart_tables.py")
    assert f"--biomart_host e115.ensembl.org --biomart_dataset hsapiens_gene_ensembl --output {table}.$(hostname).$$.tmp --ensembl_gtf_url https://ftp.ensembl.org/pub/release-115/gtf/" in command
    assert f"--biomart_table {table} " in planned_command(result.stdout, "layer_go.py")
    assert f"--biomart_table {table} --output " in planned_command(result.stdout, "layer_reactome.py")
    assert "--biomart_host" not in planned_command(result.stdout, "layer_go.py")


def planned_jobs(output):
    """Each job of a dry run as (rule, text of the job with its resources and command)."""
    starts = [m for m in re.finditer(r"^(?:local)?(?:rule|checkpoint) (\w+):$", output, re.M)]
    ends = [m.start() for m in starts[1:]] + [len(output)]
    return [(m.group(1), output[m.start():end]) for m, end in zip(starts, ends)]


@pytest.mark.parametrize("database", ["ensembl", "refseq", "mytranscripts"])
def test_dry_run_downloads_one_at_a_time_and_try_again(dry_run, tmp_path, synthetic_dir, database):
    """
    Every job that downloads takes the n_downloads resource, so the launcher's n_downloads=1 lets one download
    run at a time instead of all of them at once. Each wget and curl tries again when the server refuses the
    connection or is busy, instead of stopping the run (ftp.ebi.ac.uk refused about half of them on 4 Dec 2026).
    """
    config = [f"isoforms={synthetic_dir / 'ensembl_cdna.fa'}"] if database == "mytranscripts" else []
    result = dry_run(database, *config, f"shareddir={tmp_path / 'shared'}")
    assert result.returncode == 0, result.stdout + result.stderr
    downloads = {rule: job for rule, job in planned_jobs(result.stdout)
                 if re.search(r"\b(wget|curl)\b|save_biomart_tables\.py", job)}
    assert {"get_ensembl_gtf", "get_pfam_clan", "get_reactome", "get_dfam", "install_repeatmasker"} <= set(downloads)
    for rule, job in downloads.items():
        assert "n_downloads=1" in job, rule
        for call in re.findall(r"\b(?:wget|curl)\b[^;\n]*", job):
            assert "--retry-connrefused" in call, f"{rule}: {call}"


def test_dry_run_no_biomart_table_without_its_layers(dry_run):
    """With the GO and Reactome layers left out, nothing is asked to BioMart."""
    result = dry_run("ensembl", "skip_layers=go,reactome")
    assert result.returncode == 0, result.stdout + result.stderr
    assert "get_biomart_table" not in job_counts(result.stdout)


def test_dry_run_biomart_host_missing(dry_run, tmp_path):
    """A config without biomart_host asks www.ensembl.org. The old default, with https://, could not connect."""
    with open(os.path.join(ISOANNOT_DIR, "config", "species", "hsapiens.yaml")) as h:
        lines = [line for line in h if not line.startswith("biomart_host")]
    configfile = tmp_path / "config.yaml"
    configfile.write_text("".join(lines))
    # The species Snakefile loads its own config.yaml, which has the key, so include the generic one directly
    snakefile = tmp_path / "Snakefile.smk"
    snakefile.write_text(f'configfile: "{configfile}"\n\n'
                         f'include: "{os.path.join(ISOANNOT_DIR, "config", "generic", "Snakefile_ensembl.smk")}"\n')
    result = dry_run("ensembl", snakefile=str(snakefile), configfile=str(configfile))
    assert result.returncode == 0, result.stdout + result.stderr
    assert "--biomart_host www.ensembl.org --biomart_dataset" in planned_command(result.stdout, "save_biomart_tables.py")


def test_dry_run_mytranscripts_fastq(dry_run, tmp_path):
    """FASTQ isoforms stop the run while the job graph is built, with a hint to convert them, before any job runs."""
    fastq = tmp_path / "isoforms.fastq"
    fastq.write_text("@PB.1.1\nACGT\n+\nIIII\n")
    result = dry_run("mytranscripts", f"isoforms={fastq}")
    assert result.returncode != 0
    assert f"ERROR: The isoforms file '{fastq}' looks like a FASTQ (starts with '@')" in result.stdout + result.stderr
    assert f"seqtk seq -a {fastq} > isoforms.fasta" in result.stdout + result.stderr
    assert "Job stats:" not in result.stdout


@pytest.mark.parametrize("filename, text, sqanti_option", [
    ("isoforms.txt", "1\tPacBio\texon\t101\t200\t.\t+\t.\ttranscript_id \"PB.1.1\"; gene_id \"PB.1\";\n", False),
    ("isoforms.gtf", "# made by my assembler\n\n1\tPacBio\texon\t101\t200\t.\t+\t.\ttranscript_id \"PB.1.1\"; gene_id \"PB.1\";\n", False),
    ("isoforms.txt", ">PB.1.1\nACGT\n", True),
    ("isoforms.gtf", ">PB.1.1\nACGT\n", True),
])
def test_dry_run_isoforms_format_comes_from_the_file(dry_run, tmp_path, filename, text, sqanti_option):
    """One key for the isoforms: the first line of the file says whether it is a GTF or a FASTA, not its name."""
    isoforms = tmp_path / filename
    isoforms.write_text(text)
    result = dry_run("mytranscripts", f"isoforms={isoforms}")
    assert result.returncode == 0, result.stdout + result.stderr
    jobs = job_counts(result.stdout)
    assert ("run_gmap_index" in jobs) == sqanti_option
    assert (" --fasta" in " ".join(result.stdout.split()).split("sqanti3_qc.py ")[1].split(" &> ")[0]) == sqanti_option
    assert ("isoforms_genome_names.gtf" in result.stdout) != sqanti_option


@pytest.mark.parametrize("config", [["isoforms={folder}/missing.gtf"], []])
def test_dry_run_mytranscripts_needs_the_isoforms(dry_run, tmp_path, config):
    """A long-read run without the isoforms, or with a file that is not there, stops before any job."""
    result = dry_run("mytranscripts", *[pair.format(folder=tmp_path) for pair in config])
    assert result.returncode != 0
    output = result.stdout + result.stderr
    assert ("ERROR: Could not read the isoforms file" if config else "ERROR: A run that annotates your isoforms needs them") in output
    assert "Job stats:" not in output


@pytest.mark.parametrize("config, cache_option", [
    ([], "--cache_dir {}/data/global/nucimport_cache "),
    (["nls_cache=False"], "--no_cache "),
])
def test_dry_run_nls_cache_toggle(dry_run, tmp_path, config, cache_option):
    """The NucImport cache is on by default and kept in data/global; nls_cache=False sends every protein to NucImport."""
    result = dry_run("ensembl", *config)
    assert result.returncode == 0, result.stdout + result.stderr
    jobs = job_counts(result.stdout)
    assert jobs["nls_cache_lookup"] == 1
    assert jobs["nls_cache_store"] == 1
    assert cache_option.format(tmp_path) in planned_command(result.stdout, "nls_cache.py lookup")
    assert cache_option.format(tmp_path) in planned_command(result.stdout, "nls_cache.py store")


@pytest.mark.parametrize("config, scratch_option", [
    ([], '--scratch_dir "" '),
    (["scratch=/local/scratch"], '--scratch_dir "/local/scratch" '),
])
def test_dry_run_repeatmasker_scratch(dry_run, config, scratch_option):
    """RepeatMasker works in a folder made by scratch_dir.py, in scratch_dir when it is given, not in the output folder."""
    result = dry_run("ensembl", *config)
    assert result.returncode == 0, result.stdout + result.stderr
    assert scratch_option in planned_command(result.stdout, "scratch_dir.py")
    assert 'cd "$WORKDIR"' in result.stdout


def test_dry_run_works_outside_the_install_folder(dry_run, tmp_path):
    """Snakemake works in the run folder, so the rules call the scripts and InterProScan by their full path."""
    result = dry_run("ensembl", "scratch=/local/scratch")
    assert result.returncode == 0, result.stdout + result.stderr
    assert planned_command(result.stdout, "layer_go.py").startswith(f"{ISOANNOT_DIR}/scripts/layer_go.py ")
    interproscan = next(" ".join(block.split()) for block in result.stdout.split("\n\n") if "interproscan.sh" in block)
    assert f"{ISOANNOT_DIR}/software/interproscan/interproscan.sh -i " in interproscan
    # Its temporary files go to the scratch folder, not to the InterProScan folder
    assert " -T /local/scratch/interproscan_temp " in interproscan


def test_dry_run_downloads_go_to_the_shared_folder(dry_run, tmp_path):
    """
    With shared_dir the downloads, RepeatMasker and the NucImport cache leave the run folder. A download is kept
    in a folder named after its source and release, so two Ensembl releases, whose files have the same names,
    stay apart. What IsoAnnot computes from a download stays in the run folder.
    """
    shared = tmp_path / "shared"
    result = dry_run("refseq", f"shareddir={shared}")
    assert result.returncode == 0, result.stdout + result.stderr
    planned = " ".join(result.stdout.split())
    species = f"{shared}/references/Hsapiens"
    assert f'mv "$TMP"/* {species}/ensembl-115/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz' in planned
    assert f"gunzip -c {species}/ensembl-115/Homo_sapiens.GRCh38.115.chr.gtf.gz > {species}/ensembl-115/Homo_sapiens.GRCh38.115.chr.gtf.$(hostname).$$.tmp" in planned
    assert f'mv "$TMP"/* {species}/refseq-GCF_000001405.40/GCF_000001405.40_GRCh38.p14_genomic.gtf.gz' in planned
    assert f"{species}/uniprot/UP000005640_9606.dat.gz" in planned
    assert f"{species}/mirwalk/mirwalk_merged_3UTR.txt" in planned
    assert f"--output {species}/biomart-e115/hsapiens_gene_ensembl_biomart.tsv.$(hostname).$$.tmp" in planned
    assert f'mv "$TMP"/* {shared}/references/pfam/Pfam-A.clans.tsv.gz' in planned
    assert f"{shared}/references/reactome/Ensembl2Reactome_All_Levels.txt" in planned
    assert f"-famdb_data_dir {shared}/tools/dfam-4.0 " in planned
    assert f"{shared}/tools/repeatmasker-4.2.6/RepeatMasker " in planned
    assert f"--cache_dir {shared}/nucimport_cache" in planned
    # Each folder keeps the address its files came from
    assert (f"""printf '%s\\t%s\\t%s\\n' "$(basename {species}/ensembl-115/Homo_sapiens.GRCh38.115.chr.gtf.gz)" """
            f"""'https://ftp.ensembl.org/pub/release-115/gtf/homo_sapiens/Homo_sapiens.GRCh38.115.chr.gtf.gz' "$(date +%F)" """
            f""">> "$(dirname {species}/ensembl-115/Homo_sapiens.GRCh38.115.chr.gtf.gz)/downloaded_from.tsv\"""") in planned
    # Computed by IsoAnnot: they stay in the run folder
    run_config = f"{tmp_path}/data/Hsapiens/config"
    assert f"> {run_config}/refseq/GCF_000001405.40_GRCh38.p14_genomic_nopartial_nc.gtf" in planned
    assert f"--output {run_config}/uniprot/uniprot_parsed.txt" in planned


def test_dry_run_an_address_without_release_has_a_plain_folder(dry_run, tmp_path):
    shared = tmp_path / "shared"
    result = dry_run("ensembl", f"shareddir={shared}", "ensembl_gtf=https://host/p/Homo_sapiens.GRCh38.115.chr.gtf.gz")
    assert result.returncode == 0, result.stdout + result.stderr
    assert f"{shared}/references/Hsapiens/ensembl/Homo_sapiens.GRCh38.115.chr.gtf.gz" in result.stdout


@pytest.mark.parametrize("recorded_address, stops", [
    ("https://ftp.ensembl.org/pub/release-115/gtf/homo_sapiens/Homo_sapiens.GRCh38.115.chr.gtf.gz", False),
    ("https://other.server/pub/release-115/gtf/Homo_sapiens.GRCh38.115.chr.gtf.gz", True)])
def test_dry_run_stops_on_a_shared_file_from_another_address(dry_run, tmp_path, recorded_address, stops):
    """
    A file that is already in the shared folder is reused. If it was downloaded from another address than the
    one the run asks for, the run stops instead of using the wrong file under the right name.
    """
    ensembl_dir = tmp_path / "shared" / "references" / "Hsapiens" / "ensembl-115"
    ensembl_dir.mkdir(parents=True)
    (ensembl_dir / "Homo_sapiens.GRCh38.115.chr.gtf.gz").write_text("")
    (ensembl_dir / "downloaded_from.tsv").write_text(f"Homo_sapiens.GRCh38.115.chr.gtf.gz\t{recorded_address}\t2026-12-02\n")
    result = dry_run("ensembl", f"shareddir={tmp_path / 'shared'}")
    if stops:
        assert result.returncode != 0
        assert (f"{ensembl_dir}/Homo_sapiens.GRCh38.115.chr.gtf.gz is in the shared folder, but it was downloaded from "
                f"{recorded_address} and this run asks for https://ftp.ensembl.org/pub/release-115/gtf/homo_sapiens/"
                f"Homo_sapiens.GRCh38.115.chr.gtf.gz. To download it again, delete the folder {ensembl_dir}.") in " ".join(result.stdout.split())
    else:
        assert result.returncode == 0, result.stdout + result.stderr
        assert "get_ensembl_gtf" not in job_counts(result.stdout)


@pytest.mark.parametrize("database, exons_chr_ref", [
    ("ensembl", False),
    ("refseq", True),
    ("mytranscripts", False),
])
def test_dry_run_sources_of_each_mode(dry_run, tmp_path, synthetic_dir, database, exons_chr_ref):
    """
    What the select functions of each mode answer: the Ensembl genome, NCBI's chr2acc, and the proteins and
    GTFs of both databases. Only refseq mode gives chr2acc to the exons layer.
    """
    config = [f"isoforms={synthetic_dir / 'ensembl.gtf'}"] if database == "mytranscripts" else []
    result = dry_run(database, *config)
    assert result.returncode == 0, result.stdout + result.stderr
    ensembl_dir = re.escape(str(tmp_path / "data" / "Hsapiens" / "config" / "ensembl"))
    refseq_dir = re.escape(str(tmp_path / "data" / "Hsapiens" / "config" / "refseq"))
    genome = rf"{ensembl_dir}/\S+\.dna\.primary_assembly\.fa"
    # One table for the run: NCBI's chr2acc with the names of the genome first (chromosome_names.py)
    chr2acc = re.escape(str(tmp_path / "data" / "Hsapiens" / "config" / "chromosome_names.tsv"))
    assert re.search(rf"--genome {genome} --ncbi_table {refseq_dir}/chr2acc --user_table --output {chr2acc} ",
                     planned_command(result.stdout, "chromosome_names.py"))

    if database == "mytranscripts":
        # sqanti3_qc.py is not in scripts/, so planned_command does not find it
        assert re.search(rf"--refGTF {ensembl_dir}/\S+\.gtf --refFasta {genome} ", " ".join(result.stdout.split()))
        assert re.search(rf"--ref_fasta {genome} ", planned_command(result.stdout, "check_chromosomes.py"))
    else:
        assert re.search(rf"--reference_file {genome} --chr_ref {chr2acc} ", planned_command(result.stdout, "referenceSQANTI.py"))
    if database == "refseq":
        assert re.search(rf"--genome {genome} --chr_ref {chr2acc} ", planned_command(result.stdout, "transcripts_from_genome.py"))

    assert re.search(rf"--chr_ref {chr2acc} --genepred ", planned_command(result.stdout, "get_mirna_bs_annotation.py"))
    assert re.search(rf"--chr_ref {chr2acc} --protein_association ", planned_command(result.stdout, "uniprotPhosphosite_annotation.py"))
    exons = planned_command(result.stdout, "layer_exons.py")
    assert bool(re.search(rf"--chr_ref {chr2acc} --output ", exons)) == exons_chr_ref
    assert ("--chr_ref --output " in exons) != exons_chr_ref

    coordinates = planned_command(result.stdout, "uniprotPhosphosite_genomicCoordinates.py")
    assert re.search(rf"--refseq_fasta {refseq_dir}/\S+_protein\.faa --ensembl_fasta {ensembl_dir}/\S+\.pep\.all\.fa ", coordinates)
    assert re.search(rf"--refseq_gtf {refseq_dir}/\S+_nopartial_nc\.gtf --ensembl_gtf {ensembl_dir}/\S+\.gtf --output_protein ", coordinates)
    assert re.search(rf"--chr_ref {chr2acc} ", coordinates)
    databases = planned_command(result.stdout, "parse_protein_databases.py")
    assert re.search(rf"--ensembl_fasta {ensembl_dir}/\S+\.pep\.all\.fa --refseq_fasta {refseq_dir}/\S+_protein\.faa "
                     rf"--ensembl_gtf {ensembl_dir}/\S+\.gtf\.gz --refseq_gtf {refseq_dir}/\S+_genomic\.gtf\.gz --output ", databases)


FEATURE_LINE = "1\tmy_exp\tm6A_site\t1100\t1100\t.\t+\t.\tID=m6A_1\n"


@pytest.mark.parametrize("database", ["ensembl", "refseq", "mytranscripts"])
@pytest.mark.parametrize("text", ["", "##gff-version 3\n1\tSYNTH1\tchromosome\t1\t20000\t.\t.\t.\tID=chromosome:1\n", "gene_models"])
def test_dry_run_custom_annotation_without_features(dry_run, tmp_path, synthetic_dir, database, text):
    """
    A custom annotation with no feature lines (an empty file, or only gene models) plans no features layer:
    its two layers would be empty files, which look like layers that failed. The final GFF3 gets the layers
    it gets without the custom annotation.
    """
    custom = tmp_path / "my_annotation.gff3"
    custom.write_text(open(synthetic_dir / "ensembl.gtf").read().replace("ENS", "MY") if text == "gene_models" else text)
    config = [f"isoforms={synthetic_dir / 'ensembl.gtf'}"] if database == "mytranscripts" else []
    result = dry_run(database, *config, f"annotation={custom}")
    assert result.returncode == 0, result.stdout + result.stderr
    jobs = job_counts(result.stdout)
    assert "layer_custom_features" not in jobs
    assert "layer_custom" not in result.stdout
    # The gene models are still a reference of a long-read run
    assert jobs.get("prepare_custom_annotation") == (1 if database == "mytranscripts" else None)
    merge = planned_command(result.stdout, "t2goAnnotationFile.py")
    without = planned_command(dry_run(database, *config).stdout, "t2goAnnotationFile.py")
    for option in ("input_transcripts", "input_protein"):
        assert merge.split(f"--{option} ")[1].split(" --")[0] == without.split(f"--{option} ")[1].split(" --")[0]


def test_dry_run_custom_annotation_that_does_not_exist(dry_run, tmp_path):
    """A file of the user that is not there stops the run before any job, with its key and its name."""
    result = dry_run("ensembl", f"annotation={tmp_path}/typo.gff3")
    assert result.returncode != 0
    assert f"ERROR: The annotation file does not exist: {tmp_path}/typo.gff3" in result.stdout + result.stderr
    assert "Job stats:" not in result.stdout


@pytest.mark.parametrize("database", ["ensembl", "refseq", "mytranscripts"])
def test_dry_run_custom_annotation(dry_run, tmp_path, database):
    """
    annotation adds the layer of the user's features in the three modes. Its transcript features go
    to the transcript block of the final GFF3 and its protein features to the protein block. Without the
    key the rule does not run.
    """
    custom = tmp_path / "my_features.gff3"
    custom.write_text(FEATURE_LINE)
    config = [f"isoforms={custom}"] if database == "mytranscripts" else []

    result = dry_run(database, *config)
    assert result.returncode == 0, result.stdout + result.stderr
    assert "layer_custom_features" not in job_counts(result.stdout)
    assert "layer_custom" not in result.stdout

    result = dry_run(database, *config, f"annotation={custom}")
    assert result.returncode == 0, result.stdout + result.stderr
    assert job_counts(result.stdout)["layer_custom_features"] == 1
    layers = f"{tmp_path}/data/Hsapiens/output/{database}/layers"
    commands = " ".join(result.stdout.split())
    assert (f"layer_custom_features.py --custom_annotation {custom} --genepred_file "
            f"{tmp_path}/data/Hsapiens/config/{database}/genePrediction.txt") in commands
    assert (f"--output_transcript {layers}/layer_custom_transcript.gtf --output_protein {layers}/layer_custom_protein.gtf "
            f"--output_left_out {layers}/layer_custom_left_out.tsv") in commands
    # The annotations of both databases, for the features given on their transcripts
    config_dir = f"{tmp_path}/data/Hsapiens/config"
    assert (f"--database_gtfs {config_dir}/ensembl/Homo_sapiens.GRCh38.115.chr.gtf "
            f"{config_dir}/refseq/GCF_000001405.40_GRCh38.p14_genomic_nopartial_nc.gtf &> ") in planned_command(result.stdout, "layer_custom_features.py")
    merge = commands[commands.index("t2goAnnotationFile.py"):]
    blocks = {option: merge.split(f"--{option} ")[1].split(" --")[0].split()
              for option in ("input_transcripts", "input_protein")}
    assert blocks["input_transcripts"][-1] == f"{layers}/layer_custom_transcript.gtf"
    assert blocks["input_protein"][-1] == f"{layers}/layer_custom_protein.gtf"
    assert sum(merge.split(" &>")[0].count(name) for name in ("layer_custom_transcript", "layer_custom_protein")) == 2


@pytest.mark.parametrize("form", ["commas", "yaml_list"])
def test_dry_run_several_custom_annotation_files(dry_run, tmp_path, synthetic_dir, form):
    """
    annotation takes several files: separated by commas after --config, or as a list in a config file.
    Both scripts that read the custom annotation get all of them, and the record of the run lists each one.
    """
    genes, features = synthetic_dir / "ensembl.gtf", tmp_path / "my_features.gff3"
    features.write_text("1\tmy_exp\tm6A_site\t1100\t1100\t.\t+\t.\tID=m6A_1\n")
    config = [f"isoforms={genes}"]
    if form == "commas":
        result = dry_run("mytranscripts", *config, f"annotation={genes},{features}")
    else:
        configfile = tmp_path / "config.yaml"
        with open(os.path.join(ISOANNOT_DIR, "config", "species", "hsapiens.yaml")) as handle:
            configfile.write_text(handle.read() + f"\nannotation:\n  - {genes}\n  - {features}\n")
        result = dry_run("mytranscripts", *config, configfile=str(configfile))
    assert result.returncode == 0, result.stdout + result.stderr
    assert f"custom_gene_models.py --custom_annotation {genes} {features} --genome_fasta " in planned_command(result.stdout, "custom_gene_models.py")
    assert f"layer_custom_features.py --custom_annotation {genes} {features} --genepred_file " in planned_command(result.stdout, "layer_custom_features.py")


def test_dry_run_isoform_gtf_gets_the_names_of_the_genome(dry_run, tmp_path, synthetic_dir):
    """
    Isoforms given as a GTF: the chromosome check writes them with the names of the genome and SQANTI3 reads
    that file. Isoforms given as a FASTA have no chromosome names, so SQANTI3 reads the file of the user.
    """
    config_dir = f"{tmp_path}/data/Hsapiens/config"
    user_gtf = synthetic_dir / "ensembl.gtf"
    result = dry_run("mytranscripts", f"isoforms={user_gtf}")
    assert result.returncode == 0, result.stdout + result.stderr
    assert (f"--user_input {user_gtf} " in planned_command(result.stdout, "check_chromosomes.py")
            and f"--chr_ref {config_dir}/chromosome_names.tsv --output_gtf {config_dir}/isoforms_genome_names.gtf --output_left_out "
                f"{config_dir}/isoforms_not_in_genome.tsv 2> " in planned_command(result.stdout, "check_chromosomes.py"))
    assert f"sqanti3_qc.py --isoforms {config_dir}/isoforms_genome_names.gtf --refGTF " in " ".join(result.stdout.split())

    user_fasta = synthetic_dir / "ensembl_cdna.fa"
    result = dry_run("mytranscripts", f"isoforms={user_fasta}")
    assert result.returncode == 0, result.stdout + result.stderr
    assert f"--chr_ref {config_dir}/chromosome_names.tsv 2> " in planned_command(result.stdout, "check_chromosomes.py")
    assert "isoforms_genome_names" not in result.stdout
    assert f"sqanti3_qc.py --isoforms {user_fasta} --refGTF " in " ".join(result.stdout.split())


PLANS_DIR = os.path.join(os.path.dirname(__file__), "fixtures", "dry_run_plans")


def normalised_plan(output, run_dir):
    """
    The jobs of a dry run and the command of each rule, without what changes from one run to the next: the
    run folder, the install folder and the chunk numbers. Rules with run: print no command.
    """
    output = output.split("\nJob stats:\n")[1]
    plan = [f"{rule}\t{count}" for rule, count in sorted(job_counts("Job stats:\n" + output).items())]
    commands = set()
    for rule, job in planned_jobs(output):
        # The command comes after the blank line that ends the description of the job
        words = job.split("\n\n", 1)[1].split() if "\n\n" in job else []
        command = re.sub(r"\[\w{3} \w{3} +\d+ [\d:]+ \d{4}\]$", "", " ".join(words)).strip()
        command = command.replace(str(run_dir), "<run>").replace(ISOANNOT_DIR, "<install>")
        # One word for the 50 chunks of a list
        words = re.sub(r"chunk_\d+", "chunk_N", command).split()
        command = " ".join(word for n, word in enumerate(words) if n == 0 or word != words[n - 1])
        if command:
            commands.add(f"{rule}: {command}")
    return "\n".join(plan + sorted(commands)) + "\n"


@pytest.mark.parametrize("database", ["ensembl", "refseq", "mytranscripts"])
def test_dry_run_plans_of_the_three_modes_are_unchanged(dry_run, tmp_path, synthetic_dir, database):
    """
    The three commands of v0.9.3 plan the same jobs with the same commands as before the custom annotation
    and the runs without a database were added (integration/v1.0, dfbcd269). The plans are kept in
    fixtures/dry_run_plans. After a change that is meant to alter them, write them again with
    ISOANNOT_UPDATE_PLANS=1 and check the difference with git diff.
    """
    config = [f"isoforms={synthetic_dir / 'ensembl.gtf'}"] if database == "mytranscripts" else []
    result = dry_run(database, *config)
    assert result.returncode == 0, result.stdout + result.stderr
    plan = normalised_plan(result.stdout, tmp_path)
    plan_file = os.path.join(PLANS_DIR, f"{database}.txt")
    if os.environ.get("ISOANNOT_UPDATE_PLANS"):
        os.makedirs(PLANS_DIR, exist_ok=True)
        with open(plan_file, "w") as handle:
            handle.write(plan)
    with open(plan_file) as handle:
        assert plan == handle.read()


def test_dry_run_custom_annotation_on_top_of_the_databases(dry_run, tmp_path, synthetic_dir):
    """
    A long-read run with the databases and a custom annotation: SQANTI3 compares the isoforms with the Ensembl
    GTF and the gene models of the custom annotation in one GTF, the proteins of the custom annotation name
    the isoforms and place UniProt entries by sequence, and the features layer reads the converted gene models.
    The ORFs of SQANTI3 also go to the UniProt step, as in a run without the custom annotation: the ones that are
    an exact piece of a UniProt protein get its features.
    """
    custom = tmp_path / "my_annotation.gtf"
    custom.write_text(open(synthetic_dir / "ensembl.gtf").read() + FEATURE_LINE)
    result = dry_run("mytranscripts", f"isoforms={custom}", f"annotation={custom}")
    assert result.returncode == 0, result.stdout + result.stderr
    jobs = job_counts(result.stdout)
    assert jobs["prepare_custom_annotation"] == 1 and jobs["merge_reference_gtfs"] == 1
    config_dir = f"{tmp_path}/data/Hsapiens/config"
    genome = f"{config_dir}/ensembl/Homo_sapiens.GRCh38.dna.primary_assembly.fa"
    custom_gtf, custom_proteins = f"{config_dir}/custom/custom_gene_models.gtf", f"{config_dir}/custom/custom_proteins.faa"
    assert (f"custom_gene_models.py --custom_annotation {custom} --genome_fasta {genome} --chr_ref {config_dir}/chromosome_names.tsv "
            f"--output_gtf {custom_gtf} --output_proteins {custom_proteins} ") in planned_command(result.stdout, "custom_gene_models.py")
    assert (f"--gtfs {config_dir}/ensembl/Homo_sapiens.GRCh38.115.chr.gtf {custom_gtf} --chr_ref {config_dir}/chromosome_names.tsv "
            f"--output {config_dir}/custom/reference_annotation.gtf ") in planned_command(result.stdout, "merge_reference_gtfs.py")
    commands = " ".join(result.stdout.split())
    assert f"--refGTF {config_dir}/custom/reference_annotation.gtf --refFasta {genome} " in commands
    assert f"--ref_gtf {config_dir}/custom/reference_annotation.gtf " in planned_command(result.stdout, "check_chromosomes.py")
    assert f" --custom_fasta {custom_proteins} --output " in planned_command(result.stdout, "parse_protein_databases.py")
    output = f"{tmp_path}/data/Hsapiens/output/mytranscripts"
    assert (f" --anchor {UNIPROT_ANCHOR_DEFAULT} --output_match {config_dir}/uniprot/uniprot_protein_match.tsv --extra_fasta {custom_proteins} "
            f"{output}/sqanti_corrected.faa --extra_gtf {custom_gtf} {output}/sqanti_corrected.cds.gff3 &> "
            in planned_command(result.stdout, "uniprotPhosphosite_genomicCoordinates.py"))
    assert f" --gene_models {custom_gtf} --output_transcript " in planned_command(result.stdout, "layer_custom_features.py")


@pytest.mark.parametrize("anchor", [UNIPROT_ANCHOR_DEFAULT, "sequence", "links"])
def test_dry_run_long_read_orfs_go_to_the_uniprot_step(dry_run, tmp_path, synthetic_dir, anchor):
    """
    A long-read run with both databases places UniProt entries through the ORFs that SQANTI3 predicts, unless
    uniprot_match=links asks for the output of v0.9.3. The second script takes the match table with the default,
    for the ORFs that get no features through their match.
    """
    result = dry_run("mytranscripts", f"isoforms={synthetic_dir / 'ensembl.gtf'}", f"uniprot_match={anchor}")
    assert result.returncode == 0, result.stdout + result.stderr
    output = f"{tmp_path}/data/Hsapiens/output/mytranscripts"
    match_table = f"{tmp_path}/data/Hsapiens/config/uniprot/uniprot_protein_match.tsv"
    orfs = "" if anchor == "links" else f" --extra_fasta {output}/sqanti_corrected.faa --extra_gtf {output}/sqanti_corrected.cds.gff3"
    assert (f" --anchor {anchor} --output_match {match_table}{orfs} &> "
            in planned_command(result.stdout, "uniprotPhosphosite_genomicCoordinates.py"))
    by_position = f" --protein_match {match_table} " in planned_command(result.stdout, "uniprotPhosphosite_annotation.py")
    assert by_position == (anchor == UNIPROT_ANCHOR_DEFAULT)




@pytest.fixture
def dry_run_no_database(dry_run, synthetic_dir):
    """Dry run of a species without a configuration (custom), with the files of the synthetic dataset as the user's."""
    def _run(*config, files=("genome", "annotation", "isoforms"), configfile=None, species="custom"):
        given = {"genome": synthetic_dir / "genome.fa", "annotation": synthetic_dir / "ensembl.gtf",
                 "isoforms": synthetic_dir / "ensembl.gtf"}
        return dry_run("mytranscripts", *[f"{key}={given[key]}" for key in files], *config,
                       configfile=configfile, species=species)
    return _run


def test_dry_run_no_database(dry_run_no_database, tmp_path, synthetic_dir):
    """
    A run with no database: the genome and the annotation are the user's, nothing is downloaded from Ensembl,
    RefSeq, UniProt, BioMart or miRWalk, and the layers that need them are left out with a warning.
    """
    result = dry_run_no_database(species="mybug")
    assert result.returncode == 0, result.stdout + result.stderr
    jobs = job_counts(result.stdout)
    downloads = sorted(rule for rule in jobs if rule.startswith(("get_", "install_")))
    assert downloads == ["get_pfam_clan", "get_pfam_clan_desc"]
    for rule in ("layer_go", "layer_reactome", "layer_mirna_bs", "layer_uniprot", "layer_repeatmasker",
                 "get_genomic_coordinates", "merge_reference_gtfs", "get_biomart_table"):
        assert rule not in jobs, rule
    for rule in ("prepare_custom_annotation", "run_sqanti", "transcript_to_reference", "parse_protein_databases",
                 "layer_exons", "layer_junctions", "layer_nmd", "layer_utrscan", "layer_interproscan", "layer_nls",
                 "tappas_annotation", "renameFeatures"):
        assert jobs[rule] == 1, rule
    # The annotation of this run only has gene models
    assert "layer_custom_features" not in jobs

    genome, annotation = synthetic_dir / "genome.fa", synthetic_dir / "ensembl.gtf"
    custom_dir = f"{tmp_path}/data/Mybug/config/custom"
    commands = " ".join(result.stdout.split())
    assert (f"custom_gene_models.py --custom_annotation {annotation} --genome_fasta {genome} --chr_ref {tmp_path}/data/Mybug/config/chromosome_names.tsv --require_gene_models "
            f"--output_gtf {custom_dir}/custom_gene_models.gtf ") in commands
    assert f"--refGTF {custom_dir}/custom_gene_models.gtf --refFasta {genome} " in commands
    # With the genome of the user the table has every sequence of the genome, and no table of NCBI
    assert (f"chromosome_names.py --genome {genome} --ncbi_table --user_table --all_sequences "
            f"--output {tmp_path}/data/Mybug/config/chromosome_names.tsv ") in commands
    assert (f"parse_protein_databases.py --uniprot_fasta --ensembl_fasta --refseq_fasta --ensembl_gtf --refseq_gtf "
            f"--custom_fasta {custom_dir}/custom_proteins.faa --output ") in commands
    assert f"{tmp_path}/data/Mybug/mybug_tappas_mytranscripts_annotation_file.gff3" in result.stdout

    warnings = [line for line in result.stderr.splitlines() if line.startswith("WARNING")]
    assert warnings == [
        "WARNING: The GO layer is left out: it reads a table of genes and GO terms, and the configuration has no "
        "biomart_dataset (the BioMart dataset of the species) and no biomart_table (a table on disk).",
        "WARNING: The Reactome layer is left out: the configuration has no reactome_pathways (the address of the Reactome file of pathways).",
        "WARNING: The miRNA layer is left out: miRWalk gives its sites on RefSeq mRNAs, and the configuration has no "
        "mirna_regions, mirna_mirwalk_sites, mirna_refseq_rna, mirna_refseq_gtf, refseq_chromosome_names.",
        "WARNING: The UniProt and PhosphoSitePlus layer is left out: the configuration has no uniprot_fasta and "
        "uniprot_dat (the addresses or the files of the UniProt proteome of the species).",
        "WARNING: The RepeatMasker layer is left out: RepeatMasker needs the species (--scientific_name, or scientific_name: a name that Dfam "
        "knows, such as Danio rerio).",
        "WARNING: The UTRsite motifs of every group of organisms are kept: the configuration has no taxonomy_lineage "
        "(the NCBI taxonomy IDs of the groups the species belongs to, such as taxonomy_lineage=2759,33208,7742 for a fish)."]


def test_dry_run_no_database_with_features(dry_run_no_database, tmp_path, synthetic_dir):
    """A run with no database whose annotation also has features: the layer gets the gene models and no database annotation."""
    features = tmp_path / "my_features.gff3"
    features.write_text(FEATURE_LINE)
    result = dry_run_no_database(f"annotation={synthetic_dir / 'ensembl.gtf'},{features}", files=("genome", "isoforms"))
    assert result.returncode == 0, result.stdout + result.stderr
    assert job_counts(result.stdout)["layer_custom_features"] == 1
    layer = planned_command(result.stdout, "layer_custom_features.py")
    assert (f"--chr_ref {tmp_path}/data/Custom/config/chromosome_names.tsv --genome_fasta {synthetic_dir / 'genome.fa'} --gene_models "
            f"{tmp_path}/data/Custom/config/custom/custom_gene_models.gtf ") in layer
    assert "layer_custom_left_out.tsv --database_gtfs &> " in layer


def test_dry_run_no_database_fasta_input(dry_run_no_database, tmp_path, synthetic_dir):
    """Isoforms given as a FASTA: the GMAP index of the user's genome is not kept in the folder of the Ensembl files."""
    result = dry_run_no_database(f"isoforms={synthetic_dir / 'ensembl_cdna.fa'}", files=("genome", "annotation"))
    assert result.returncode == 0, result.stdout + result.stderr
    commands = " ".join(result.stdout.split())
    assert f"gmap_build -D {tmp_path}/data/Custom/config/genome -d gmap_index {synthetic_dir / 'genome.fa'} " in commands
    assert f"-x {tmp_path}/data/Custom/config/genome/gmap_index/gmap_index --fasta " in commands


def test_dry_run_no_database_with_uniprot_and_layers_asked(dry_run_no_database, tmp_path, synthetic_dir):
    """
    With the UniProt addresses of the species, a run with no database has the UniProt layer: the entries are
    placed through the proteins of the custom annotation and the ORFs of SQANTI3. GO, Reactome and the miRNA
    sites cannot be made, so they are left out with one warning each when the configuration asks for them.
    """
    configfile = tmp_path / "my_species.yaml"
    configfile.write_text("scientific_name: Danio rerio\n"
                          "uniprot_fasta:\n  - https://host/p/UP1_7955.fasta.gz\n"
                          "uniprot_dat:\n  - https://host/p/UP1_7955.dat.gz\n"
                          "reactome_pathways: https://host/p/Ensembl2Reactome.txt\n"
                          'mirna_regions: ["3UTR"]\n')
    result = dry_run_no_database(configfile=str(configfile))
    assert result.returncode == 0, result.stdout + result.stderr
    jobs = job_counts(result.stdout)
    assert jobs["layer_uniprot"] == 1 and jobs["get_uniprot_data"] == 1 and jobs["layer_repeatmasker"] == 1
    for rule in ("layer_go", "layer_reactome", "get_reactome", "layer_mirna_bs", "get_biomart_table", "get_mirwalk"):
        assert rule not in jobs, rule
    custom_dir, output = f"{tmp_path}/data/Custom/config/custom", f"{tmp_path}/data/Custom/output/mytranscripts"
    coordinates = planned_command(result.stdout, "uniprotPhosphosite_genomicCoordinates.py")
    assert "--refseq_fasta --ensembl_fasta --uniprot_parsed " in coordinates
    assert "--refseq_gtf --ensembl_gtf --output_protein " in coordinates
    assert (f"--chr_ref {tmp_path}/data/Custom/config/chromosome_names.tsv --biomart_host --anchor {UNIPROT_ANCHOR_DEFAULT} --output_match {tmp_path}/data/Custom/config/uniprot/uniprot_protein_match.tsv --extra_fasta {custom_dir}/custom_proteins.faa {output}/sqanti_corrected.faa "
            f"--extra_gtf {custom_dir}/custom_gene_models.gtf {output}/sqanti_corrected.cds.gff3 &> ") in coordinates
    assert "-species \"Danio rerio\" " in result.stdout
    warnings = [line.split(":")[1].strip() for line in result.stderr.splitlines() if line.startswith("WARNING")]
    assert warnings == ["The GO layer is left out", "The Reactome layer is left out", "The miRNA layer is left out",
                        "The UTRsite motifs of every group of organisms are kept"]


def hsapiens_config_without(tmp_path, prefixes, keys="removed", database="mytranscripts"):
    """
    The human configuration of a mode (the long-read one by default) without the keys that start with one of the
    prefixes. They are removed, or kept without a value ("empty"), which is how a user switches off a database
    of a species config.
    """
    import yaml
    with open(os.path.join(ISOANNOT_DIR, "config", "species", "hsapiens.yaml")) as handle:
        config = yaml.safe_load(handle)
    if keys == "empty":
        config = {key: None if key.startswith(prefixes) else value for key, value in config.items()}
    else:
        config = {key: value for key, value in config.items() if not key.startswith(prefixes)}
    configfile = tmp_path / "config.yaml"
    configfile.write_text(yaml.safe_dump(config))
    snakefile = tmp_path / "Snakefile.smk"
    snakefile.write_text(f'configfile: "{configfile}"\n\n'
                         f'include: "{os.path.join(ISOANNOT_DIR, "config", "generic", f"Snakefile_{database}.smk")}"\n')
    return str(snakefile), str(configfile)


# The two addresses of the RefSeq database. NCBI's table of chromosome names (refseq_chromosome_names) is not one of them
REFSEQ_DATABASE = ("refseq_gtf", "refseq_proteins")


@pytest.mark.parametrize("keys", ["removed", "empty"])
def test_dry_run_only_ensembl(dry_run, tmp_path, synthetic_dir, keys):
    """
    A long-read run with Ensembl and no RefSeq key at all: no RefSeq file is downloaded, the scripts get no
    chromosome table and no RefSeq proteins, and the ORFs of SQANTI3 also place the UniProt entries. The miRNA
    layer needs the chromosome table of NCBI, which is gone with the other keys, so it is left out. RefSeq keys
    without a value (refseq_gtf:) plan the same run as no RefSeq keys.
    """
    snakefile, configfile = hsapiens_config_without(tmp_path, ("refseq_",), keys)
    result = dry_run("mytranscripts", f"isoforms={synthetic_dir / 'ensembl.gtf'}", snakefile=snakefile, configfile=configfile)
    assert result.returncode == 0, result.stdout + result.stderr
    jobs = job_counts(result.stdout)
    assert not [rule for rule in jobs if "refseq" in rule or "mirwalk" in rule or "mirna" in rule]
    assert jobs["layer_go"] == 1 and jobs["layer_reactome"] == 1 and jobs["layer_uniprot"] == 1
    ensembl_dir, output = f"{tmp_path}/data/Hsapiens/config/ensembl", f"{tmp_path}/data/Hsapiens/output/mytranscripts"
    commands = " ".join(result.stdout.split())
    assert f"--refGTF {ensembl_dir}/Homo_sapiens.GRCh38.115.chr.gtf --refFasta {ensembl_dir}/Homo_sapiens.GRCh38.dna.primary_assembly.fa " in commands
    coordinates = planned_command(result.stdout, "uniprotPhosphosite_genomicCoordinates.py")
    assert f"--refseq_fasta --ensembl_fasta {ensembl_dir}/Homo_sapiens.GRCh38.pep.all.fa " in coordinates
    assert f"--refseq_gtf --ensembl_gtf {ensembl_dir}/Homo_sapiens.GRCh38.115.chr.gtf " in coordinates
    assert (f"--chr_ref --biomart_host e115.ensembl.org --anchor {UNIPROT_ANCHOR_DEFAULT} --output_match {tmp_path}/data/Hsapiens/config/uniprot/uniprot_protein_match.tsv --extra_fasta {output}/sqanti_corrected.faa "
            f"--extra_gtf {output}/sqanti_corrected.cds.gff3 &> ") in coordinates
    assert f"--ensembl_fasta {ensembl_dir}/Homo_sapiens.GRCh38.pep.all.fa --refseq_fasta --ensembl_gtf " in planned_command(result.stdout, "parse_protein_databases.py")
    assert [line for line in result.stderr.splitlines() if line.startswith("WARNING")] == [
        "WARNING: The miRNA layer is left out: miRWalk gives its sites on RefSeq mRNAs, and the configuration has no refseq_chromosome_names."]


@pytest.mark.parametrize("keys", ["removed", "empty"])
def test_dry_run_only_ensembl_keeps_the_mirna_layer(dry_run, tmp_path, synthetic_dir, keys):
    """
    A long-read run with Ensembl, without the two RefSeq addresses and with NCBI's table of chromosome names: the
    table alone is not "some of the RefSeq addresses", and the miRNA layer, which needs it and the miRWalk keys,
    is kept. Nothing else of RefSeq is downloaded.
    """
    snakefile, configfile = hsapiens_config_without(tmp_path, REFSEQ_DATABASE, keys)
    result = dry_run("mytranscripts", f"isoforms={synthetic_dir / 'ensembl.gtf'}", snakefile=snakefile, configfile=configfile)
    assert result.returncode == 0, result.stdout + result.stderr
    jobs = job_counts(result.stdout)
    assert [rule for rule in jobs if "refseq" in rule] == ["get_refseq_acc"]
    for rule in ("layer_mirna_bs", "get_mirna_bs_annotation", "run_mirwalk2gen", "get_mirwalk", "get_gtf_mirwalk", "chromosome_names"):
        assert jobs[rule] == 1, rule
    config_dir = f"{tmp_path}/data/Hsapiens/config"
    assert (f"--genome {config_dir}/ensembl/Homo_sapiens.GRCh38.dna.primary_assembly.fa --ncbi_table {config_dir}/refseq/chr2acc --user_table "
            f"--output {config_dir}/chromosome_names.tsv ") in planned_command(result.stdout, "chromosome_names.py")
    assert f"--chr_ref {config_dir}/chromosome_names.tsv " in planned_command(result.stdout, "mirna_bs_genomic_coord.py")
    assert "--refseq_fasta --ensembl_fasta " in planned_command(result.stdout, "uniprotPhosphosite_genomicCoordinates.py")
    assert not [line for line in result.stderr.splitlines() if line.startswith("WARNING")]


@pytest.mark.parametrize("keys", ["removed", "empty"])
def test_dry_run_only_refseq(dry_run, tmp_path, synthetic_dir, keys):
    """
    A long-read run with RefSeq and no Ensembl: the user gives the genome, and the reference of SQANTI3 is the
    RefSeq GTF with the chromosome names of the genome. GO and Reactome are kept, because BioMart does not need
    the Ensembl files: the gene of an isoform is then the gene name of RefSeq, so it is looked for by name.
    Ensembl keys without a value plan the same run as no Ensembl keys.
    """
    snakefile, configfile = hsapiens_config_without(tmp_path, ("ensembl_",), keys)
    genome = synthetic_dir / "genome.fa"
    result = dry_run("mytranscripts", f"isoforms={synthetic_dir / 'ensembl.gtf'}", f"genome={genome}",
                     snakefile=snakefile, configfile=configfile)
    assert result.returncode == 0, result.stdout + result.stderr
    jobs = job_counts(result.stdout)
    assert not [rule for rule in jobs if "ensembl" in rule]
    assert jobs["layer_go"] == 1 and jobs["layer_reactome"] == 1 and jobs["get_biomart_table"] == 1
    assert jobs["layer_mirna_bs"] == 1 and jobs["layer_uniprot"] == 1
    assert " --db mytranscripts --gene_column name --biomart_table " in planned_command(result.stdout, "layer_go.py")
    assert " --db mytranscripts --gene_column name --biomart_table " in planned_command(result.stdout, "layer_reactome.py")
    # No Ensembl GTF, so no release to compare with the one of BioMart
    assert "--ensembl_gtf_url" not in planned_command(result.stdout, "save_biomart_tables.py")
    config_dir = f"{tmp_path}/data/Hsapiens/config"
    assert (f"--gtfs {config_dir}/refseq/GCF_000001405.40_GRCh38.p14_genomic_nopartial_nc.gtf --chr_ref {config_dir}/chromosome_names.tsv "
            f"--output {config_dir}/custom/reference_annotation.gtf ") in planned_command(result.stdout, "merge_reference_gtfs.py")
    assert f"--refGTF {config_dir}/custom/reference_annotation.gtf --refFasta {genome} " in " ".join(result.stdout.split())
    # The genome of the user decides the names: NCBI's table is written again with them
    assert (f"--genome {genome} --ncbi_table {config_dir}/refseq/chr2acc --user_table --all_sequences "
            f"--output {config_dir}/chromosome_names.tsv ") in planned_command(result.stdout, "chromosome_names.py")
    assert f"--chr_ref {config_dir}/chromosome_names.tsv " in planned_command(result.stdout, "mirna_bs_genomic_coord.py")
    coordinates = planned_command(result.stdout, "uniprotPhosphosite_genomicCoordinates.py")
    assert f"--refseq_fasta {config_dir}/refseq/GCF_000001405.40_GRCh38.p14_protein.faa --ensembl_fasta --uniprot_parsed " in coordinates
    assert "--extra_fasta " in coordinates
    assert not [line for line in result.stderr.splitlines() if line.startswith("WARNING")]


@pytest.mark.parametrize("config, kept", [([], False), (["biomart_table=TABLE"], True)])
def test_dry_run_only_refseq_without_biomart(dry_run, tmp_path, synthetic_dir, config, kept):
    """
    Without the BioMart dataset of the species, the GO and Reactome layers of a run are left out with one warning
    each, instead of a BioMart query without a dataset in the middle of the run. A table on disk keeps them.
    """
    snakefile, configfile = hsapiens_config_without(tmp_path, ("ensembl_", "biomart_"))
    table = tmp_path / "genes_and_go.tsv"
    table.write_text("Gene stable ID\tGene name\tGO term accession\tGO term name\tGO domain\n")
    result = dry_run("mytranscripts", f"isoforms={synthetic_dir / 'ensembl.gtf'}", f"genome={synthetic_dir / 'genome.fa'}",
                     *[value.replace("TABLE", str(table)) for value in config], snakefile=snakefile, configfile=configfile)
    assert result.returncode == 0, result.stdout + result.stderr
    jobs = job_counts(result.stdout)
    assert "get_biomart_table" not in jobs
    assert ("layer_go" in jobs, "layer_reactome" in jobs, "get_reactome" in jobs) == (kept, kept, kept)
    warnings = [line for line in result.stderr.splitlines() if line.startswith("WARNING")]
    if kept:
        assert not warnings
        assert f" --gene_column name --biomart_table {table} " in planned_command(result.stdout, "layer_go.py")
    else:
        assert warnings == [
            f"WARNING: The {layer} layer is left out: it reads a table of genes and GO terms, and the configuration has no "
            f"biomart_dataset (the BioMart dataset of the species) and no biomart_table (a table on disk)."
            for layer in ("GO", "Reactome")]


def test_dry_run_no_database_with_a_table_of_the_user(dry_run_no_database, tmp_path):
    """
    A run with no database and a table of genes and GO terms of the user (biomart_table): the GO layer is kept,
    and the gene of an isoform, which is the gene ID the user wrote in the annotation, is looked for in both gene
    columns. Reactome also needs the name of the species, which chooses the pathways of its file.
    """
    table = tmp_path / "genes_and_go.tsv"
    table.write_text("Gene stable ID\tGO term accession\tGO term name\tGO domain\n")
    asked = [f"biomart_table={table}", "reactome_pathways=https://host/p/Ensembl2Reactome.txt"]
    result = dry_run_no_database(*asked)
    assert result.returncode == 0, result.stdout + result.stderr
    jobs = job_counts(result.stdout)
    assert jobs["layer_go"] == 1 and "get_biomart_table" not in jobs
    assert "layer_reactome" not in jobs and "get_reactome" not in jobs
    assert f" --db mytranscripts --gene_column any --biomart_table {table} " in planned_command(result.stdout, "layer_go.py")
    assert ("WARNING: The Reactome layer is left out: the pathways of the Reactome file are chosen by the name of the "
            "species (--scientific_name, or scientific_name: a scientific name, such as Danio rerio).") in result.stderr.splitlines()
    assert "The GO layer is left out" not in result.stderr

    result = dry_run_no_database(*asked, "scientific_name=Danio rerio")
    assert result.returncode == 0, result.stdout + result.stderr
    assert job_counts(result.stdout)["layer_reactome"] == 1
    assert (f" --species 'Danio rerio' --db mytranscripts --gene_column any --biomart_table {table} "
            in planned_command(result.stdout, "layer_reactome.py"))


@pytest.mark.parametrize("database", ["ensembl", "refseq", "mytranscripts"])
def test_dry_run_table_of_chromosome_names_of_the_user(dry_run, tmp_path, synthetic_dir, database):
    """chromosome_names: the table of the user is joined with NCBI's in the table of the run, in the three modes."""
    table = tmp_path / "names.tsv"
    table.write_text("1\tChr01\n")
    config = [f"isoforms={synthetic_dir / 'ensembl.gtf'}"] if database == "mytranscripts" else []
    result = dry_run(database, f"chromosome_names={table}", *config)
    assert result.returncode == 0, result.stdout + result.stderr
    config_dir = f"{tmp_path}/data/Hsapiens/config"
    assert (f"--ncbi_table {config_dir}/refseq/chr2acc --user_table {table} --output {config_dir}/chromosome_names.tsv "
            in planned_command(result.stdout, "chromosome_names.py"))


def test_dry_run_only_refseq_fasta_input(dry_run, tmp_path, synthetic_dir):
    """Isoforms given as a FASTA in a run with RefSeq only: the GMAP index is built from the user's genome, in its own folder."""
    snakefile, configfile = hsapiens_config_without(tmp_path, ("ensembl_",), "empty")
    genome = synthetic_dir / "genome.fa"
    result = dry_run("mytranscripts", f"isoforms={synthetic_dir / 'ensembl_cdna.fa'}", f"genome={genome}",
                     snakefile=snakefile, configfile=configfile)
    assert result.returncode == 0, result.stdout + result.stderr
    assert job_counts(result.stdout)["run_gmap_index"] == 1
    config_dir = f"{tmp_path}/data/Hsapiens/config"
    commands = " ".join(result.stdout.split())
    assert f"gmap_build -D {config_dir}/genome -d gmap_index {genome} " in commands
    assert (f"--refGTF {config_dir}/custom/reference_annotation.gtf --refFasta {genome} -d {tmp_path}/data/Hsapiens/output/mytranscripts "
            f"-o sqanti --include_ORF -x {config_dir}/genome/gmap_index/gmap_index --fasta ") in commands


@pytest.mark.parametrize("files, config, message", [
    (("annotation", "isoforms"), [],
     "ERROR: The run does not use the Ensembl database, so it needs the genome of the species: --genome genome.fa, or --config genome=/abs/genome.fa"),
    (("genome", "isoforms"), [],
     "so it needs your annotation of the species as the reference"),
    (("annotation", "isoforms"), ["genome=/data/genome.fa.gz"],
     "2. genome has to be a plain FASTA, because SQANTI3 does not read a gzipped genome."),
    (("genome", "annotation", "isoforms"), ["ensembl_gtf=https://host/p/annotation.gtf.gz"],
     "ERROR: The configuration has ensembl_gtf but not ensembl_genome, ensembl_proteins."),
])
def test_dry_run_no_database_missing_input(dry_run_no_database, files, config, message):
    """What a run with no database needs is asked for while the job graph is built, before any job runs."""
    result = dry_run_no_database(*config, files=files)
    assert result.returncode != 0
    assert message in " ".join((result.stdout + result.stderr).split())
    assert "Job stats:" not in result.stdout


def test_dry_run_empty_database_keys_on_the_command_line(dry_run, synthetic_dir):
    """--config refseq_gtf= switches RefSeq off as the empty keys of a YAML do."""
    result = dry_run("mytranscripts", f"isoforms={synthetic_dir / 'ensembl.gtf'}", "refseq_chromosome_names=", "refseq_gtf=",
                     "refseq_proteins=")
    assert result.returncode == 0, result.stdout + result.stderr
    jobs = job_counts(result.stdout)
    assert not [rule for rule in jobs if "refseq" in rule]
    assert jobs["prepare_ensembl_gtf"] == 1 and jobs["renameFeatures"] == 1


def test_dry_run_some_empty_database_keys_stop(dry_run, synthetic_dir):
    """A database with only some of its keys empty is a mistake, and the message names the keys."""
    result = dry_run("mytranscripts", f"isoforms={synthetic_dir / 'ensembl.gtf'}", "refseq_gtf=")
    assert result.returncode != 0
    assert ("ERROR: The configuration has refseq_proteins but not refseq_gtf. Give all the refseq "
            "addresses of the species, or none of them.") in " ".join((result.stdout + result.stderr).split())
    assert "Job stats:" not in result.stdout


def test_dry_run_refseq_without_the_table_of_ncbi_stops(dry_run, synthetic_dir):
    """The RefSeq annotation is read with NCBI's table of chromosomes, so a run with RefSeq and without it stops at the start."""
    result = dry_run("mytranscripts", f"isoforms={synthetic_dir / 'ensembl.gtf'}", "refseq_chromosome_names=")
    assert result.returncode != 0
    assert "ERROR: The configuration has the RefSeq addresses but no refseq_chromosome_names" in result.stdout + result.stderr
    assert "Job stats:" not in result.stdout


LINEAGE_WARNING = "WARNING: The UTRsite motifs of every group of organisms are kept"


@pytest.mark.parametrize("database", ["ensembl", "refseq", "mytranscripts"])
def test_dry_run_utrsite_lineage(dry_run, synthetic_dir, database):
    """
    layer_utrscan.py gets the lineage of the species config, so the UTRsite motifs of other organisms are left
    out. utrscan_taxon_filter=False keeps them, with no warning, and --config can give another lineage.
    """
    config = [f"isoforms={synthetic_dir / 'ensembl.gtf'}"] if database == "mytranscripts" else []
    result = dry_run(database, *config)
    assert result.returncode == 0, result.stdout + result.stderr
    assert " --lineage 2759 33208 7742 40674 --output " in planned_command(result.stdout, "layer_utrscan.py")
    assert LINEAGE_WARNING not in result.stderr

    result = dry_run(database, *config, "utrscan_taxon_filter=False")
    assert result.returncode == 0, result.stdout + result.stderr
    assert "--lineage" not in planned_command(result.stdout, "layer_utrscan.py")
    assert LINEAGE_WARNING not in result.stderr

    result = dry_run(database, *config, "taxonomy_lineage=2759,33090")
    assert result.returncode == 0, result.stdout + result.stderr
    assert " --lineage 2759 33090 --output " in planned_command(result.stdout, "layer_utrscan.py")


def test_dry_run_no_database_utrsite_lineage(dry_run_no_database):
    """
    The species of a run with no database is not known: every UTRsite motif is kept and one warning says so,
    until the user gives taxonomy_lineage.
    """
    result = dry_run_no_database()
    assert result.returncode == 0, result.stdout + result.stderr
    assert "--lineage" not in planned_command(result.stdout, "layer_utrscan.py")
    assert result.stderr.count(LINEAGE_WARNING) == 1

    result = dry_run_no_database("taxonomy_lineage=2759,33208,7742")
    assert result.returncode == 0, result.stdout + result.stderr
    assert " --lineage 2759 33208 7742 --output " in planned_command(result.stdout, "layer_utrscan.py")
    assert LINEAGE_WARNING not in result.stderr


def test_dry_run_genome_fasta_with_ensembl_stops(dry_run, synthetic_dir):
    result = dry_run("mytranscripts", f"isoforms={synthetic_dir / 'ensembl.gtf'}", f"genome={synthetic_dir / 'genome.fa'}")
    assert result.returncode != 0
    assert "ERROR: genome is for runs without the Ensembl database." in result.stdout + result.stderr


@pytest.mark.parametrize("keys, names_table", [(("refseq_",), False), (REFSEQ_DATABASE, True)])
def test_dry_run_ensembl_mode_without_refseq(dry_run, tmp_path, keys, names_table):
    """
    --databases ensembl, or a configuration with the Ensembl addresses alone: nothing of the RefSeq database is downloaded, and the
    UniProt entries are placed through the Ensembl proteins. GO and Reactome are kept. The miRNA layer is kept
    when the configuration still has NCBI's table of chromosome names, and left out with one warning without it;
    referenceSQANTI.py then takes the sequences of the genome as the chromosomes.
    """
    snakefile, configfile = hsapiens_config_without(tmp_path, keys, database="ensembl")
    result = dry_run("ensembl", snakefile=snakefile, configfile=configfile)
    assert result.returncode == 0, result.stdout + result.stderr
    jobs = job_counts(result.stdout)
    assert [rule for rule in jobs if "refseq" in rule] == (["get_refseq_acc"] if names_table else [])
    for rule in ("run_refsqanti", "layer_go", "layer_reactome", "layer_uniprot", "layer_repeatmasker", "layer_nls",
                 "layer_interproscan", "layer_utrscan", "reference_protein_assoc", "renameFeatures"):
        assert jobs[rule] == 1, rule
    assert ("layer_mirna_bs" in jobs, "chromosome_names" in jobs) == (names_table, names_table)
    config_dir = f"{tmp_path}/data/Hsapiens/config"
    chr_ref = f"--chr_ref {config_dir}/chromosome_names.tsv " if names_table else "--chr_ref "
    assert f"{chr_ref}--database ensembl " in planned_command(result.stdout, "referenceSQANTI.py")
    coordinates = planned_command(result.stdout, "uniprotPhosphosite_genomicCoordinates.py")
    assert f"--refseq_fasta --ensembl_fasta {config_dir}/ensembl/Homo_sapiens.GRCh38.pep.all.fa " in coordinates
    assert f"--refseq_gtf --ensembl_gtf {config_dir}/ensembl/Homo_sapiens.GRCh38.115.chr.gtf " in coordinates
    assert coordinates.endswith(f"{chr_ref}--biomart_host e115.ensembl.org --anchor {UNIPROT_ANCHOR_DEFAULT} --output_match {config_dir}/uniprot/uniprot_protein_match.tsv &> {tmp_path}/logs/Hsapiens/get_genomic_coordinates.log")
    assert "--refseq_fasta --ensembl_gtf " in planned_command(result.stdout, "parse_protein_databases.py")
    assert " --db ensembl --biomart_table " in planned_command(result.stdout, "layer_go.py")
    warnings = [line for line in result.stderr.splitlines() if line.startswith("WARNING")]
    assert warnings == ([] if names_table else [
        "WARNING: The miRNA layer is left out: miRWalk gives its sites on RefSeq mRNAs, and the configuration has no refseq_chromosome_names."])


def test_dry_run_refseq_mode_without_ensembl(dry_run, tmp_path, synthetic_dir):
    """
    --databases refseq, or a configuration with the RefSeq addresses alone: the genome is the one of the user, the table of chromosome
    names gives the RefSeq annotation the names of that genome, and nothing is downloaded from Ensembl's FTP.
    Every layer is kept: GO and Reactome look the gene up by its name in the BioMart table, as with Ensembl.
    """
    snakefile, configfile = hsapiens_config_without(tmp_path, ("ensembl_",), database="refseq")
    genome = synthetic_dir / "genome.fa"
    result = dry_run("refseq", f"genome={genome}", snakefile=snakefile, configfile=configfile)
    assert result.returncode == 0, result.stdout + result.stderr
    jobs = job_counts(result.stdout)
    assert not [rule for rule in jobs if "ensembl" in rule]
    for rule in ("run_refsqanti", "prepare_refseq_transcripts", "layer_go", "layer_reactome", "get_biomart_table", "layer_uniprot",
                 "layer_mirna_bs", "layer_repeatmasker", "layer_nls", "layer_interproscan", "layer_utrscan", "renameFeatures"):
        assert jobs[rule] == 1, rule
    config_dir = f"{tmp_path}/data/Hsapiens/config"
    names = f"{config_dir}/chromosome_names.tsv"
    gtf = f"{config_dir}/refseq/GCF_000001405.40_GRCh38.p14_genomic_nopartial_nc.gtf"
    assert (f"--genome {genome} --ncbi_table {config_dir}/refseq/chr2acc --user_table --all_sequences --output {names} "
            in planned_command(result.stdout, "chromosome_names.py"))
    assert f"--gtf_file {gtf} --reference_file {genome} --chr_ref {names} --database refseq " in planned_command(result.stdout, "referenceSQANTI.py")
    assert f"--gtf {gtf} --genome {genome} --chr_ref {names} " in planned_command(result.stdout, "transcripts_from_genome.py")
    assert f"--chr_ref {names} " in planned_command(result.stdout, "layer_exons.py")
    coordinates = planned_command(result.stdout, "uniprotPhosphosite_genomicCoordinates.py")
    assert f"--refseq_fasta {config_dir}/refseq/GCF_000001405.40_GRCh38.p14_protein.faa --ensembl_fasta --uniprot_parsed " in coordinates
    assert f"--refseq_gtf {gtf} --ensembl_gtf --output_protein " in coordinates
    assert " --db refseq --biomart_table " in planned_command(result.stdout, "layer_go.py")
    assert "--ensembl_gtf_url" not in planned_command(result.stdout, "save_biomart_tables.py")
    assert not [line for line in result.stderr.splitlines() if line.startswith("WARNING")]


@pytest.mark.parametrize("database, removed, config, message", [
    ("ensembl", ("ensembl_",), [],
     "ERROR: This run annotates the transcripts of ensembl, and the configuration of the species has no "
     "ensembl_genome, ensembl_gtf, ensembl_proteins. Only a run with isoforms (--isoforms) runs without a database."),
    ("refseq", ("refseq_",), [],
     "ERROR: This run annotates the transcripts of refseq, and the configuration of the species has no "
     "refseq_gtf, refseq_proteins. Only a run with isoforms (--isoforms) runs without a database."),
    ("refseq", ("ensembl_",), [],
     "ERROR: The run does not use the Ensembl database, so it needs the genome of the species: --genome genome.fa"),
    ("refseq", ("ensembl_gtf",), [],
     "ERROR: The configuration has ensembl_genome, ensembl_proteins but not ensembl_gtf."),
    ("ensembl", ("refseq_chr",), [],
     "ERROR: The configuration has the RefSeq addresses but no refseq_chromosome_names"),
])
def test_dry_run_reference_modes_say_what_is_missing(dry_run, tmp_path, database, removed, config, message):
    """A reference mode needs its own database, and a run without the Ensembl genome needs the genome of the user."""
    snakefile, configfile = hsapiens_config_without(tmp_path, removed, database=database)
    result = dry_run(database, *config, snakefile=snakefile, configfile=configfile)
    assert result.returncode != 0
    assert message in " ".join((result.stdout + result.stderr).split())
    assert "Job stats:" not in result.stdout


def test_unknown_config_key_stops_the_run(dry_run):
    """A key with a typo after --config stops Snakemake before any job, with the key and the closest known one."""
    result = dry_run("ensembl", "nls_chunk=4")
    assert result.returncode != 0
    output = result.stdout + result.stderr
    assert "ERROR: The configuration has keys that IsoAnnot does not know, so the run is not started:" in output
    assert "  nls_chunk (did you mean nls_chunks?)" in output
    assert "Job stats:" not in output


def test_every_problem_of_the_configuration_is_reported_together(dry_run, tmp_path):
    """Wrong values, a file that is not there and a layer that does not exist stop the run once, with all of them."""
    result = dry_run("ensembl", "nls_chunks=0", "uniprot_match=both", f"biomart_table={tmp_path}/missing.tsv",
                     "skip_layers=pfam", "nls_threshold_cnls=30")
    assert result.returncode != 0
    assert result.stderr.splitlines() == [
        "ERROR: The configuration of the run has 5 problems, so the run is not started:",
        "  1. --skip takes the layers go, reactome, interproscan, uniprot, nls, utrscan, repeatmasker, mirna, and this is not one of them: pfam.",
        "  2. uniprot_match is both, and it has to be id_first, links or sequence.",
        "  3. nls_chunks is 0, and it has to be a whole number from 1.",
        "  4. nls_threshold_cnls is 30, and it has to be a number from 0 to 1.",
        f"  5. The biomart_table file does not exist: {tmp_path}/missing.tsv"]
    assert "Job stats:" not in result.stdout


def test_run_that_executes_jobs_needs_interproscan(dry_run, tmp_path):
    """
    check_install, which isoannot.sh sets in a run that is not a dry run, stops the run when InterProScan is not
    installed, unless the run leaves its layer out.
    """
    result = dry_run("ensembl", "check_install=true", f"interproscan_path={tmp_path}/interproscan.sh")
    assert result.returncode != 0
    assert f"ERROR: InterProScan is not installed: {tmp_path}/interproscan.sh does not exist or cannot be run." in result.stderr
    result = dry_run("ensembl", "check_install=true", f"interproscan_path={tmp_path}/interproscan.sh", "skip_layers=interproscan")
    assert result.returncode == 0, result.stdout + result.stderr


@pytest.fixture
def dry_run_of_a_run(dry_run):
    """Dry run with the Snakefile isoannot.sh gives to every run, which finds the mode from the isoforms and the databases."""
    def _run(*config):
        return dry_run("run", *config)
    return _run


@pytest.mark.parametrize("databases, mode, other", [("ensembl,refseq", "ensembl", "refseq"), ("refseq,ensembl", "refseq", "ensembl")])
def test_run_without_isoforms_annotates_the_first_database(dry_run_of_a_run, tmp_path, databases, mode, other):
    """Without isoforms the transcripts of the first database are annotated, and the other one gives its proteins."""
    result = dry_run_of_a_run(f"databases={databases}")
    assert result.returncode == 0, result.stdout + result.stderr
    assert job_counts(result.stdout)["run_refsqanti"] == 1
    assert f"{tmp_path}/data/Hsapiens/hsapiens_tappas_{mode}_annotation_file.gff3" in result.stdout
    assert f"IsoAnnot annotates the transcripts of {mode}. Databases: {mode} (main), {other}" in result.stderr


def test_run_without_isoforms_and_databases_stops(dry_run_of_a_run):
    result = dry_run_of_a_run()
    assert result.returncode != 0
    assert "ERROR: The run has no isoforms, so it annotates the transcripts of a database, and it has to say which one" in (
        result.stdout + result.stderr)


def test_one_database_leaves_the_other_out(dry_run_of_a_run):
    """--databases ensembl does not read the RefSeq files, although the configuration of the species has them."""
    result = dry_run_of_a_run("databases=ensembl")
    assert result.returncode == 0, result.stdout + result.stderr
    jobs = job_counts(result.stdout)
    assert "prepare_refseq_gtf" not in jobs and "get_refseq_proteins" not in jobs
    assert "IsoAnnot annotates the transcripts of ensembl. Databases: ensembl (main)\n" in result.stderr


def test_isoforms_use_the_databases_of_the_species(dry_run_of_a_run, tmp_path, synthetic_dir):
    """With isoforms and no --databases, the run uses the databases of the species, and Ensembl is the main one."""
    result = dry_run_of_a_run(f"isoforms={synthetic_dir / 'ensembl.gtf'}")
    assert result.returncode == 0, result.stdout + result.stderr
    config_dir = f"{tmp_path}/data/Hsapiens/config"
    assert f"--refGTF {config_dir}/ensembl/Homo_sapiens.GRCh38.115.chr.gtf " in " ".join(result.stdout.split())
    assert "merge_reference_gtfs" not in job_counts(result.stdout)
    assert "IsoAnnot annotates your isoforms. Databases: ensembl (main), refseq" in result.stderr


def test_refseq_first_is_the_reference_of_the_isoforms(dry_run_of_a_run, tmp_path, synthetic_dir):
    """
    --databases refseq,ensembl with isoforms: SQANTI3 compares them with the RefSeq annotation, written with the
    chromosome names of the genome, which is still the Ensembl one. GO and Reactome look for the gene by its name,
    as RefSeq gene IDs are gene names, and the Ensembl proteins are still used for the protein IDs.
    """
    result = dry_run_of_a_run(f"isoforms={synthetic_dir / 'ensembl.gtf'}", "databases=refseq,ensembl")
    assert result.returncode == 0, result.stdout + result.stderr
    config_dir = f"{tmp_path}/data/Hsapiens/config"
    genome = f"{config_dir}/ensembl/Homo_sapiens.GRCh38.dna.primary_assembly.fa"
    assert (f"--gtfs {config_dir}/refseq/GCF_000001405.40_GRCh38.p14_genomic_nopartial_nc.gtf --chr_ref {config_dir}/chromosome_names.tsv "
            f"--output {config_dir}/custom/reference_annotation.gtf ") in planned_command(result.stdout, "merge_reference_gtfs.py")
    assert f"--refGTF {config_dir}/custom/reference_annotation.gtf --refFasta {genome} " in " ".join(result.stdout.split())
    assert " --gene_column name " in planned_command(result.stdout, "layer_go.py")
    coordinates = planned_command(result.stdout, "uniprotPhosphosite_genomicCoordinates.py")
    assert f"--ensembl_fasta {config_dir}/ensembl/Homo_sapiens.GRCh38.pep.all.fa " in coordinates
    assert f"--refseq_fasta {config_dir}/refseq/GCF_000001405.40_GRCh38.p14_protein.faa " in coordinates
    assert "IsoAnnot annotates your isoforms. Databases: refseq (main), ensembl" in result.stderr


def test_databases_none_needs_the_files_of_the_user(dry_run_of_a_run, synthetic_dir):
    """--databases none on a species with databases is the run with only the files of the user."""
    isoforms = f"isoforms={synthetic_dir / 'ensembl.gtf'}"
    result = dry_run_of_a_run(isoforms, "databases=none")
    assert result.returncode != 0
    assert (result.stdout + result.stderr).splitlines()[-3:-1] == [
        "ERROR: The configuration of the run has 2 problems, so the run is not started:",
        "  1. The run uses no database (the configuration has no Ensembl or RefSeq addresses, or the run asked for "
        "--databases none), so it needs your annotation of the species as the reference: --annotation annotation.gff3 "
        "(a GFF3 or a GTF), or --config annotation=/abs/annotation.gff3"]
    result = dry_run_of_a_run(isoforms, "databases=none", f"genome={synthetic_dir / 'genome.fa'}",
                              f"annotation={synthetic_dir / 'ensembl.gtf'}")
    assert result.returncode == 0, result.stdout + result.stderr
    jobs = job_counts(result.stdout)
    assert "prepare_ensembl_gtf" not in jobs and "prepare_refseq_gtf" not in jobs
    assert "IsoAnnot annotates your isoforms. Databases: none" in result.stderr


def test_database_without_addresses_stops(dry_run_no_database):
    """A database named with --databases needs its addresses in the configuration of the species."""
    result = dry_run_no_database("databases=ensembl")
    assert result.returncode != 0
    assert ("ERROR: The run asks for the ensembl database (--databases), and the configuration of the species does not "
            "have its addresses: ensembl_genome, ensembl_gtf, ensembl_proteins.") in result.stdout + result.stderr


def test_dry_run_reads_the_phosphosite_tables_of_the_user(dry_run, tmp_path):
    """
    The PhosphoSitePlus tables are not part of IsoAnnot: the run reads the ones it finds in uniprot_phosphosite_dir, as
    they are downloaded (.gz) or decompressed, and warns about the ones that are not there.
    """
    folder = tmp_path / "phosphosite"
    folder.mkdir()
    (folder / "Phosphorylation_site_dataset.gz").write_text("")
    (folder / "Acetylation_site_dataset").write_text("")
    result = dry_run("ensembl", f"uniprot_phosphosite_dir={folder}")
    assert result.returncode == 0, result.stderr
    command = planned_command(result.stdout, "uniprotPhosphosite_genomicCoordinates.py")
    assert f" --phosphosite_files {folder}/Acetylation_site_dataset {folder}/Phosphorylation_site_dataset.gz --refseq_gtf" in command
    assert "of 5 of the 7 tables are left out" in result.stderr
    assert "Ubiquitination_site_dataset" in result.stderr


def test_dry_run_without_phosphosite_tables(dry_run):
    """Without the tables the UniProt features are written alone, and one warning says where the tables go."""
    result = dry_run("ensembl", phosphosite=False)
    assert result.returncode == 0, result.stderr
    assert "--phosphosite_files" not in planned_command(result.stdout, "uniprotPhosphosite_genomicCoordinates.py")
    assert result.stderr.count("WARNING: The PhosphoSitePlus modifications are left out: no table Acetylation_site_dataset") == 1
    assert "layer_uniprot" in result.stdout
