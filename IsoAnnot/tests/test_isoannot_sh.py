import os
import shutil
import subprocess
import sys

import pytest

main_path = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "scripts"))
sys.path.insert(0, main_path)

ISOANNOT_DIR = os.path.dirname(main_path)
LAUNCHER = os.path.join(ISOANNOT_DIR, "isoannot.sh")


@pytest.fixture
def launch(tmp_path):
    """
    Runs isoannot.sh from tmp_path/work with a fake "snakemake" first on PATH that prints its arguments,
    one per line. Returns the list of arguments isoannot.sh passed to snakemake. The stderr of the last
    run is kept in launch.stderr.
    """
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    fake = bin_dir / "snakemake"
    fake.write_text('#!/bin/sh\nfor a in "$@"; do printf "%s\\n" "$a"; done\n')
    fake.chmod(0o755)
    work_dir = tmp_path / "work"
    work_dir.mkdir()
    env = dict(os.environ, PATH=f"{bin_dir}{os.pathsep}{os.environ['PATH']}")
    env.pop("SLURM_CPUS_PER_TASK", None)

    def _run(*args, cwd=work_dir, **extra_env):
        result = subprocess.run(["bash", LAUNCHER, *args], cwd=cwd, env=dict(env, **extra_env),
                                capture_output=True, text=True)
        assert result.returncode == 0, result.stdout + result.stderr
        _run.stderr = result.stderr
        return result.stdout.splitlines()
    return _run


@pytest.fixture
def files(tmp_path):
    """
    The folder of the files of the user, which the launcher checks: it makes the empty files asked for and
    returns the folder as text.
    """
    folder = tmp_path / "in"
    folder.mkdir()

    def _make(*names):
        for name in names:
            (folder / name).touch()
        return str(folder)
    return _make


def config_tokens(argv):
    """
    The key=value tokens isoannot.sh passed after --config, up to the next option. shared_dir and species are
    always passed and have their own tests, so they are left out here.
    """
    start = argv.index("--config") + 1
    end = argv.index("--directory")
    return [token for token in argv[start:end] if not token.startswith(("shareddir=", "species=", "check_install="))]


@pytest.mark.parametrize("config_args", [
    ["--config", "utrscan_chunks=4", "nls_cache=False"],
    ["--config", "utrscan_chunks=4 nls_cache=False"],
    ["--config", "utrscan_chunks=4", "--config", "nls_cache=False"],
])
def test_config_keeps_every_pair(launch, config_args):
    """--config takes several key=value pairs, unquoted, quoted as one string or repeated."""
    argv = launch("--species", "hsapiens", "--outputdir", "/abs/out", *config_args)
    assert config_tokens(argv) == ["outputdir=/abs/out", "utrscan_chunks=4", "nls_cache=False"]


def test_config_stops_at_next_option(launch):
    """Options after the --config pairs are still read by isoannot.sh, not passed as config."""
    argv = launch("--config", "utrscan_chunks=4", "nls_cache=False", "--species", "hsapiens",
                  "--outputdir", "/abs/out")
    assert config_tokens(argv) == ["outputdir=/abs/out", "utrscan_chunks=4", "nls_cache=False"]
    assert argv[argv.index("--snakefile") + 1] == os.path.join(ISOANNOT_DIR, "config", "generic", "Snakefile_run.smk")


@pytest.mark.parametrize("word", ["extra", "-n"])
def test_config_word_without_equals_stops(tmp_path, word):
    """Only key=value pairs are taken after --config. -n or a stray word stop the launcher, which names the word."""
    assert launch_stops(tmp_path, "--species", "hsapiens", "--outputdir", "out",
                        "--config", "utrscan_chunks=4", word, "nls_cache=False") == [
        f"--config only takes key=value pairs, and this is not one: {word}"]


def test_config_ignores_environment(launch):
    """A CONFIG variable in the environment is not added to the --config pairs."""
    argv = launch("--species", "hsapiens", "--outputdir", "/abs/out",
                  "--config", "utrscan_chunks=4", CONFIG="/etc/someapp.conf")
    assert config_tokens(argv) == ["outputdir=/abs/out", "utrscan_chunks=4"]


@pytest.mark.parametrize("outputdir", ["results", "./results/run1", "../results"])
def test_relative_outputdir_made_absolute(launch, tmp_path, outputdir):
    """A relative --outputdir is resolved against the current folder: run_nucimport and run_repeatmasker cd."""
    argv = launch("--species", "hsapiens", "--outputdir", outputdir)
    assert config_tokens(argv)[0] == f"outputdir={tmp_path / 'work'}/{outputdir}"


def test_relative_outputdir_with_space_in_cwd(launch, tmp_path):
    """A space in the current folder does not split path_output into two config tokens."""
    cwd = tmp_path / "work" / "with space"
    cwd.mkdir()
    argv = launch("--species", "hsapiens", "--outputdir", "results", cwd=cwd)
    assert config_tokens(argv) == [f"outputdir={cwd}/results"]


def test_absolute_outputdir_unchanged(launch):
    """An absolute --outputdir is passed as given."""
    argv = launch("--species", "hsapiens", "--outputdir", "/abs/out")
    assert config_tokens(argv)[0] == "outputdir=/abs/out"


def read_version():
    from IsoAnnot import __version__
    return __version__


def test_version_option_prints_the_version_and_exits(launch):
    """--version needs no database or species, and does not start snakemake."""
    assert launch("--version") == [f"IsoAnnot {read_version()}"]


def test_version_is_the_first_line_of_a_run(launch):
    """Every run starts with the version, so the log of a job says which IsoAnnot made the output."""
    argv = launch("--species", "hsapiens", "--outputdir", "/abs/out")
    assert argv[0] == f"IsoAnnot {read_version()}"
    assert "--snakefile" in argv


def test_version_has_three_numbers():
    """isoannot.sh reads the version with a pattern, so it has to stay in the form x.y.z (or x.y.zb1)."""
    import re
    assert re.fullmatch(r"\d+\.\d+\.\d+\w*", read_version())


def test_scratch_sets_scratch_dir(launch):
    """--scratch is passed to snakemake as scratch_dir, the folder RepeatMasker works in."""
    argv = launch("--species", "hsapiens", "--outputdir", "/abs/out",
                  "--scratch", "/local/scratch", "--config", "utrscan_chunks=4")
    assert config_tokens(argv) == ["outputdir=/abs/out", "scratch=/local/scratch", "utrscan_chunks=4"]


def test_relative_scratch_made_absolute(launch, tmp_path):
    """A relative --scratch is taken from the folder isoannot.sh is run in, like --outputdir."""
    argv = launch("--species", "hsapiens", "--outputdir", "/abs/out", "--scratch", "scratch")
    assert config_tokens(argv) == ["outputdir=/abs/out", f"scratch={tmp_path}/work/scratch"]


def test_no_scratch_no_scratch_dir(launch):
    """Without --scratch no scratch_dir is passed, so the rule uses the system's temporary folder."""
    argv = launch("--species", "hsapiens", "--outputdir", "/abs/out")
    assert config_tokens(argv) == ["outputdir=/abs/out"]


def test_outputdir_is_required(tmp_path):
    """Without --outputdir the run would write in the install folder, so the launcher stops before snakemake."""
    result = subprocess.run(["bash", LAUNCHER, "--species", "hsapiens"], cwd=tmp_path,
                            capture_output=True, text=True)
    assert result.returncode == 1
    assert result.stdout == ""
    assert result.stderr.splitlines() == ["ERROR: You need to provide the folder of the run with --outputdir"]


def test_snakemake_works_in_the_run_folder(launch):
    """Snakemake's records (.snakemake) go to the run folder, which is locked while the run lasts."""
    argv = launch("--species", "hsapiens", "--outputdir", "/abs/out")
    assert argv[argv.index("--directory") + 1] == "/abs/out"
    assert "--nolock" not in argv


def test_unlock_only_unlocks(launch):
    """--unlock removes the lock a killed run left in its folder, and starts nothing."""
    argv = launch("--species", "hsapiens", "--outputdir", "/abs/out", "--unlock")
    assert "--unlock" in argv
    assert argv[argv.index("--directory") + 1] == "/abs/out"
    assert "--use-conda" not in argv


@pytest.mark.parametrize("args, env, expected", [
    (["--shareddir", "/abs/shared"], {"ISOANNOT_SHARED": "/abs/other"}, "/abs/shared/conda"),
    ([], {"ISOANNOT_SHARED": "/abs/other"}, "/abs/other/conda"),
    ([], {"HOME": "/abs/home"}, "/abs/home/.isoannot/conda"),
])
def test_conda_environments_go_to_the_shared_folder(launch, args, env, expected):
    """The shared folder is --shareddir, then ISOANNOT_SHARED, then ~/.isoannot. Runs share the conda environments."""
    argv = launch("--species", "hsapiens", "--outputdir", "/abs/out", *args, **env)
    assert argv[argv.index("--conda-prefix") + 1] == expected


def test_relative_shareddir_made_absolute(launch, tmp_path):
    """A relative --shareddir is taken from the folder isoannot.sh is run in, like --outputdir."""
    argv = launch("--species", "hsapiens", "--outputdir", "/abs/out", "--shareddir", "shared")
    assert argv[argv.index("--conda-prefix") + 1] == f"{tmp_path}/work/shared/conda"


def test_shared_folder_is_passed_and_shown(launch, tmp_path):
    """The downloads go to the shared folder, and the run says where it is: it can take tens of GB."""
    argv = launch("--species", "hsapiens", "--outputdir", "/abs/out", "--shareddir", "/big/disk/shared")
    assert "shareddir=/big/disk/shared" in argv
    assert "Shared folder: /big/disk/shared" in argv



NEW_SPECIES_CONFIG = os.path.join(ISOANNOT_DIR, "config", "generic", "new_species.yaml")


def test_species_is_a_config_key(launch):
    """--species reaches snakemake as the key species: it names the output file and the folders of the run."""
    argv = launch("--species", "hsapiens", "--outputdir", "/abs/out")
    assert "species=hsapiens" in argv[argv.index("--config"):argv.index("--directory")]


def test_species_without_a_configuration_runs_with_the_files_of_the_user(launch, files):
    """
    A species that has no file in config/species/ is a run with the files of the user: it starts from the defaults
    of a new species, takes the word as its name, and says so in the first lines.
    """
    folder = files("genome.fa", "my.gff3", "isoforms.gtf")
    argv = launch("--species", "mybug", "--outputdir", "/abs/out", "--genome", f"{folder}/genome.fa",
                  "--annotation", f"{folder}/my.gff3", "--isoforms", f"{folder}/isoforms.gtf")
    assert argv[argv.index("--snakefile") + 1] == os.path.join(ISOANNOT_DIR, "config", "generic", "Snakefile_run.smk")
    assert argv[argv.index("--configfile") + 1:argv.index("--config")] == [NEW_SPECIES_CONFIG]
    assert "species=mybug" in argv
    assert config_tokens(argv) == ["outputdir=/abs/out", f"genome={folder}/genome.fa",
                                   f"annotation={folder}/my.gff3", f"isoforms={folder}/isoforms.gtf"]
    assert "There is no configuration for the species mybug: the run uses your files" in argv


@pytest.mark.parametrize("given", [[], ["--genome", "genome.fa"], ["--annotation", "my.gff3"], ["--isoforms", "isoforms.gtf"]])
def test_species_without_a_configuration_needs_the_files_of_the_user(tmp_path, given):
    """
    A typo in the species (hsapeins) is also a species without a configuration. Such a run stops unless it comes
    with the genome and the annotation, and the message lists the species that have a configuration.
    """
    for name in ("genome.fa", "my.gff3", "isoforms.gtf"):
        (tmp_path / name).touch()
    assert launch_stops(tmp_path, "--species", "hsapeins", "--outputdir", "out", *given) == [
        "There is no configuration for the species hsapeins. The species with a configuration are: athaliana, "
        "dmelanogaster, drerio, hsapiens, mmusculus. A species without one runs with your own files: give its genome "
        "with --genome and its annotation with --annotation"]


def test_species_with_its_own_configuration_file(launch, files):
    """A species without a configuration can come with one of its own (--configfile), which can have its databases."""
    folder = files("zebrafinch.yaml")
    argv = launch("--species", "tguttata", "--outputdir", "/abs/out", "--databases", "ensembl",
                  "--configfile", f"{folder}/zebrafinch.yaml")
    assert argv[argv.index("--configfile") + 1:argv.index("--config")] == [NEW_SPECIES_CONFIG, f"{folder}/zebrafinch.yaml"]
    assert ("There is no configuration for the species tguttata: the run uses your files and the configuration of "
            "--configfile") in argv


@pytest.mark.parametrize("species", ["Homo sapiens", "my/bug", "bug;ls"])
def test_species_is_one_word(tmp_path, species):
    """The species names a file and two folders, so it cannot have spaces or slashes. The scientific name has its own option."""
    assert launch_stops(tmp_path, "--species", species, "--outputdir", "out") == [
        f"--species can only have letters, numbers, underscores, dots and hyphens: {species}. The scientific name goes "
        "in --scientific_name"]


def test_scientific_name_keeps_its_space(launch, files):
    """
    The scientific name has a space. It reaches snakemake as one value with --scientific_name, and with --config
    when the pair is quoted: a quoted argument can also hold several pairs.
    """
    folder = files("genome.fa", "my.gff3")
    run = ["--species", "zebrafish", "--outputdir", "/abs/out", "--genome", f"{folder}/genome.fa", "--annotation", f"{folder}/my.gff3"]
    files_of_the_run = ["outputdir=/abs/out", f"genome={folder}/genome.fa", f"annotation={folder}/my.gff3"]
    argv = launch(*run, "--scientific_name", "Danio rerio")
    assert config_tokens(argv) == ["outputdir=/abs/out", "scientific_name=Danio rerio"] + files_of_the_run[1:]
    argv = launch(*run, "--config", "scientific_name=Danio rerio", "utrscan_chunks=4 nls_cache=False", "nls_chunks=7")
    assert config_tokens(argv) == files_of_the_run + ["scientific_name=Danio rerio", "utrscan_chunks=4", "nls_cache=False", "nls_chunks=7"]


def test_named_options_are_the_config_keys(launch, files):
    """--genome, --annotation, --isoforms and --scientific_name give snakemake the config keys that the --config form gives."""
    folder = files("genome.fa", "my.gff3", "isoforms.gtf")
    named = launch("--species", "mybug", "--outputdir", "/abs/out",
                   "--genome", f"{folder}/genome.fa", "--annotation", f"{folder}/my.gff3",
                   "--isoforms", f"{folder}/isoforms.gtf")
    with_config = launch("--species", "mybug", "--outputdir", "/abs/out", "--configfile", NEW_SPECIES_CONFIG, "--config",
                         f"genome={folder}/genome.fa", f"annotation={folder}/my.gff3",
                         f"isoforms={folder}/isoforms.gtf")
    assert config_tokens(named) == ["outputdir=/abs/out", f"genome={folder}/genome.fa",
                                    f"annotation={folder}/my.gff3", f"isoforms={folder}/isoforms.gtf"]
    assert config_tokens(named) == config_tokens(with_config)


def test_chromosome_names_is_a_config_key(launch, files):
    folder = files("names.tsv")
    argv = launch("--species", "hsapiens", "--outputdir", "/abs/out",
                  "--chromosome_names", f"{folder}/names.tsv")
    assert config_tokens(argv) == ["outputdir=/abs/out", f"chromosome_names={folder}/names.tsv"]


def test_species_is_kept_with_a_genome(launch, files):
    """A species given with --genome is used: a long-read run with only the RefSeq database of the species also needs the genome."""
    folder = files("genome.fa", "isoforms.gtf")
    argv = launch("--species", "hsapiens", "--outputdir", "/abs/out",
                  "--genome", f"{folder}/genome.fa", "--isoforms", f"{folder}/isoforms.gtf")
    assert argv[argv.index("--snakefile") + 1] == os.path.join(ISOANNOT_DIR, "config", "generic", "Snakefile_run.smk")


def test_annotation_can_be_repeated(launch, files):
    """Several --annotation files reach snakemake as one annotation value, separated by commas."""
    folder = files("genes.gff3", "isoforms.gtf", "m6A.gff3", "a.gff3", "b.gff3")
    argv = launch("--species", "hsapiens", "--outputdir", "/abs/out",
                  "--annotation", f"{folder}/genes.gff3", "--isoforms", f"{folder}/isoforms.gtf",
                  "--annotation", f"{folder}/m6A.gff3", "--annotation", f"{folder}/a.gff3,{folder}/b.gff3")
    assert config_tokens(argv) == ["outputdir=/abs/out",
                                   f"annotation={folder}/genes.gff3,{folder}/m6A.gff3,{folder}/a.gff3,{folder}/b.gff3",
                                   f"isoforms={folder}/isoforms.gtf"]


def test_relative_files_made_absolute(launch, tmp_path, files):
    """Relative --genome, --annotation and --isoforms are taken from the folder isoannot.sh is run in, like --outputdir."""
    folder = files("b.gff3")
    cwd = tmp_path / "work" / "with space"
    (cwd / "features").mkdir(parents=True)
    for name in ("genome.fa", "../genes.gff3", "features/m6A.gff3", "isoforms.gtf"):
        (cwd / name).touch()
    argv = launch("--species", "mybug", "--outputdir", "/abs/out", "--genome", "genome.fa",
                  "--annotation", "../genes.gff3", "--annotation", f"features/m6A.gff3,{folder}/b.gff3",
                  "--isoforms", "./isoforms.gtf", cwd=cwd)
    assert config_tokens(argv) == ["outputdir=/abs/out", f"genome={cwd}/genome.fa",
                                   f"annotation={cwd}/../genes.gff3,{cwd}/features/m6A.gff3,{folder}/b.gff3",
                                   f"isoforms={cwd}/./isoforms.gtf"]


@pytest.mark.parametrize("filename", ["isoforms.gtf", "isoforms.gtf.gz", "isoforms.fasta", "isoforms.txt"])
def test_isoforms_is_a_config_key(launch, files, filename):
    """--isoforms is the key isoforms whatever the name of the file: the rules read from the file what it is."""
    folder = files(filename)
    argv = launch("--species", "hsapiens", "--outputdir", "/abs/out", "--isoforms", f"{folder}/{filename}")
    assert config_tokens(argv) == ["outputdir=/abs/out", f"isoforms={folder}/{filename}"]


def launch_stops(tmp_path, *args):
    """
    Runs isoannot.sh with arguments that stop it before snakemake. Returns the lines of its message, which goes
    to the standard error and starts with ERROR.
    """
    result = subprocess.run(["bash", LAUNCHER, *args], cwd=tmp_path, capture_output=True, text=True)
    assert result.returncode == 1, result.stdout + result.stderr
    assert result.stdout == "" and result.stderr.startswith("ERROR: ")
    return result.stderr.removeprefix("ERROR: ").splitlines()


def test_species_is_required(tmp_path):
    """Every run names its species, also the one with only the files of the user."""
    for args in (["--isoforms", "isoforms.gtf"], ["--databases", "ensembl"], ["--genome", "genome.fa", "--annotation", "my.gff3"]):
        assert launch_stops(tmp_path, *args, "--outputdir", "out") == [
            "You need to provide the species with --species: hsapiens, mmusculus... or a name of your own for a species "
            "without a configuration, which runs with your files"]


def test_name_option_is_gone(tmp_path):
    """--name was replaced by --species, which names every run."""
    assert launch_stops(tmp_path, "--species", "hsapiens", "--outputdir", "out", "--name", "mybug") == [
        "isoannot.sh does not know the option: --name. Run isoannot.sh --help to see the options"]


@pytest.mark.parametrize("option", ["--isoform", "--outputidr", "--nolock", "-n", "results"])
def test_unknown_option_stops(tmp_path, option):
    """An option the launcher does not know (a typo, a snakemake option, a stray word) stops it, and is named."""
    assert launch_stops(tmp_path, "--species", "hsapiens", "--outputdir", "out", option) == [
        f"isoannot.sh does not know the option: {option}. Run isoannot.sh --help to see the options"]


@pytest.mark.parametrize("args, option", [
    (["--species", "hsapiens", "--outputdir"], "--outputdir"),
    (["--outputdir", "--species", "hsapiens"], "--outputdir"),
    (["--species", "hsapiens", "--outputdir", "out", "--cores", "--dry-run"], "--cores"),
])
def test_option_without_its_value_stops(tmp_path, args, option):
    """An option at the end of the command or followed by another option has no value: it used to take the next option as one."""
    assert launch_stops(tmp_path, *args) == [f"The option {option} needs a value. Run isoannot.sh --help to see the options"]


@pytest.mark.parametrize("value", ["ensmbl", "ensembl,ensembl", "ensembl,none", "ensembl refseq", "mytranscripts"])
def test_unknown_databases_stop(tmp_path, value):
    """--databases takes ensembl, refseq, both or none. Another value stops the launcher, which names it."""
    assert launch_stops(tmp_path, "--databases", value, "--species", "hsapiens", "--outputdir", "out") == [
        "--databases takes ensembl, refseq, both separated by a comma (ensembl,refseq) or none, and this is not one "
        f"of them: {value}"]


@pytest.mark.parametrize("value", ["ensembl", "refseq", "ensembl,refseq", "refseq,ensembl", "none"])
def test_databases_is_a_config_key(launch, value):
    """--databases reaches snakemake as the key databases, in the order given: the first one is the main database."""
    argv = launch("--species", "hsapiens", "--outputdir", "/abs/out", "--databases", value)
    assert config_tokens(argv) == ["outputdir=/abs/out", f"databases={value}"]


def test_database_option_is_gone(tmp_path):
    """--database was replaced by --isoforms (what is annotated) and --databases (which databases are used)."""
    assert launch_stops(tmp_path, "--database", "ensembl", "--species", "hsapiens", "--outputdir", "out") == [
        "isoannot.sh does not know the option: --database. Run isoannot.sh --help to see the options"]


def test_one_snakefile_for_every_run(launch, files):
    """The launcher gives the same Snakefile to every run: it finds what is annotated from the isoforms and the databases."""
    folder = files("isoforms.gtf")
    run_snakefile = os.path.join(ISOANNOT_DIR, "config", "generic", "Snakefile_run.smk")
    for args in (["--databases", "ensembl"], ["--databases", "refseq,ensembl"], ["--isoforms", f"{folder}/isoforms.gtf"]):
        argv = launch("--species", "hsapiens", "--outputdir", "/abs/out", *args)
        assert argv[argv.index("--snakefile") + 1] == run_snakefile


@pytest.mark.parametrize("option, filename", [
    ("--isoforms", "isoforms.gtf"), ("--genome", "genome.fa"), ("--annotation", "genes.gff3"),
    ("--chromosome_names", "names.tsv"),
])
def test_missing_file_stops(tmp_path, option, filename):
    """A file of the user that does not exist stops the launcher, which names the option and the file."""
    assert launch_stops(tmp_path, "--species", "hsapiens", "--outputdir", "out",
                        option, filename) == [f"The file given with {option} does not exist: {filename}"]


def test_one_missing_annotation_of_several_stops(tmp_path):
    """Each file of --annotation is checked: the ones of a repeated option and the ones separated by commas."""
    (tmp_path / "genes.gff3").touch()
    assert launch_stops(tmp_path, "--species", "hsapiens", "--outputdir", "out",
                        "--annotation", "genes.gff3,m6A.gff3") == ["The file given with --annotation does not exist: m6A.gff3"]


@pytest.mark.parametrize("args, env, expected", [
    (["--cores", "4"], {"SLURM_CPUS_PER_TASK": "32"}, "4"),
    ([], {"SLURM_CPUS_PER_TASK": "32"}, "32"),
    ([], {}, "8"),
])
def test_cores(launch, args, env, expected):
    """The cores of the run are --cores, then the CPUs of the SLURM job, then 8."""
    argv = launch("--species", "hsapiens", "--outputdir", "/abs/out", *args, **env)
    assert argv[argv.index("--cores") + 1] == expected


@pytest.mark.parametrize("cores", ["0", "all", "2.5", "-4"])
def test_cores_takes_a_whole_number(tmp_path, cores):
    assert launch_stops(tmp_path, "--species", "hsapiens", "--outputdir", "out",
                        "--cores", cores) == [f"--cores takes a whole number from 1: {cores}"]


def test_dry_run_adds_n(launch):
    """--dry-run gives snakemake -n, which lists the jobs and runs nothing. Without it there is no -n."""
    run = ["--species", "hsapiens", "--outputdir", "/abs/out"]
    assert "-n" in launch(*run, "--dry-run")
    assert "-n" not in launch(*run)


@pytest.mark.parametrize("args, value", [
    (["--skip", "go"], "go"),
    (["--skip", "go,reactome,mirna"], "go,reactome,mirna"),
    (["--skip", "GO,Reactome"], "go,reactome"),
    (["--skip", "go", "--skip", "repeatmasker"], "go,repeatmasker"),
])
def test_skip_is_a_config_key(launch, args, value):
    """--skip reaches snakemake as the key skip_layers, with the layers of every --skip joined by commas."""
    argv = launch("--species", "hsapiens", "--outputdir", "/abs/out", "--databases", "ensembl", *args)
    assert config_tokens(argv) == ["outputdir=/abs/out", "databases=ensembl", f"skip_layers={value}"]


def test_skip_stops_on_a_name_that_is_not_a_layer(tmp_path):
    assert launch_stops(tmp_path, "--species", "hsapiens", "--outputdir", "out", "--databases", "ensembl", "--skip", "go,pfam") == [
        "--skip takes the layers go, reactome, interproscan, uniprot, nls, utrscan, repeatmasker and mirna, separated by "
        "commas, and this is not one of them: pfam"]


@pytest.mark.parametrize("layer", ["exons", "junctions", "nmd"])
def test_skip_stops_on_a_layer_of_the_structure(tmp_path, layer):
    """The layers that come from SQANTI3 are always written."""
    assert launch_stops(tmp_path, "--species", "hsapiens", "--outputdir", "out", "--databases", "ensembl", "--skip", layer) == [
        f"--skip cannot leave out {layer}: the exons, junctions and nmd layers describe the structure of the isoforms "
        "and are always written"]


def test_skip_needs_a_value(tmp_path):
    lines = launch_stops(tmp_path, "--species", "hsapiens", "--outputdir", "out", "--skip", "--databases", "ensembl")
    assert len(lines) == 1 and "--skip" in lines[0]


def test_force_runs_every_job_again(launch):
    """--force is Snakemake's --forceall. Without it the option is not there."""
    run = ("--species", "hsapiens", "--outputdir", "/abs/out", "--databases", "ensembl")
    assert "--forceall" in launch(*run, "--force")
    assert "--forceall" not in launch(*run)
    assert "--forceall" not in launch(*run, "--force", "--unlock")


def test_real_run_checks_the_install(launch):
    """A run that executes jobs asks the rules to check that InterProScan is installed. A dry run does not."""
    run = ("--species", "hsapiens", "--outputdir", "/abs/out", "--databases", "ensembl")
    assert "check_install=true" in launch(*run)
    assert "check_install=true" not in launch(*run, "--dry-run")
    assert "check_install=true" not in launch(*run, "--unlock")


def test_help_prints_the_options_and_starts_nothing(launch):
    """--help needs no other option. It names every option of the launcher and does not start snakemake."""
    lines = launch("--help")
    assert lines[0] == ("Usage: isoannot.sh --species <species> --outputdir <folder> [--isoforms <file>] "
                        "[--databases <list>] [options]")
    options = {line.split()[0] for line in lines if line.startswith("  --")}
    assert options == {"--databases", "--species", "--outputdir", "--isoforms", "--annotation", "--genome", "--chromosome_names", "--scientific_name", "--skip", "--force",
                       "--shareddir", "--scratch", "--config", "--cores", "--dry-run", "--configfile", "--snakefile",
                       "--unlock", "--version", "--help"}
    assert "--snakefile" not in [line.strip() for line in lines]
    assert ("  isoannot.sh --species mybug --genome genome.fa --annotation my_annotation.gff3 \\" in lines
            and "      --isoforms isoforms.gtf --outputdir results" in lines)


def test_help_of_the_documentation_is_the_one_of_the_launcher(launch):
    """docs/Running-IsoAnnot.md shows the output of --help, and its table has every option."""
    with open(os.path.join(os.path.dirname(ISOANNOT_DIR), "docs", "Running-IsoAnnot.md")) as handle:
        page = handle.read()
    lines = launch("--help")
    assert "\n".join(lines) in page
    for option in {line.split()[0] for line in lines if line.startswith("  --")}:
        assert f"| `{option}`" in page, option


def test_named_options_plan_a_run_with_no_database(tmp_path):
    """
    The arguments the launcher builds from the named options are a run that Snakemake can plan: the snakemake
    of this test is the real one, in a dry run (--dry-run), which does not need InterProScan. Two annotation files, relative paths and the name of the species.
    """
    snakemake = os.environ.get("ISOANNOT_SNAKEMAKE") or shutil.which("snakemake")
    if not snakemake or not os.path.isfile(snakemake):
        pytest.skip("Snakemake not found (set ISOANNOT_SNAKEMAKE or put snakemake on PATH)")
    bin_dir, work_dir = tmp_path / "bin", tmp_path / "work"
    bin_dir.mkdir()
    work_dir.mkdir()
    (bin_dir / "snakemake").write_text(f'#!/bin/sh\nexec "{snakemake}" "$@"\n')
    (bin_dir / "snakemake").chmod(0o755)
    synthetic = os.path.join(ISOANNOT_DIR, "tests", "fixtures", "synthetic")
    for name in ("genome.fa", "ensembl.gtf"):
        shutil.copy(os.path.join(synthetic, name), work_dir / name)
    (work_dir / "m6A.gff3").write_text("1\tmy_exp\tm6A_site\t1100\t1100\t.\t+\t.\tID=m6A_1\n")
    result = subprocess.run(["bash", LAUNCHER, "--dry-run", "--species", "mybug", "--outputdir", "out", "--shareddir", "shared",
                             "--genome", "genome.fa", "--annotation", "ensembl.gtf", "--annotation", "m6A.gff3",
                             "--isoforms", "ensembl.gtf", "--scientific_name", "Danio rerio"], cwd=work_dir, capture_output=True, text=True,
                            env=dict(os.environ, PATH=f"{bin_dir}{os.pathsep}{os.environ['PATH']}"))
    assert result.returncode == 0, result.stdout + result.stderr
    commands = " ".join(result.stdout.split())
    assert f"custom_gene_models.py --custom_annotation {work_dir}/ensembl.gtf {work_dir}/m6A.gff3 --genome_fasta {work_dir}/genome.fa " in commands
    assert f"layer_custom_features.py --custom_annotation {work_dir}/ensembl.gtf {work_dir}/m6A.gff3 " in commands
    assert f"{work_dir}/out/data/Mybug/mybug_tappas_mytranscripts_annotation_file.gff3_mod" in commands
    # The scientific name reaches RepeatMasker as one value
    assert '-species "Danio rerio" ' in commands


def test_one_species_config_for_every_run(launch):
    """Every run of a species reads the same configuration, whatever it annotates."""
    argv = launch("--species", "mmusculus", "--outputdir", "/abs/out")
    assert argv[argv.index("--configfile") + 1] == os.path.join(ISOANNOT_DIR, "config", "species", "mmusculus.yaml")
    assert argv[argv.index("--configfile") + 2] == "--config"


def test_configfile_is_read_after_the_species_config(launch, files, tmp_path):
    """A file given with --configfile changes or adds values: snakemake gets it after the configuration of the species."""
    folder = files("mine.yaml")
    species_config = os.path.join(ISOANNOT_DIR, "config", "species", "hsapiens.yaml")
    argv = launch("--species", "hsapiens", "--outputdir", "/abs/out", "--configfile", f"{folder}/mine.yaml")
    start = argv.index("--configfile")
    assert argv[start + 1:start + 4] == [species_config, f"{folder}/mine.yaml", "--config"]
    # A relative path is taken from the folder of the launch, because snakemake works in the run folder
    (tmp_path / "work" / "mine.yaml").touch()
    argv = launch("--species", "hsapiens", "--outputdir", "/abs/out", "--configfile", "mine.yaml")
    assert argv[argv.index("--configfile") + 2] == f"{tmp_path}/work/mine.yaml"


def test_missing_configfile_stops(tmp_path):
    assert launch_stops(tmp_path, "--species", "hsapiens", "--outputdir", "out",
                        "--configfile", "mine.yaml") == ["The file given with --configfile does not exist: mine.yaml"]


def test_missing_snakefile_stops(tmp_path):
    assert launch_stops(tmp_path, "--species", "hsapiens", "--outputdir", "out", "--snakefile", "mine.smk") == [
        "The file given with --snakefile does not exist: mine.smk"]
