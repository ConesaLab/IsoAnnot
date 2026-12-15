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
    The key=value tokens isoannot.sh passed after --config, up to the next option. shared_dir is always passed
    and has its own tests, so it is left out here.
    """
    start = argv.index("--config") + 1
    end = argv.index("--directory")
    return [token for token in argv[start:end] if not token.startswith("shared_dir=")]


@pytest.mark.parametrize("config_args", [
    ["--config", "layer_go=no", "reactome=no"],
    ["--config", "layer_go=no reactome=no"],
    ["--config", "layer_go=no", "--config", "reactome=no"],
])
def test_config_keeps_every_pair(launch, config_args):
    """--config takes several key=value pairs, unquoted, quoted as one string or repeated."""
    argv = launch("--database", "ensembl", "--species", "hsapiens", "--outputdir", "/abs/out", *config_args)
    assert config_tokens(argv) == ["db=ensembl", "path_output=/abs/out", "layer_go=no", "reactome=no"]


def test_config_stops_at_next_option(launch):
    """Options after the --config pairs are still read by isoannot.sh, not passed as config."""
    argv = launch("--config", "layer_go=no", "reactome=no", "--database", "ensembl", "--species", "hsapiens",
                  "--outputdir", "/abs/out")
    assert config_tokens(argv) == ["db=ensembl", "path_output=/abs/out", "layer_go=no", "reactome=no"]
    assert argv[argv.index("--snakefile") + 1] == os.path.join(ISOANNOT_DIR, "config", "generic", "Snakefile_ensembl.smk")


@pytest.mark.parametrize("word", ["extra", "-n"])
def test_config_word_without_equals_stops(tmp_path, word):
    """Only key=value pairs are taken after --config. -n or a stray word stop the launcher, which names the word."""
    assert launch_stops(tmp_path, "--database", "ensembl", "--species", "hsapiens", "--outputdir", "out",
                        "--config", "layer_go=no", word, "reactome=no") == [
        f"--config only takes key=value pairs, and this is not one: {word}"]


def test_config_ignores_environment(launch):
    """A CONFIG variable in the environment is not added to the --config pairs."""
    argv = launch("--database", "ensembl", "--species", "hsapiens", "--outputdir", "/abs/out",
                  "--config", "layer_go=no", CONFIG="/etc/someapp.conf")
    assert config_tokens(argv) == ["db=ensembl", "path_output=/abs/out", "layer_go=no"]


@pytest.mark.parametrize("outputdir", ["results", "./results/run1", "../results"])
def test_relative_outputdir_made_absolute(launch, tmp_path, outputdir):
    """A relative --outputdir is resolved against the current folder: run_nucimport and run_repeatmasker cd."""
    argv = launch("--database", "ensembl", "--species", "hsapiens", "--outputdir", outputdir)
    assert config_tokens(argv)[1] == f"path_output={tmp_path / 'work'}/{outputdir}"


def test_relative_outputdir_with_space_in_cwd(launch, tmp_path):
    """A space in the current folder does not split path_output into two config tokens."""
    cwd = tmp_path / "work" / "with space"
    cwd.mkdir()
    argv = launch("--database", "ensembl", "--species", "hsapiens", "--outputdir", "results", cwd=cwd)
    assert config_tokens(argv) == ["db=ensembl", f"path_output={cwd}/results"]


def test_absolute_outputdir_unchanged(launch):
    """An absolute --outputdir is passed as given."""
    argv = launch("--database", "ensembl", "--species", "hsapiens", "--outputdir", "/abs/out")
    assert config_tokens(argv)[1] == "path_output=/abs/out"


def read_version():
    from IsoAnnot import __version__
    return __version__


def test_version_option_prints_the_version_and_exits(launch):
    """--version needs no database or species, and does not start snakemake."""
    assert launch("--version") == [f"IsoAnnot {read_version()}"]


def test_version_is_the_first_line_of_a_run(launch):
    """Every run starts with the version, so the log of a job says which IsoAnnot made the output."""
    argv = launch("--database", "ensembl", "--species", "hsapiens", "--outputdir", "/abs/out")
    assert argv[0] == f"IsoAnnot {read_version()}"
    assert "--snakefile" in argv


def test_version_has_three_numbers():
    """isoannot.sh reads the version with a pattern, so it has to stay in the form x.y.z (or x.y.zb1)."""
    import re
    assert re.fullmatch(r"\d+\.\d+\.\d+\w*", read_version())


def test_scratch_sets_scratch_dir(launch):
    """--scratch is passed to snakemake as scratch_dir, the folder RepeatMasker works in."""
    argv = launch("--database", "ensembl", "--species", "hsapiens", "--outputdir", "/abs/out",
                  "--scratch", "/local/scratch", "--config", "layer_go=no")
    assert config_tokens(argv) == ["db=ensembl", "path_output=/abs/out", "scratch_dir=/local/scratch", "layer_go=no"]


def test_relative_scratch_made_absolute(launch, tmp_path):
    """A relative --scratch is taken from the folder isoannot.sh is run in, like --outputdir."""
    argv = launch("--database", "ensembl", "--species", "hsapiens", "--outputdir", "/abs/out", "--scratch", "scratch")
    assert config_tokens(argv) == ["db=ensembl", "path_output=/abs/out", f"scratch_dir={tmp_path}/work/scratch"]


def test_no_scratch_no_scratch_dir(launch):
    """Without --scratch no scratch_dir is passed, so the rule uses the system's temporary folder."""
    argv = launch("--database", "ensembl", "--species", "hsapiens", "--outputdir", "/abs/out")
    assert config_tokens(argv) == ["db=ensembl", "path_output=/abs/out"]


def test_outputdir_is_required(tmp_path):
    """Without --outputdir the run would write in the install folder, so the launcher stops before snakemake."""
    result = subprocess.run(["bash", LAUNCHER, "--database", "ensembl", "--species", "hsapiens"], cwd=tmp_path,
                            capture_output=True, text=True)
    assert result.returncode == 1
    assert result.stdout.splitlines() == ["You need to provide the folder of the run with --outputdir"]


def test_snakemake_works_in_the_run_folder(launch):
    """Snakemake's records (.snakemake) go to the run folder, which is locked while the run lasts."""
    argv = launch("--database", "ensembl", "--species", "hsapiens", "--outputdir", "/abs/out")
    assert argv[argv.index("--directory") + 1] == "/abs/out"
    assert "--nolock" not in argv


def test_unlock_only_unlocks(launch):
    """--unlock removes the lock a killed run left in its folder, and starts nothing."""
    argv = launch("--database", "ensembl", "--species", "hsapiens", "--outputdir", "/abs/out", "--unlock")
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
    argv = launch("--database", "ensembl", "--species", "hsapiens", "--outputdir", "/abs/out", *args, **env)
    assert argv[argv.index("--conda-prefix") + 1] == expected


def test_relative_shareddir_made_absolute(launch, tmp_path):
    """A relative --shareddir is taken from the folder isoannot.sh is run in, like --outputdir."""
    argv = launch("--database", "ensembl", "--species", "hsapiens", "--outputdir", "/abs/out", "--shareddir", "shared")
    assert argv[argv.index("--conda-prefix") + 1] == f"{tmp_path}/work/shared/conda"


def test_shared_folder_is_passed_and_shown(launch, tmp_path):
    """The downloads go to the shared folder, and the run says where it is: it can take tens of GB."""
    argv = launch("--database", "ensembl", "--species", "hsapiens", "--outputdir", "/abs/out", "--shareddir", "/big/disk/shared")
    assert "shared_dir=/big/disk/shared" in argv
    assert "Shared folder: /big/disk/shared" in argv



def test_run_with_no_database(launch):
    """
    --database mytranscripts --species custom is the run with no database: the launcher finds its
    configuration, and passes the genome, the custom annotation and the isoforms of the user.
    """
    argv = launch("--database", "mytranscripts", "--species", "custom", "--outputdir", "/abs/out", "--config",
                  "genome_fasta=/abs/genome.fa", "custom_annotation=/abs/my.gff3", "gtf_cdna=/abs/isoforms.gtf",
                  "species_name=mybug")
    assert argv[argv.index("--snakefile") + 1] == os.path.join(ISOANNOT_DIR, "config", "generic", "Snakefile_mytranscripts.smk")
    assert argv[argv.index("--configfile") + 1] == os.path.join(ISOANNOT_DIR, "config", "species", "custom.yaml")
    assert config_tokens(argv) == ["db=mytranscripts", "path_output=/abs/out", "genome_fasta=/abs/genome.fa",
                                   "custom_annotation=/abs/my.gff3", "gtf_cdna=/abs/isoforms.gtf", "species_name=mybug"]


def test_named_options_are_the_config_keys(launch, files):
    """--genome, --annotation, --isoforms and --name give snakemake the config keys that the old --config form gives."""
    folder = files("genome.fa", "my.gff3", "isoforms.gtf")
    named = launch("--database", "mytranscripts", "--species", "custom", "--outputdir", "/abs/out",
                   "--genome", f"{folder}/genome.fa", "--annotation", f"{folder}/my.gff3",
                   "--isoforms", f"{folder}/isoforms.gtf", "--name", "mybug")
    with_config = launch("--database", "mytranscripts", "--species", "custom", "--outputdir", "/abs/out", "--config",
                         f"genome_fasta={folder}/genome.fa", f"custom_annotation={folder}/my.gff3",
                         f"gtf_cdna={folder}/isoforms.gtf", "species_name=mybug", "prefix=Mybug")
    assert config_tokens(named) == ["db=mytranscripts", "path_output=/abs/out", f"genome_fasta={folder}/genome.fa",
                                    f"custom_annotation={folder}/my.gff3", f"gtf_cdna={folder}/isoforms.gtf",
                                    "species_name=mybug", "prefix=Mybug"]
    assert named == with_config


def test_chromosome_names_is_a_config_key(launch, files):
    folder = files("names.tsv")
    argv = launch("--database", "ensembl", "--species", "hsapiens", "--outputdir", "/abs/out",
                  "--chromosome_names", f"{folder}/names.tsv")
    assert config_tokens(argv) == ["db=ensembl", "path_output=/abs/out", f"chromosome_names={folder}/names.tsv"]


def test_genome_without_species_is_the_run_with_no_database(launch, files):
    """--database mytranscripts with --genome and no --species uses the configuration of --species custom."""
    folder = files("genome.fa", "my.gff3", "isoforms.gtf")
    argv = launch("--database", "mytranscripts", "--outputdir", "/abs/out", "--genome", f"{folder}/genome.fa",
                  "--annotation", f"{folder}/my.gff3", "--isoforms", f"{folder}/isoforms.gtf")
    assert argv[argv.index("--snakefile") + 1] == os.path.join(ISOANNOT_DIR, "config", "generic", "Snakefile_mytranscripts.smk")
    assert argv[argv.index("--configfile") + 1] == os.path.join(ISOANNOT_DIR, "config", "species", "custom.yaml")
    assert config_tokens(argv) == ["db=mytranscripts", "path_output=/abs/out", f"genome_fasta={folder}/genome.fa",
                                   f"custom_annotation={folder}/my.gff3", f"gtf_cdna={folder}/isoforms.gtf"]


def test_species_is_kept_with_a_genome(launch, files):
    """A species given with --genome is used: a long-read run with only the RefSeq database of the species also needs the genome."""
    folder = files("genome.fa", "isoforms.gtf")
    argv = launch("--database", "mytranscripts", "--species", "hsapiens", "--outputdir", "/abs/out",
                  "--genome", f"{folder}/genome.fa", "--isoforms", f"{folder}/isoforms.gtf")
    assert argv[argv.index("--snakefile") + 1] == os.path.join(ISOANNOT_DIR, "config", "generic", "Snakefile_mytranscripts.smk")


def test_annotation_can_be_repeated(launch, files):
    """Several --annotation files reach snakemake as one custom_annotation value, separated by commas."""
    folder = files("genes.gff3", "isoforms.gtf", "m6A.gff3", "a.gff3", "b.gff3")
    argv = launch("--database", "mytranscripts", "--species", "hsapiens", "--outputdir", "/abs/out",
                  "--annotation", f"{folder}/genes.gff3", "--isoforms", f"{folder}/isoforms.gtf",
                  "--annotation", f"{folder}/m6A.gff3", "--annotation", f"{folder}/a.gff3,{folder}/b.gff3")
    assert config_tokens(argv) == ["db=mytranscripts", "path_output=/abs/out",
                                   f"custom_annotation={folder}/genes.gff3,{folder}/m6A.gff3,{folder}/a.gff3,{folder}/b.gff3",
                                   f"gtf_cdna={folder}/isoforms.gtf"]


def test_relative_files_made_absolute(launch, tmp_path, files):
    """Relative --genome, --annotation and --isoforms are taken from the folder isoannot.sh is run in, like --outputdir."""
    folder = files("b.gff3")
    cwd = tmp_path / "work" / "with space"
    (cwd / "features").mkdir(parents=True)
    for name in ("genome.fa", "../genes.gff3", "features/m6A.gff3", "isoforms.gtf"):
        (cwd / name).touch()
    argv = launch("--database", "mytranscripts", "--outputdir", "/abs/out", "--genome", "genome.fa",
                  "--annotation", "../genes.gff3", "--annotation", f"features/m6A.gff3,{folder}/b.gff3",
                  "--isoforms", "./isoforms.gtf", cwd=cwd)
    assert config_tokens(argv) == ["db=mytranscripts", "path_output=/abs/out", f"genome_fasta={cwd}/genome.fa",
                                   f"custom_annotation={cwd}/../genes.gff3,{cwd}/features/m6A.gff3,{folder}/b.gff3",
                                   f"gtf_cdna={cwd}/./isoforms.gtf"]


@pytest.mark.parametrize("filename, key", [
    ("isoforms.gtf", "gtf_cdna"), ("isoforms.GTF", "gtf_cdna"), ("my.isoforms.gtf", "gtf_cdna"),
    ("isoforms.gtf.gz", "gtf_cdna"),
    ("isoforms.fa", "fasta_cdna"), ("isoforms.fasta", "fasta_cdna"), ("isoforms.fna", "fasta_cdna"),
    ("isoforms.fas", "fasta_cdna"),
])
def test_isoforms_key_from_the_file_name(launch, files, filename, key):
    """--isoforms is gtf_cdna or fasta_cdna by the extension of the file. A GTF can be gzipped."""
    folder = files(filename)
    argv = launch("--database", "mytranscripts", "--species", "hsapiens", "--outputdir", "/abs/out", "--isoforms", f"{folder}/{filename}")
    assert config_tokens(argv) == ["db=mytranscripts", "path_output=/abs/out", f"{key}={folder}/{filename}"]


def launch_stops(tmp_path, *args):
    """Runs isoannot.sh with arguments that stop it before snakemake. Returns its output lines."""
    result = subprocess.run(["bash", LAUNCHER, *args], cwd=tmp_path, capture_output=True, text=True)
    assert result.returncode == 1, result.stdout + result.stderr
    return result.stdout.splitlines()


def test_isoforms_of_an_unknown_type_stop(tmp_path):
    """A name that does not say whether the file is a GTF or a FASTA stops the launcher, which says how to give it."""
    assert launch_stops(tmp_path, "--database", "mytranscripts", "--species", "hsapiens", "--outputdir", "out",
                        "--isoforms", "isoforms.txt") == [
        "--isoforms takes a GTF (.gtf) or a FASTA (.fa, .fasta, .fna, .fas), and the name of isoforms.txt does not say "
        "which one it is. Rename it, or give it with --config gtf_cdna=<file> or --config fasta_cdna=<file>"]


def test_gzipped_fasta_isoforms_stop(tmp_path):
    """SQANTI3 stops on a gzipped FASTA (\"is not a FASTA file\"), so the launcher says it before the run starts."""
    assert launch_stops(tmp_path, "--database", "mytranscripts", "--species", "hsapiens", "--outputdir", "out",
                        "--isoforms", "isoforms.fasta.gz") == [
        "--isoforms takes a FASTA that is not gzipped, because SQANTI3 does not read a gzipped one. Decompress it first: "
        "gunzip -k isoforms.fasta.gz"]


def test_name_is_for_a_run_with_no_database(tmp_path):
    """--name would rename the folders of a species that has a configuration, so it is only taken with --species custom."""
    assert launch_stops(tmp_path, "--database", "mytranscripts", "--species", "hsapiens", "--outputdir", "out",
                        "--isoforms", "isoforms.gtf", "--name", "mybug") == [
        "--name is for a run without databases (--species custom). A run of --species hsapiens takes its names from "
        "its configuration"]
    assert launch_stops(tmp_path, "--database", "mytranscripts", "--outputdir", "out", "--genome", "genome.fa",
                        "--name", "my bug") == ["--name can only have letters, numbers, underscores, dots and hyphens: my bug"]


def test_species_is_still_required_without_a_genome(tmp_path):
    """Only --database mytranscripts with --genome runs without --species."""
    for args in (["--database", "mytranscripts", "--isoforms", "isoforms.gtf"], ["--database", "ensembl", "--genome", "genome.fa"]):
        assert launch_stops(tmp_path, *args, "--outputdir", "out") == [
            "You need to provide the species name, ie: hsapiens, mmusculus..."]


@pytest.mark.parametrize("option", ["--isoform", "--outputidr", "--nolock", "-n", "results"])
def test_unknown_option_stops(tmp_path, option):
    """An option the launcher does not know (a typo, a snakemake option, a stray word) stops it, and is named."""
    assert launch_stops(tmp_path, "--database", "ensembl", "--species", "hsapiens", "--outputdir", "out", option) == [
        f"isoannot.sh does not know the option: {option}. Run isoannot.sh --help to see the options"]


@pytest.mark.parametrize("args, option", [
    (["--database", "ensembl", "--species", "hsapiens", "--outputdir"], "--outputdir"),
    (["--database", "ensembl", "--outputdir", "--species", "hsapiens"], "--outputdir"),
    (["--database", "ensembl", "--species", "hsapiens", "--outputdir", "out", "--cores", "--dry-run"], "--cores"),
])
def test_option_without_its_value_stops(tmp_path, args, option):
    """An option at the end of the command or followed by another option has no value: it used to take the next option as one."""
    assert launch_stops(tmp_path, *args) == [f"The option {option} needs a value. Run isoannot.sh --help to see the options"]


def test_unknown_database_stops(tmp_path):
    """--database only takes the three modes: another value used to end in a message about the species."""
    assert launch_stops(tmp_path, "--database", "ensmbl", "--species", "hsapiens", "--outputdir", "out") == [
        "--database takes ensembl, refseq or mytranscripts, and this is not one of them: ensmbl"]


@pytest.mark.parametrize("option, filename", [
    ("--isoforms", "isoforms.gtf"), ("--genome", "genome.fa"), ("--annotation", "genes.gff3"),
    ("--chromosome_names", "names.tsv"),
])
def test_missing_file_stops(tmp_path, option, filename):
    """A file of the user that does not exist stops the launcher, which names the option and the file."""
    assert launch_stops(tmp_path, "--database", "mytranscripts", "--species", "hsapiens", "--outputdir", "out",
                        option, filename) == [f"The file given with {option} does not exist: {filename}"]


def test_one_missing_annotation_of_several_stops(tmp_path):
    """Each file of --annotation is checked: the ones of a repeated option and the ones separated by commas."""
    (tmp_path / "genes.gff3").touch()
    assert launch_stops(tmp_path, "--database", "mytranscripts", "--species", "hsapiens", "--outputdir", "out",
                        "--annotation", "genes.gff3,m6A.gff3") == ["The file given with --annotation does not exist: m6A.gff3"]


@pytest.mark.parametrize("args, env, expected", [
    (["--cores", "4"], {"SLURM_CPUS_PER_TASK": "32"}, "4"),
    ([], {"SLURM_CPUS_PER_TASK": "32"}, "32"),
    ([], {}, "8"),
])
def test_cores(launch, args, env, expected):
    """The cores of the run are --cores, then the CPUs of the SLURM job, then 8."""
    argv = launch("--database", "ensembl", "--species", "hsapiens", "--outputdir", "/abs/out", *args, **env)
    assert argv[argv.index("--cores") + 1] == expected


@pytest.mark.parametrize("cores", ["0", "all", "2.5", "-4"])
def test_cores_takes_a_whole_number(tmp_path, cores):
    assert launch_stops(tmp_path, "--database", "ensembl", "--species", "hsapiens", "--outputdir", "out",
                        "--cores", cores) == [f"--cores takes a whole number from 1: {cores}"]


def test_dry_run_adds_n(launch):
    """--dry-run gives snakemake -n, which lists the jobs and runs nothing. Without it there is no -n."""
    run = ["--database", "ensembl", "--species", "hsapiens", "--outputdir", "/abs/out"]
    assert "-n" in launch(*run, "--dry-run")
    assert "-n" not in launch(*run)


def test_help_prints_the_options_and_starts_nothing(launch):
    """--help needs no other option. It names every option of the launcher and does not start snakemake."""
    lines = launch("--help")
    assert lines[0] == ("Usage: isoannot.sh --database <ensembl|refseq|mytranscripts> --species <species> "
                        "--outputdir <folder> [options]")
    options = {line.split()[0] for line in lines if line.startswith("  --")}
    assert options == {"--database", "--species", "--outputdir", "--isoforms", "--annotation", "--genome", "--chromosome_names", "--name",
                       "--shareddir", "--scratch", "--config", "--cores", "--dry-run", "--configfile", "--snakefile",
                       "--unlock", "--version", "--help"}
    assert "--snakefile" not in [line.strip() for line in lines]
    assert ("  isoannot.sh --database mytranscripts --outputdir results --genome genome.fa \\" in lines
            and "      --annotation my_annotation.gff3 --isoforms isoforms.gtf --name mybug" in lines)


def test_named_options_plan_a_run_with_no_database(tmp_path):
    """
    The arguments the launcher builds from the named options are a run that Snakemake can plan: the snakemake
    of this test is the real one with -n added. Two annotation files, relative paths and the name of the species.
    """
    snakemake = os.environ.get("ISOANNOT_SNAKEMAKE") or shutil.which("snakemake")
    if not snakemake or not os.path.isfile(snakemake):
        pytest.skip("Snakemake not found (set ISOANNOT_SNAKEMAKE or put snakemake on PATH)")
    bin_dir, work_dir = tmp_path / "bin", tmp_path / "work"
    bin_dir.mkdir()
    work_dir.mkdir()
    (bin_dir / "snakemake").write_text(f'#!/bin/sh\nexec "{snakemake}" -n "$@"\n')
    (bin_dir / "snakemake").chmod(0o755)
    synthetic = os.path.join(ISOANNOT_DIR, "tests", "fixtures", "synthetic")
    for name in ("genome.fa", "ensembl.gtf"):
        shutil.copy(os.path.join(synthetic, name), work_dir / name)
    (work_dir / "m6A.gff3").write_text("1\tmy_exp\tm6A_site\t1100\t1100\t.\t+\t.\tID=m6A_1\n")
    result = subprocess.run(["bash", LAUNCHER, "--database", "mytranscripts", "--outputdir", "out", "--shareddir", "shared",
                             "--genome", "genome.fa", "--annotation", "ensembl.gtf", "--annotation", "m6A.gff3",
                             "--isoforms", "ensembl.gtf", "--name", "mybug"], cwd=work_dir, capture_output=True, text=True,
                            env=dict(os.environ, PATH=f"{bin_dir}{os.pathsep}{os.environ['PATH']}"))
    assert result.returncode == 0, result.stdout + result.stderr
    commands = " ".join(result.stdout.split())
    assert f"custom_gene_models.py --custom_annotation {work_dir}/ensembl.gtf {work_dir}/m6A.gff3 --genome_fasta {work_dir}/genome.fa " in commands
    assert f"layer_custom_features.py --custom_annotation {work_dir}/ensembl.gtf {work_dir}/m6A.gff3 " in commands
    assert f"{work_dir}/out/data/Mybug/mybug_tappas_mytranscripts_annotation_file.gff3_mod" in commands


@pytest.mark.parametrize("database", ["ensembl", "refseq", "mytranscripts"])
def test_one_species_config_for_the_three_modes(launch, database):
    """The three modes read the same configuration of the species, each with the Snakefile of its mode."""
    argv = launch("--database", database, "--species", "mmusculus", "--outputdir", "/abs/out")
    assert argv[argv.index("--snakefile") + 1] == os.path.join(ISOANNOT_DIR, "config", "generic", f"Snakefile_{database}.smk")
    assert argv[argv.index("--configfile") + 1] == os.path.join(ISOANNOT_DIR, "config", "species", "mmusculus.yaml")
    assert argv[argv.index("--configfile") + 2] == "--config"


def test_configfile_is_read_after_the_species_config(launch, files, tmp_path):
    """A file given with --configfile changes or adds values: snakemake gets it after the configuration of the species."""
    folder = files("mine.yaml")
    species_config = os.path.join(ISOANNOT_DIR, "config", "species", "hsapiens.yaml")
    argv = launch("--database", "ensembl", "--species", "hsapiens", "--outputdir", "/abs/out", "--configfile", f"{folder}/mine.yaml")
    start = argv.index("--configfile")
    assert argv[start + 1:start + 4] == [species_config, f"{folder}/mine.yaml", "--config"]
    # A relative path is taken from the folder of the launch, because snakemake works in the run folder
    (tmp_path / "work" / "mine.yaml").touch()
    argv = launch("--database", "ensembl", "--species", "hsapiens", "--outputdir", "/abs/out", "--configfile", "mine.yaml")
    assert argv[argv.index("--configfile") + 2] == f"{tmp_path}/work/mine.yaml"


def test_missing_configfile_stops(tmp_path):
    assert launch_stops(tmp_path, "--database", "ensembl", "--species", "hsapiens", "--outputdir", "out",
                        "--configfile", "mine.yaml") == ["The file given with --configfile does not exist: mine.yaml"]


def test_unknown_species_stops(tmp_path):
    assert launch_stops(tmp_path, "--database", "ensembl", "--species", "hsapeins", "--outputdir", "out") == [
        "The snakefile or configfile requested do not exist. Please, make sure that you are using a supported species."]
