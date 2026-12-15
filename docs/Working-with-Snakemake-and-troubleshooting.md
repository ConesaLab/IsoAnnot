### Table of contents:

* <a href="#snakemake">Working with Snakemake</a>

    * <a href="#unlock">Unlocking the working directory</a>

    * <a href="#resume">Resuming interrupted runs</a>

    * <a href="#dryrun">Dry run (preview)</a>

    * <a href="#force">Force re-run</a>

    * <a href="#cores">Adjusting CPU cores</a>

    * <a href="#options">Common Snakemake options</a>

* <a href="#troubleshooting">Troubleshooting</a>

______________________________________________________________________

<a name="snakemake"></a>

## Working with Snakemake

IsoAnnot uses Snakemake for workflow management. Here are common Snakemake operations:

<a name="unlock"></a>

### Unlocking the working directory

While a run lasts, its folder is locked, so a second run started in the same folder by mistake stops at once instead of overwriting the files of the first. A run that was killed (a cluster time limit, a crash) leaves the lock behind. Remove it with `--unlock`, with the same options as the run, and then start the run again:

```bash
./isoannot.sh \
    --species <species> \
    --databases <databases> \
    --outputdir <run folder> \
    --unlock
./isoannot.sh \
    --species <species> \
    --databases <databases> \
    --outputdir <run folder>
```

<a name="resume"></a>

### Resuming interrupted runs

If execution stops, IsoAnnot will automatically resume from the last completed step on the next run. Completed steps are not re-executed. To run every step again in the same folder, add `--force`.

<a name="dryrun"></a>

### Dry run (preview)

To see which steps will be executed without running them, add `--dry-run` to the command:

```bash
./isoannot.sh --species hsapiens --databases ensembl --outputdir results --dry-run
```

No job is run and nothing is downloaded: only the run folder is created, with Snakemake's own records. The configuration is checked as in a real run, except that InterProScan does not have to be installed. Launch the same command without `--dry-run` to execute normally.

<a name="force"></a>

### Force re-run

To force IsoAnnot to re-execute all steps:

1. Edit the last line of `IsoAnnot/isoannot.sh` and add `-F`:
    ```bash
    exec snakemake ... -F
    ```

2. Run the pipeline

3. Remove `-F` for subsequent runs

<a name="cores"></a>

### Adjusting CPU cores

To change the number of CPU cores used, add `--cores` to the command:

```bash
./isoannot.sh --species hsapiens --databases ensembl --outputdir results --cores 16
```

Without `--cores`, a SLURM job uses its CPUs (`SLURM_CPUS_PER_TASK`), and a run outside SLURM uses 8.

<a name="options"></a>

### Common Snakemake options

Add these to the last line of `isoannot.sh` after the existing parameters:

| Option | Description |
|--------|-------------|
| `-n` | Show what would be done without executing (already an option: `--dry-run`) |
| `-F` or `--force` | Force re-execution of all steps |
| `--cores N` | Use N CPU cores (already an option: `--cores`) |
| `-p` | Print shell commands (already included) |
| `--rerun-incomplete` | Re-run incomplete jobs (already included) |

<a name="troubleshooting"></a>

## Troubleshooting

**Problem**: "There is no configuration for the species ..."

- **Solution**: Check the name given with `--species` against the files of `config/species/`. A species without a file there runs with your own files (`--genome` and `--annotation`) or with a configuration of your own (`--configfile`). See [A species without a configuration](Configuration-files.md#new)

**Problem**: "The configuration has keys that IsoAnnot does not know" or "The configuration of the run has ... problems"

- **Solution**: The message names each key or value and what it has to be. The keys are listed in [Every configuration key](Configuration-files.md#parameters), and the keys of v0.9.3 that changed their name in the [version history](Version-history.md)

**Problem**: InterProScan not found

- **Solution**: Run `./InterproScan_install.sh` (see [InterProScan](Dependencies-and-installation.md#interproscan)) or verify `interproscan_path` in `config/generic/config.yaml`. A run that is not a dry run checks it before any job. To run without InterProScan, leave its layer out with `--skip interproscan`. `./InterproScan_install.sh --check` lists what is missing from an install

**Problem**: "No match of MOBIDB_LITE in ... proteins" (or of another analysis) in `logs/<Prefix>/<db>/parse_interproscan.log`

- **Solution**: InterProScan ended without error, but one of its analyses gave no result at all. With 1000 proteins or more IsoAnnot takes it as a failed analysis and stops; with fewer it is a warning, because a few proteins may really have no match. Look for errors in `run_interproscan.log`, check the install with `./InterproScan_install.sh --check`, and run InterProScan on a few proteins on the same computer

**Problem**: "Analysis SignalP_EUK does not exist or is deactivated" (or TMHMM) in `run_interproscan.log`

- **Solution**: SignalP or TMHMM are not installed inside InterProScan. Install InterProScan again with the installation script, which adds them

**Problem**: "CHROMOSOME CONSISTENCY ERROR" in `logs/<Prefix>/check_chromosomes.log`

- **Solution**: More than half of the transcripts of your GTF are on sequences that the genome of the run does not have. If the GTF names the chromosomes in a way of its own, give the table of names with `--chromosome_names` (see [Chromosome names](Chromosome-names.md)). Otherwise, build the isoforms on the genome of the run

**Problem**: Out of memory errors

- **Solution**: Increase available RAM or reduce the number of cores used

**Problem**: Download errors for database files

- **Solution**: Check internet connection and verify URLs in config file are current

**Problem**: Snakemake directory locked

- **Solution**: Run `isoannot.sh` with `--unlock` (see [Unlocking the working directory](#unlock))
