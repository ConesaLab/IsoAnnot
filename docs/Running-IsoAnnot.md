### Table of contents:

* <a href="#run">How to run IsoAnnot</a>

    * <a href="#basic">Basic usage</a>

    * <a href="#example_ensembl">Example: Ensembl reference annotation</a>

    * <a href="#example_mytranscripts">Example: using custom transcripts</a>

* <a href="#parameters">Command-line parameters</a>

* <a href="#shared">The shared folder</a>

* <a href="#record">Record of the run</a>

______________________________________________________________________

<a name="run"></a>

## How to run IsoAnnot

IsoAnnot works by gathering information from multiple sources, merging them, and generating a final GFF3 annotation file.

<a name="basic"></a>

### Basic usage

The basic command structure is:

```bash
cd IsoAnnot
./isoannot.sh --database <database_option> --species <species_name> --outputdir <folder> [options]
```

`./isoannot.sh --help` lists every option.

**Required parameters:**

- `--database`: Database source (`ensembl`, `refseq`, or `mytranscripts`)
- `--species`: Species code in lowercase (first letter of genus + species, e.g., `hsapiens` for *Homo sapiens*)
- `--outputdir`: Folder of the run. The results, the logs and Snakemake's own records go there, and nothing is written in the IsoAnnot install folder. Use one folder per run. A relative path is taken from the folder you run `isoannot.sh` in.

**Your own files** (if a relative path is taken from the folder you run `isoannot.sh` in):

- `--isoforms`: Your isoforms in `mytranscripts` mode, as a GTF (`.gtf`, also gzipped as `.gtf.gz`) or a FASTA (`.fa`, `.fasta`, `.fna`, `.fas`, not gzipped). IsoAnnot knows which one it is from the name of the file.
- `--annotation`: Your own annotation, a GFF3 or a GTF with gene models, features of your own or both (see [Using your own annotation as a reference](Using-your-own-annotation-as-a-reference.md) and [Adding your own features](Adding-your-own-features.md)). Repeat the option to give several files.
- `--genome`: The genome FASTA of a run without the Ensembl database (see [Running without Ensembl and RefSeq](Using-your-own-annotation-as-a-reference.md#nodb)). With `--database mytranscripts` and `--genome`, `--species` is not needed.
- `--chromosome_names`: A table of chromosome names, for inputs that name the chromosomes in another way than the genome (see [Chromosome names](Chromosome-names.md)).
- `--name`: A name for the species of a run without databases.

**Optional parameter:**

- `--shareddir`: Folder with what every run can reuse: the downloaded reference files, RepeatMasker, the NucImport cache and the conda environments. By default, the folder in the `ISOANNOT_SHARED` environment variable, or `~/.isoannot/`. See [The shared folder](#shared).
- `--unlock`: Remove the lock that a killed run left in its folder, and stop (see [Unlocking the working directory](Working-with-Snakemake-and-troubleshooting.md#unlock)).
- `--cores`: Number of cores of the run. By default, the CPUs of the SLURM job (`SLURM_CPUS_PER_TASK`), or 8 outside SLURM.
- `--dry-run`: List the jobs of the run and stop. No job is run and nothing is downloaded (only the run folder is created, with Snakemake's own records), so it is a quick way to check a command before a long run.
- `--scratch`: Folder on a local disk where RepeatMasker works. By default, the system's temporary folder. On a cluster, give the local disk of the compute nodes (see [note 5](Configuration-files.md#note5)).
- `--config`: Additional configuration options, as `key=value` pairs. The five options above can also be given this way, with absolute paths: `--isoforms` is `gtf_cdna=` or `fasta_cdna=`, `--annotation` is `custom_annotation=` (several files separated by commas), `--genome` is `genome_fasta=`, `--chromosome_names` is `chromosome_names=`, and `--name mybug` is `species_name=mybug prefix=Mybug`.

**Supported databases:**

- `ensembl` - Ensembl database reference files
- `refseq` - RefSeq (NCBI) database reference files  
- `mytranscripts` - Your own custom transcript files (e.g., from PacBio sequencing)

Both ensembl and refseq will automatically download all required files. The "mytranscripts" option is designed for custom transcript files. A run does not need both databases: see [Running with one database](Using-your-own-annotation-as-a-reference.md#onedb).

<a name="example_ensembl"></a>

### Example: Ensembl reference annotation

To generate *Homo sapiens* reference annotation from Ensembl:

```bash
cd IsoAnnot
./isoannot.sh \
    --database ensembl \
    --species hsapiens \
    --outputdir isoannot_results
```

**Output location**: `isoannot_results/data/Hsapiens/human_tappas_ensembl_annotation_file.gff3`

<a name="example_mytranscripts"></a>

### Example: using custom transcripts

To annotate your own transcripts (e.g., from PacBio sequencing):

```bash
cd IsoAnnot
./isoannot.sh \
    --database mytranscripts \
    --species stuberosum \
    --outputdir isoannot_results \
    --isoforms /path/to/my/fasta/potato.fasta
```

This example annotates potato (*Solanum tuberosum*) transcripts from a custom FASTA file. `--isoforms potato.fasta` is the same as `--config fasta_cdna=/path/to/my/fasta/potato.fasta`, and a GTF given with `--isoforms` is the same as `--config gtf_cdna=...`.

<a name="parameters"></a>

## Command-line parameters

| Parameter | Description | Required | Values |
|-----------|-------------|----------|--------|
| `--database` | Database source | Yes | `ensembl`, `refseq`, `mytranscripts` |
| `--species` | Species identifier | Yes, except with `--database mytranscripts` and `--genome` | Lowercase species code (e.g., `hsapiens`, `mmusculus`), or `custom` for a run without databases |
| `--outputdir`| Folder of the run | Yes | Path to directory, one per run. A relative path is taken from the current folder |
| `--shareddir` | Folder shared by the runs (downloads, tools, conda environments) | No | Path to directory (`$ISOANNOT_SHARED`, or `~/.isoannot/` by default) |
| `--unlock` | Remove the lock of the run folder and stop | No | No value |
| `--scratch` | Folder RepeatMasker works in | No | Path to a folder on a local disk (the system's temporary folder by default). See [note 5](Configuration-files.md#note5) |
| `--isoforms` | Your isoforms (`mytranscripts`). Sets `gtf_cdna` or `fasta_cdna` | With `mytranscripts`* | A GTF (`.gtf`, `.gtf.gz`) or a FASTA (`.fa`, `.fasta`, `.fna`, `.fas`, not gzipped) |
| `--annotation` | Your own annotation: gene models, features or both. Sets `custom_annotation` | No (yes without databases) | A GFF3 or a GTF. Repeat the option for several files |
| `--genome` | Genome of a run without the Ensembl database. Sets `genome_fasta` | Without Ensembl | A FASTA, not gzipped |
| `--chromosome_names` | Table of the other names of each chromosome of the genome. Sets `chromosome_names` | No | A tab-separated table, one chromosome per row. See [Chromosome names](Chromosome-names.md) |
| `--name` | Name of the species of a run without databases. Sets `species_name` and `prefix` | No | Letters, numbers, `_`, `.` and `-` (`custom` by default) |
| `--cores` | Number of cores of the run | No | A whole number (`$SLURM_CPUS_PER_TASK`, or 8 by default) |
| `--dry-run` | List the jobs of the run and stop | No | No value |
| `--config` | Override config values | No | `key=value` pairs. A key that IsoAnnot does not know stops the run |
| `--configfile` | Custom config file path | No | Path to YAML file |
| `--snakefile` | Custom snakefile path | No | Path to Snakefile |
| `--version` | Print the IsoAnnot version and exit. Every run also prints it as its first line | No | |
| `--help` | Print the options and exit | No | |

*Or the same file with `--config gtf_cdna=...` or `--config fasta_cdna=...`

IsoAnnot stops before the run starts, and says what it did not expect, when the command has an option it does not know, an option without its value, a file that does not exist or a configuration key that is not one of the [configuration parameters](Configuration-files.md#parameters).

<details>
  <summary>Output of <code>./isoannot.sh --help</code></summary>

```bash
Usage: isoannot.sh --database <ensembl|refseq|mytranscripts> --species <species> --outputdir <folder> [options]

  --database <name>     ensembl or refseq: annotate the reference transcripts of the species.
                        mytranscripts: annotate your own isoforms (long reads)
  --species <name>      Species of a configuration in config/<database>/: hsapiens, mmusculus...
                        Not needed for a run without databases (--database mytranscripts with --genome)
  --outputdir <folder>  Folder of the run, one per run

Your own files. A relative path is taken from the folder you launch from:
  --isoforms <file>     Your isoforms (mytranscripts), as a GTF (.gtf, .gtf.gz) or a FASTA (.fa, .fasta,
                        .fna, .fas), not gzipped
  --annotation <file>   Your annotation, a GFF3 or a GTF with gene models, features of your own or both.
                        Repeat the option to give several files
  --genome <fasta>      Genome FASTA of a run without the Ensembl database, not gzipped
  --chromosome_names <table>
                        Table of chromosome names, for inputs that name the chromosomes in another way
                        than the genome: one chromosome per row, all its names in tab-separated columns
  --name <name>         Name of the species of a run without databases: it names the output file and
                        the folders of the run (custom by default)

Other options:
  --shareddir <folder>  Folder shared by the runs: downloads, tools and conda environments
                        ($ISOANNOT_SHARED, or ~/.isoannot by default)
  --scratch <folder>    Folder on a local disk where RepeatMasker works
  --config key=value... Configuration values, for example layer_go=no. The options above can also be
                        given this way: gtf_cdna= or fasta_cdna= (--isoforms), custom_annotation=
                        (--annotation, several files separated by commas), genome_fasta= (--genome),
                        chromosome_names= (--chromosome_names),
                        species_name= and prefix= (--name)
  --cores <number>      Number of cores of the run ($SLURM_CPUS_PER_TASK, or 8 by default)
  --dry-run             List the jobs of the run and stop: no job is run
  --configfile <file>   Configuration file, instead of the one of the species
  --snakefile <file>    Snakefile, instead of the one of the species
  --unlock              Remove the lock that a killed run left in its folder, and stop
  --version             Print the version and exit
  --help                Print this help and exit

Examples:
  isoannot.sh --database ensembl --species hsapiens --outputdir results
  isoannot.sh --database mytranscripts --species hsapiens --outputdir results --isoforms isoforms.gtf
  isoannot.sh --database mytranscripts --outputdir results --genome genome.fa \
      --annotation my_annotation.gff3 --isoforms isoforms.gtf --name mybug
```

</details><br>

**Species code format**: Write species codes in lowercase using only the first letter of the genus followed by the full species name. Examples:

- *Homo sapiens* → `hsapiens`
- *Mus musculus* → `mmusculus`
- *Drosophila melanogaster* → `dmelanogaster`
- *Solanum tuberosum* → `stuberosum`

<a name="shared"></a>

## The shared folder

The files that do not depend on the run are kept in the shared folder (`--shareddir`, `~/.isoannot/` by default), so a run in a new folder does not download them again. Every run prints the folder it uses in its first lines (`Shared folder: ...`).

```
<shared_dir>/
├── references/
│   ├── <Prefix>/                         # One folder per species, e.g. Hsapiens/
│   │   ├── ensembl-115/                  # Genome, GTF and proteins of Ensembl release 115
│   │   ├── refseq-GCF_000001405.40/      # RefSeq GTF, proteins and chromosome table
│   │   ├── uniprot/
│   │   ├── mirwalk/
│   │   └── biomart-e115/                 # BioMart table of Ensembl release 115
│   ├── pfam/
│   └── reactome/
├── tools/
│   ├── dfam-4.0/                         # Dfam and the species libraries of RepeatMasker
│   └── repeatmasker-4.2.6/
├── nucimport_cache/                      # NucImport results, reused for proteins that were already predicted
└── conda/                                # Conda environments
```

- **Folder names**: a folder is named after its source and the release found in the address of the download (`release-115`, `GCF_000001405.40`, `Dfam_4.0`), so two releases are kept side by side. UniProt, miRWalk, Pfam and Reactome have no release in their address, and their folder has no release.
- **`downloaded_from.tsv`**: each folder has this table, with one line per downloaded file: the file, the address it came from and the day it was downloaded.
- **Updating a reference**: a file that is in the shared folder is not downloaded again. For the sources without a release, IsoAnnot keeps using the files of the first download. To get the current ones, delete their folder (for example `references/Hsapiens/uniprot/`). The `isoannot_run.yaml` of each run says which files it used.
- **A file from another address**: if a run asks for a file that is already in the shared folder but was downloaded from another address, IsoAnnot stops and says which folder to delete. This can happen when you change the address of a source that has no release.
- **Downloads**: a run downloads one file at a time. When a server refuses the connection or answers that it is busy, the download is tried again, up to 20 times over about 3 minutes. If it still fails, the run stops: launch it again later, and the files that were already downloaded are kept.
- **Disk space**: the folder can take tens of GB (Dfam with `repeatmasker_dfam: all` is 25 GB). When the home folder is small, as in many clusters, give another folder with `--shareddir` or set `ISOANNOT_SHARED`.
- **What can be deleted**: `references/`, `tools/` and `conda/` are downloaded or built again when they are missing. `nucimport_cache/` holds computing time (days for a whole proteome), so keep it.
- **Several runs at once**: runs in different folders can share the folder. Let the first run finish its downloads and build its conda environments before you start many runs on an empty shared folder.
- **Updating IsoAnnot**: finish the runs that are in progress before you update. A run folder that is resumed with a newer version can download its references again.
- **Runs made with an older version** have their downloads inside their own output folder, in `data/<Prefix>/config/` and `data/global/`. They are not moved to the shared folder: a new run downloads them once.

<a name="record"></a>

## Record of the run

**File**: `isoannot_run.yaml`

**Location**: `<output_dir>/`

IsoAnnot writes this file when a run starts, and again when it ends. It says how the run was made, so the run can be described or repeated later, and a run that failed can be understood:

- `isoannot_version`, `command` and `install_folder`: the version of IsoAnnot, the command you typed and the folder it was run from.
- `status`: `running` while the run lasts, then `finished` or `failed`. A run that was killed stays as `running`.
- `settings`: every configuration value of the run, after the defaults, the species config file and `--config` are applied.
- `references`: one entry for each reference file that is in place, so the list is complete when the run ends. It covers the downloads (genome, annotations, UniProt, miRWalk, Dfam...) and your own input files. Each entry has the address it was downloaded from (`source`), its `path`, the date of the file (`file_date`), its `size` in bytes and its `md5` checksum. Two files with the same checksum are identical.
