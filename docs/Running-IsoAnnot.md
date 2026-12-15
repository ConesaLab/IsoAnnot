### Table of contents:

* <a href="#run">How to run IsoAnnot</a>

    * <a href="#basic">Basic usage</a>

    * <a href="#what">What a run annotates</a>

    * <a href="#example_ensembl">Example: annotating a database</a>

    * <a href="#example_mytranscripts">Example: annotating your isoforms</a>

    * <a href="#skip">Leaving layers out</a>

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
./isoannot.sh --species <species> --outputdir <folder> [--isoforms <file>] [--databases <list>] [options]
```

`./isoannot.sh --help` lists every option.

**Required parameters:**

- `--species`: The species of the run, in lowercase (first letter of the genus and the species, e.g. `hsapiens` for *Homo sapiens*). It names the output file and the folders of the run. IsoAnnot has the configuration of `hsapiens`, `mmusculus`, `drerio`, `dmelanogaster` and `athaliana`. Any other name is a species without a configuration, which runs with your own files (see [Running without Ensembl and RefSeq](Using-your-own-annotation-as-a-reference.md#nodb)).
- `--outputdir`: Folder of the run. The results, the logs and Snakemake's own records go there, and nothing is written in the IsoAnnot install folder. Use one folder per run. A relative path is taken from the folder you run `isoannot.sh` in.
- One of `--isoforms` and `--databases`, or both: they say what the run annotates.

<a name="what"></a>

### What a run annotates

Two options decide it:

- `--isoforms`: Your isoforms (for example from long reads), as a GTF (also gzipped) or a FASTA (not gzipped). With it, the run annotates your isoforms. IsoAnnot reads from the file whether it is a GTF or a FASTA.
- `--databases`: The databases the run uses: `ensembl`, `refseq`, both separated by a comma, or `none`. **The first one is the main database.**

| Command | What is annotated | What the databases are used for |
|---------|-------------------|---------------------------------|
| `--databases ensembl` | The Ensembl transcripts | Ensembl alone |
| `--databases ensembl,refseq` | The Ensembl transcripts | The RefSeq proteins are also used to match the proteins to UniProt |
| `--databases refseq,ensembl` | The RefSeq transcripts | The Ensembl genome and proteins are also used |
| `--isoforms iso.gtf` | Your isoforms | The databases of the species: SQANTI3 compares the isoforms with the Ensembl annotation |
| `--isoforms iso.gtf --databases refseq,ensembl` | Your isoforms | SQANTI3 compares the isoforms with the RefSeq annotation |
| `--isoforms iso.gtf --databases none` | Your isoforms | No database: the run needs `--genome` and `--annotation` |

- A run without isoforms has to name its databases, because annotating a whole database takes days.
- A run with isoforms and no `--databases` uses the databases that the configuration of the species has, with Ensembl as the main one.
- Your own annotation (`--annotation`) is one more reference, joined to the databases or alone (see [Using your own annotation as a reference](Using-your-own-annotation-as-a-reference.md)).
- A run does not need both databases (see [Running with one database](Using-your-own-annotation-as-a-reference.md#onedb)).

The name of the output file says what was annotated: `<species>_tappas_ensembl_annotation_file.gff3`, `<species>_tappas_refseq_annotation_file.gff3` or, for your isoforms, `<species>_tappas_mytranscripts_annotation_file.gff3`.

**Your own files** (if a relative path is taken from the folder you run `isoannot.sh` in):

- `--annotation`: Your own annotation, a GFF3 or a GTF with gene models, features of your own or both (see [Using your own annotation as a reference](Using-your-own-annotation-as-a-reference.md) and [Adding your own features](Adding-your-own-features.md)). Repeat the option to give several files.
- `--genome`: The genome FASTA of a run without the Ensembl database (see [Running without Ensembl and RefSeq](Using-your-own-annotation-as-a-reference.md#nodb)).
- `--chromosome_names`: A table of chromosome names, for inputs that name the chromosomes in another way than the genome (see [Chromosome names](Chromosome-names.md)).
- `--scientific_name`: The scientific name of a species without a configuration (`"Danio rerio"`), which RepeatMasker and Reactome need.

**Optional parameters:**

- `--skip`: Layers to leave out (see [Leaving layers out](#skip)).
- `--shareddir`: Folder with what every run can reuse: the downloaded reference files, RepeatMasker, the NucImport cache and the conda environments. By default, the folder in the `ISOANNOT_SHARED` environment variable, or `~/.isoannot/`. See [The shared folder](#shared).
- `--unlock`: Remove the lock that a killed run left in its folder, and stop (see [Unlocking the working directory](Working-with-Snakemake-and-troubleshooting.md#unlock)).
- `--cores`: Number of cores of the run. By default, the CPUs of the SLURM job (`SLURM_CPUS_PER_TASK`), or 8 outside SLURM.
- `--dry-run`: List the jobs of the run and stop. No job is run and nothing is downloaded (only the run folder is created, with Snakemake's own records), so it is a quick way to check a command before a long run. It also checks the configuration.
- `--force`: Run every job again, also the ones whose results are already in the folder of the run. Without it, a run that is launched again in its folder only runs what is missing.
- `--scratch`: Folder on a local disk where RepeatMasker works. By default, the system's temporary folder. On a cluster, give the local disk of the compute nodes (see [note 5](Configuration-files.md#note5)).
- `--configfile`: A configuration file of your own, whose values change or add to the ones of the species (see [Configuration files](Configuration-files.md)).
- `--config`: Configuration values, as `key=value` pairs: `--config nls_chunks=20 uniprot_match=links`. Quote a value with a space together with its key: `--config "scientific_name=Danio rerio"`. The options of your own files can also be given this way, with full paths: `isoforms=`, `annotation=` (several files separated by commas), `genome=`, `chromosome_names=` and `scientific_name=`.

<a name="example_ensembl"></a>

### Example: annotating a database

To generate the annotation of the *Homo sapiens* transcripts of Ensembl:

```bash
cd IsoAnnot
./isoannot.sh \
    --species hsapiens \
    --databases ensembl,refseq \
    --outputdir isoannot_results
```

**Output location**: `isoannot_results/data/Hsapiens/hsapiens_tappas_ensembl_annotation_file.gff3`

<a name="example_mytranscripts"></a>

### Example: annotating your isoforms

To annotate your own isoforms (e.g., from PacBio sequencing):

```bash
cd IsoAnnot
./isoannot.sh \
    --species mmusculus \
    --isoforms /path/to/my/isoforms.gtf \
    --outputdir isoannot_results
```

This example annotates mouse isoforms with the Ensembl and RefSeq databases of the mouse configuration. `--isoforms isoforms.gtf` is the same as `--config isoforms=/path/to/my/isoforms.gtf`.

**Output location**: `isoannot_results/data/Mmusculus/mmusculus_tappas_mytranscripts_annotation_file.gff3`

<a name="skip"></a>

### Leaving layers out

Every layer is made by default. `--skip` leaves out the ones you name, separated by commas, and it can be repeated:

```bash
./isoannot.sh --species hsapiens --isoforms isoforms.gtf --outputdir isoannot_results --skip repeatmasker,mirna
```

| Name | Layer |
|------|-------|
| `go` | GO terms |
| `reactome` | Reactome pathways |
| `interproscan` | Protein domains, signal peptides, transmembrane and disordered regions (InterProScan) |
| `uniprot` | UniProt and PhosphoSitePlus features |
| `nls` | Nuclear localization signals (NucImport) |
| `utrscan` | UTR motifs (UTRscan) |
| `repeatmasker` | Repeats (RepeatMasker) |
| `mirna` | miRNA binding sites (miRWalk) |

- A layer that is left out runs none of its jobs, downloads none of its files and does not need its tool: `--skip interproscan` runs without InterProScan installed.
- The exons, the junctions and NMD describe the structure of the isoforms, and they are always written.
- A layer whose data the species does not have (for example the miRNA sites outside human and mouse) is left out by IsoAnnot, with a `WARNING` line at the start of the run that says what is missing. See [Layers available for each species](Configuration-files.md#layers).

<a name="parameters"></a>

## Command-line parameters

| Parameter | Description | Required | Values |
|-----------|-------------|----------|--------|
| `--species` | Species of the run. It chooses the configuration and names the output | Yes | Lowercase species code (e.g., `hsapiens`, `mmusculus`), or a name of your own for a species without a configuration: letters, numbers, `_`, `.` and `-` |
| `--outputdir`| Folder of the run | Yes | Path to directory, one per run. A relative path is taken from the current folder |
| `--isoforms` | Your isoforms, which are then what the run annotates. Sets `isoforms` | Without `--databases` | A GTF (also gzipped) or a FASTA (not gzipped) |
| `--databases` | Databases of the run, the main one first. Sets `databases` | Without `--isoforms` | `ensembl`, `refseq`, `ensembl,refseq`, `refseq,ensembl` or `none` |
| `--skip` | Layers to leave out. Sets `skip_layers` | No | `go`, `reactome`, `interproscan`, `uniprot`, `nls`, `utrscan`, `repeatmasker`, `mirna`, separated by commas |
| `--annotation` | Your own annotation: gene models, features or both. Sets `annotation` | No (yes without databases) | A GFF3 or a GTF. Repeat the option for several files |
| `--genome` | Genome of a run without the Ensembl database. Sets `genome` | Without Ensembl | A FASTA, not gzipped |
| `--chromosome_names` | Table of the other names of each chromosome of the genome. Sets `chromosome_names` | No | A tab-separated table, one chromosome per row. See [Chromosome names](Chromosome-names.md) |
| `--scientific_name` | Scientific name of a species without a configuration. Sets `scientific_name` | No | A name that Dfam knows, quoted (`"Danio rerio"`) |
| `--shareddir` | Folder shared by the runs (downloads, tools, conda environments) | No | Path to directory (`$ISOANNOT_SHARED`, or `~/.isoannot/` by default) |
| `--scratch` | Folder RepeatMasker works in | No | Path to a folder on a local disk (the system's temporary folder by default). See [note 5](Configuration-files.md#note5) |
| `--cores` | Number of cores of the run | No | A whole number (`$SLURM_CPUS_PER_TASK`, or 8 by default) |
| `--dry-run` | List the jobs of the run and stop | No | No value |
| `--force` | Run every job again | No | No value |
| `--unlock` | Remove the lock of the run folder and stop | No | No value |
| `--config` | Configuration values | No | `key=value` pairs. A key that IsoAnnot does not know stops the run |
| `--configfile` | A configuration file of your own, read after the one of the species | No | Path to YAML file |
| `--snakefile` | A Snakefile, instead of the one of IsoAnnot | No | Path to Snakefile |
| `--version` | Print the IsoAnnot version and exit. Every run also prints it as its first line | No | |
| `--help` | Print the options and exit | No | |

IsoAnnot stops before the run starts, and says what it did not expect, when the command has an option it does not know, an option without its value or a file that does not exist. The configuration is checked next, before any job: a key that is not one of the [configuration keys](Configuration-files.md#parameters), a value that a key does not take, a file or an address that is wrong, or InterProScan missing stop the run, and every problem is reported in one message.

<details>
  <summary>Output of <code>./isoannot.sh --help</code></summary>

```bash
Usage: isoannot.sh --species <species> --outputdir <folder> [--isoforms <file>] [--databases <list>] [options]

  --species <name>      Species of the run. It names the output file and the folders of the run. With a
                        configuration in config/species/ (hsapiens, mmusculus...) its databases are used.
                        Any other name is a species without a configuration: the run uses your files
                        (--genome and --annotation) or a configuration of your own (--configfile)
  --outputdir <folder>  Folder of the run, one per run
  --isoforms <file>     Your isoforms (long reads), which are then what is annotated: a GTF, also gzipped,
                        or a FASTA, not gzipped. Without it, the transcripts of the first database of
                        --databases are annotated
  --databases <list>    Databases of the run: ensembl, refseq, both separated by a comma, or none. The
                        first one is the main one: the one that is annotated, or the one your isoforms
                        are compared with. Without it, a run with isoforms uses the databases of the
                        species, Ensembl first. A run without isoforms has to name them

  --skip <list>         Layers to leave out, separated by commas: go, reactome, interproscan, uniprot, nls,
                        utrscan, repeatmasker, mirna. Every layer is made by default, and a layer the
                        species has no data for is left out with a warning

Your own files. A relative path is taken from the folder you launch from:
  --annotation <file>   Your annotation, a GFF3 or a GTF with gene models, features of your own or both.
                        Repeat the option to give several files
  --genome <fasta>      Genome FASTA of a run without the Ensembl database, not gzipped
  --chromosome_names <table>
                        Table of chromosome names, for inputs that name the chromosomes in another way
                        than the genome: one chromosome per row, all its names in tab-separated columns
  --scientific_name <name>
                        Scientific name of a species without a configuration ("Danio rerio"), which
                        RepeatMasker and Reactome need

Other options:
  --shareddir <folder>  Folder shared by the runs: downloads, tools and conda environments
                        ($ISOANNOT_SHARED, or ~/.isoannot by default)
  --scratch <folder>    Folder on a local disk where RepeatMasker works
  --config key=value... Configuration values, for example nls_chunks=20. The options above can also be
                        given this way: isoforms= (--isoforms), annotation= (--annotation,
                        several files separated by commas), genome= (--genome),
                        chromosome_names= (--chromosome_names), scientific_name= (--scientific_name).
                        Quote a value with a space: --config "scientific_name=Danio rerio"
  --cores <number>      Number of cores of the run ($SLURM_CPUS_PER_TASK, or 8 by default)
  --dry-run             List the jobs of the run and stop: no job is run
  --force               Run every job again, also the ones whose results are in the folder of the run
  --configfile <file>   Configuration file with values that change or add to the ones of the species
  --snakefile <file>    Snakefile, instead of the one of IsoAnnot
  --unlock              Remove the lock that a killed run left in its folder, and stop
  --version             Print the version and exit
  --help                Print this help and exit

Examples:
  isoannot.sh --species hsapiens --databases ensembl,refseq --outputdir results
  isoannot.sh --species hsapiens --isoforms isoforms.gtf --outputdir results
  isoannot.sh --species mybug --genome genome.fa --annotation my_annotation.gff3 \
      --isoforms isoforms.gtf --outputdir results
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
<shareddir>/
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
├── phosphosite/                          # PhosphoSitePlus tables, which you download yourself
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
- `settings`: every configuration value of the run, after the defaults, the species file, `--configfile` and `--config` are applied (see [Every configuration key](Configuration-files.md#parameters)).
- `references`: one entry for each reference file that is in place, so the list is complete when the run ends. It covers the downloads (genome, annotations, UniProt, miRWalk, Dfam...) and your own input files. Each entry has the address it was downloaded from (`source`), its `path`, the date of the file (`file_date`), its `size` in bytes and its `md5` checksum. Two files with the same checksum are identical.
