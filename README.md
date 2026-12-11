# IsoAnnot

IsoAnnot is a new tool for generating functional and structural annotation at isoform level, capable of collecting and integrating information from different databases to categorize and describe each isoform, including functional and structural information for both transcript and protein.

⚠️ IsoAnnot is in pre-release. Please download it from the [releases page](https://github.com/ConesaLab/IsoAnnot/releases) and report any problem in the [issues](https://github.com/ConesaLab/IsoAnnot/issues).

## Requirements

### Computational Requirements

The computational requirements to run IsoAnnot may vary depending on the organism of interest and the size of the transcriptome you want to annotate. 

**Reference benchmark** (Human transcriptome):
- **Transcriptome size**: 252,205 isoforms
- **CPU cores**: 8 cores
- **Memory**: 12 GB RAM
- **Disk space**: 14 GB
- **Execution time**: ~20 hours

The number of cores can be modified by editing the `--cores` parameter in the last line of `IsoAnnot/isoannot.sh` (default is 8 cores).

### Software Prerequisites

IsoAnnot requires the following software to be installed before use:

1. **Operating System**: GNU/Linux (tested and supported)
2. **Python**: Python 3 (managed automatically by conda)
3. **Conda**: For dependency management
4. **Snakemake**: Workflow management system (version 8; IsoAnnot is developed and tested with 8.28)

---

## Installation Prerequisites

### Installing Conda

Conda is required for automatic dependency management. IsoAnnot has been tested under GNU/Linux and is built using conda environments.

**Installation steps:**

1. Download and install Miniconda or Anaconda following the official instructions:
   - Official Conda installation guide: https://docs.conda.io/projects/conda/en/latest/user-guide/install/index.html

2. Verify conda installation:
   ```bash
   conda --version
   ```

### Installing Snakemake

After installing conda, you need to install Snakemake. IsoAnnot includes a pre-configured environment file for this purpose.

**Option 1: Using the included snakemake.yaml file** (Recommended)

```bash
cd IsoAnnot
conda env create -f snakemake.yaml
conda activate snakemake
```

**Option 2: Manual installation via conda**

Follow the official Snakemake installation guide: https://snakemake.readthedocs.io/en/stable/getting_started/installation.html

```bash
conda create -n snakemake -c conda-forge -c bioconda snakemake=8
conda activate snakemake
```

### External Software

The workflow uses different programs to generate annotations. While many dependencies are automatically installed by conda, some require manual installation:

#### 1. UTRScan
- **Status**: Currently bundled with IsoAnnot
- **Action required**: None (already included)

#### 2. InterProScan
InterProScan is used for protein domain and functional annotation. IsoAnnot uses InterProScan **5.78-109.0**, the last release of InterProScan 5, and runs five of its analyses: Pfam, Coils, MobiDB-lite, SignalP 4.1 and TMHMM 2.0c.

**What you need:**
- About 6.6 GB of download, and more than that once it is decompressed. The folder can be outside IsoAnnot (see `--dir` below).
- **SignalP 4.1** and **TMHMM 2.0c**. They are licensed programs, free for academic use, and InterProScan does not include them. Accept their licences and download the Linux packages yourself: [SignalP 4.1](https://services.healthtech.dtu.dk/cgi-bin/sw_request?software=signalp&version=4.1&packageversion=4.1g&platform=Linux) (`signalp-4.1g.Linux.tar.gz`) and [TMHMM 2.0c](https://services.healthtech.dtu.dk/cgi-bin/sw_request?software=tmhmm&version=2.0c&packageversion=2.0c&platform=Linux) (`tmhmm-2.0c.Linux.tar.gz`). The newer SignalP and DeepTMHMM do not work with InterProScan 5.
- Perl 5 on the computer that runs IsoAnnot. Java 11 and Python 3 come with the conda environment of the InterProScan step.

**Installation:**
1. Run the installation script with the two packages:
   ```bash
   cd IsoAnnot
   ./InterproScan_install.sh \
       --signalp /path/to/signalp-4.1g.Linux.tar.gz \
       --tmhmm /path/to/tmhmm-2.0c.Linux.tar.gz
   ```
   It downloads the release, checks its MD5, adds SignalP and TMHMM, and checks at the end that nothing is missing. If the install is incomplete it stops and lists what is missing.

2. On a computer without internet access, download `interproscan-5.78-109.0-64-bit.tar.gz` from the [InterProScan FTP](https://ftp.ebi.ac.uk/pub/software/unix/iprscan/5/5.78-109.0/) elsewhere and give it with `--tarball`.

**Updating from an older InterProScan:** IsoAnnot v1.0 reads the output of InterProScan 5.62 as well, but we recommend updating: with 5.62 the disordered regions of MobiDB-lite change with the computer (two of its predictors need `python2`, and it says nothing when they cannot start), and Coils writes false coiled coils at the end of some proteins. Install the new release in a new folder, taking SignalP and TMHMM from the old one:
```bash
mv software/interproscan software/interproscan-5.62
./InterproScan_install.sh --licensed-from software/interproscan-5.62
```
The Pfam domains and the disordered regions of a protein can change with the update: Pfam goes from 35.0 to 38.2, and MobiDB-lite is a new implementation.

**Configuration:**
- Default location: `IsoAnnot/software/interproscan/`
- To install elsewhere, use `--dir /path/to/interproscan` (the folder must not exist) and run IsoAnnot with `--config interproscan_path=/path/to/interproscan/interproscan.sh`, or set `interproscan_path` in `config/generic/config.yaml`
- `./InterproScan_install.sh --check` (with `--dir` if needed) checks an install at any time

**Important**: SignalP keeps the absolute path of its folder. If you move the IsoAnnot or the InterProScan folder, run `./InterproScan_install.sh --fix-paths` (with `--dir` if needed).

#### 3. PhosphoSitePlus Files
IsoAnnot retrieves post-translational modification information from the PhosphoSitePlus database.

- **Status**: Necessary files are included in the IsoAnnot package
- **Updates**: Download manually from https://www.phosphosite.org/staticDownloads if you need updated files

---

## Installation

IsoAnnot is distributed as a compressed file containing the proper directory structure.

**Installation steps:**

1. Extract the package to your desired installation folder:
   ```bash
   tar -xzf IsoAnnot.tar.gz
   cd IsoAnnot
   ```

2. Ensure all prerequisites are installed (see [Installation Prerequisites](#installation-prerequisites))

3. Install external software (see [External Software](#external-software))

4. Activate the snakemake conda environment:
   ```bash
   conda activate snakemake
   ```

You're now ready to run IsoAnnot!

---

## How to Run IsoAnnot

IsoAnnot works by gathering information from multiple sources, merging them, and generating a final GFF3 annotation file.

### Basic Usage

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

**Your own files** (a relative path is taken from the folder you run `isoannot.sh` in):
- `--isoforms`: Your isoforms in `mytranscripts` mode, as a GTF (`.gtf`, also gzipped as `.gtf.gz`) or a FASTA (`.fa`, `.fasta`, `.fna`, `.fas`, not gzipped). IsoAnnot knows which one it is from the name of the file.
- `--annotation`: Your own annotation, a GFF3 or a GTF with gene models, features of your own or both (see [Using your own annotation as a reference](#using-your-own-annotation-as-a-reference) and [Adding your own features](#adding-your-own-features)). Repeat the option to give several files.
- `--genome`: The genome FASTA of a run without the Ensembl database (see [Running without Ensembl and RefSeq](#running-without-ensembl-and-refseq)). With `--database mytranscripts` and `--genome`, `--species` is not needed.
- `--chromosome_names`: A table of chromosome names, for inputs that name the chromosomes in another way than the genome (see [Chromosome names](#chromosome-names)).
- `--name`: A name for the species of a run without databases.

**Optional parameter:**
- `--shareddir`: Folder with what every run can reuse: the downloaded reference files, RepeatMasker, the NucImport cache and the conda environments. By default, the folder in the `ISOANNOT_SHARED` environment variable, or `~/.isoannot/`. See [The shared folder](#the-shared-folder).
- `--unlock`: Remove the lock that a killed run left in its folder, and stop (see [Unlocking the Working Directory](#unlocking-the-working-directory)).
- `--scratch`: Folder on a local disk where RepeatMasker works. By default, the system's temporary folder. On a cluster, give the local disk of the compute nodes (see note 5).
- `--config`: Additional configuration options, as `key=value` pairs. The five options above can also be given this way, with absolute paths: `--isoforms` is `gtf_cdna=` or `fasta_cdna=`, `--annotation` is `custom_annotation=` (several files separated by commas), `--genome` is `genome_fasta=`, `--chromosome_names` is `chromosome_names=`, and `--name mybug` is `species_name=mybug prefix=Mybug`.

**Supported databases:**
- `ensembl` - Ensembl database reference files
- `refseq` - RefSeq (NCBI) database reference files  
- `mytranscripts` - Your own custom transcript files (e.g., from PacBio sequencing)

Both ensembl and refseq will automatically download all required files. The "mytranscripts" option is designed for custom transcript files. A run does not need both databases: see [Running with one database](#running-with-one-database).

### Example: Ensembl Reference Annotation

To generate *Homo sapiens* reference annotation from Ensembl:

```bash
cd IsoAnnot
./isoannot.sh --database ensembl --species hsapiens --outputdir isoannot_results
```

**Output location**: `isoannot_results/data/Hsapiens/human_tappas_ensembl_annotation_file.gff3`

### Example: Using Custom Transcripts

To annotate your own transcripts (e.g., from PacBio sequencing):

```bash
cd IsoAnnot
./isoannot.sh --database mytranscripts --species stuberosum --outputdir isoannot_results --isoforms /path/to/my/fasta/potato.fasta
```

This example annotates potato (*Solanum tuberosum*) transcripts from a custom FASTA file. `--isoforms potato.fasta` is the same as `--config fasta_cdna=/path/to/my/fasta/potato.fasta`, and a GTF given with `--isoforms` is the same as `--config gtf_cdna=...`.

### Chromosome names

**The genome of the run decides the chromosome names.** Your isoforms, your annotation and the Ensembl and RefSeq annotations can name the chromosomes in another way, and IsoAnnot writes them with the names of the genome before it compares positions. The genome is the Ensembl one, or yours when you give `--genome`.

Without any option, IsoAnnot knows these other names of a chromosome:

- `chr1` and `1`, in upper or lower case, and `chrM`, `M` and `MT` for the mitochondrion.
- The NCBI accessions (`NC_000001.11`), when the configuration has NCBI's table of the species (`refseq_chr_accessions`). A run with RefSeq and a genome of your own therefore works with a genome that names the chromosomes `1`, `chr1` or `NC_000001.11`.

For any other naming (`Chr01`, `groupA`, `scaffold_12`), give a table with `--chromosome_names table.tsv` (the config key `chromosome_names`), in any mode:

```
#genome	other names
Chr01	1	NC_000001.11	chromosome_1
Chr02	2	NC_000002.12
mito	MT
```

- One chromosome per row, with all its names in tab-separated columns. One of them has to be the name in the genome of the run. The order and the number of columns do not matter, and empty cells are skipped, so a table with one column per source (such as a `chromAlias` file of UCSC) can be given as it is.
- The files do not have to say which names they use. Several annotations with different namings need their names in the rows, and nothing else.
- Your table is joined with NCBI's: a row that shares a name with it gets its other names too.
- A name can only be in one row. The run stops on a table that gives one name to two chromosomes.

The table of the run is written to `data/<Prefix>/config/chromosome_names.tsv`, with the name of the genome in the first column. The log `logs/<Prefix>/chromosome_names.log` lists the chromosomes of the tables that the genome does not have. The run stops when no name of the tables is in the genome, and a step stops when more than half of the chromosome names of its input are unknown. In both cases the message asks for the table.

**Isoforms given as a GTF.** Before SQANTI3 reads them, IsoAnnot writes them with the names of the genome (`data/<Prefix>/config/isoforms_genome_names.gtf`). A gzipped GTF (`.gtf.gz`) is accepted.

- Transcripts on sequences that the genome does not have, such as spike-ins (SIRV, ERCC) or scaffolds with the names of another source (`chrUn_GL000195v1`), are left out of the run. The log `logs/<Prefix>/check_chromosomes.log` has one warning with their number, and they are listed in `data/<Prefix>/config/isoforms_not_in_genome.tsv`.
- The run stops when more than half of the transcripts are on such sequences: the GTF was then made on another genome, or it needs the table.

In the GFF3, the `Chr=` value is the name of the genome with `chr` in front (`chr1` for `1`). A name that already starts with `chr`, or that is an accession (`NC_000022.11`, `CM000684.2`), is written as it is.

### Using your own annotation as a reference

In `mytranscripts` mode you can give an annotation of your own with `--annotation` (the config key `custom_annotation`): a GFF3 or a GTF with gene models (the genes of a species that is not in Ensembl or RefSeq, or genes you annotated yourself). IsoAnnot uses it as one more reference, next to Ensembl and RefSeq:

- **SQANTI3 classifies your isoforms against it.** With a database, the reference of SQANTI3 is the database annotation and your gene models together. A transcript ID that is in both stops the run.
- **Its proteins name the proteins of your isoforms.** IsoAnnot translates the CDS of each transcript from the genome. An isoform whose ORF has exactly the sequence of one of them gets its ID (see [Protein IDs](#understanding-the-gff3-annotation-file)).
- **UniProt features reach your isoforms through them**, when the configuration has the UniProt proteome of the species.
- The same file can also hold features of your own (see [Adding your own features](#adding-your-own-features)).

```bash
cd IsoAnnot
./isoannot.sh --database mytranscripts --species hsapiens --outputdir isoannot_results \
    --isoforms isoforms.gtf --annotation my_annotation.gff3
```

**Several files.** You can give one file or several: for example your gene models in one file and the results of each experiment in another, or everything in one file. Each file can hold gene models, features or both, and the result is the one of a single file with all their lines. Repeat `--annotation` for each file. With `--config`, separate the files with commas and no spaces (`custom_annotation=/abs/my_genes.gff3,/abs/my_m6A_sites.gff3`). In a config file, write a list.

```bash
./isoannot.sh --database mytranscripts --species hsapiens --outputdir isoannot_results \
    --isoforms isoforms.gtf --annotation my_genes.gff3 --annotation my_m6A_sites.gff3
```

```yaml
custom_annotation:
  - /abs/my_genes.gff3
  - /abs/my_m6A_sites.gff3
```

- A transcript has all its `exon` and `CDS` lines in one file. A transcript ID with lines in two files stops the run.
- A feature can be on a transcript whose gene model is in another file.

**The gene models.** In a GFF3, the `exon` and `CDS` lines give their transcript in `Parent`, and the transcript line gives its gene in `Parent`. In a GTF, they are `transcript_id` and `gene_id`. A transcript with `CDS` lines and no `exon` lines takes its exons from its CDS and UTR lines. The prefixes of an Ensembl GFF3 (`transcript:`, `gene:`) are removed from the IDs. The protein of a transcript is named with the `protein_id` of its CDS lines, or with the transcript ID. Its first residue is written as Ensembl and UniProt publish it: `M` for a start codon other than ATG, when the transcript has a 5' UTR or a `start_codon` line, and `X` for a CDS that starts inside a codon (phase 1 or 2). The chromosome names have to be those of the genome; with a database, the names of the other database (`chr22`, `NC_000022.11`) are translated. Transcripts on other chromosomes are left out with a warning, and the run stops when they are more than half.

#### Running without Ensembl and RefSeq

For a species that is in no database, or to use only your own annotation, give the genome, the annotation and the isoforms, and no `--species`:

```bash
cd IsoAnnot
./isoannot.sh --database mytranscripts --outputdir isoannot_results \
    --genome genome.fa --annotation my_annotation.gff3 --isoforms isoforms.gtf --name mybug
```

| Option | Config key | What to give |
|---|---|---|
| `--genome` | `genome_fasta` | The genome FASTA, not gzipped. It decides the chromosome names of the run (see [Chromosome names](#chromosome-names)) |
| `--annotation` | `custom_annotation` | Your annotation, a GFF3 or a GTF. It must have gene models |
| `--isoforms` | `gtf_cdna` or `fasta_cdna` | Your isoforms |
| `--name` | `species_name`, `prefix` | A name for the output file and the folders of the run: `--name mybug` writes `mybug_tappas_mytranscripts_annotation_file.gff3` in `data/Mybug/`. Letters, numbers, `_`, `.` and `-`. Without it they are `custom` and `Custom` |

This run is `--species custom`, which the launcher chooses when `--database mytranscripts` comes with `--genome` and without `--species`. The same run with the config keys, which stays valid:

```bash
./isoannot.sh --database mytranscripts --species custom --outputdir isoannot_results \
    --config genome_fasta=/abs/genome.fa custom_annotation=/abs/my_annotation.gff3 \
             gtf_cdna=/abs/isoforms.gtf species_name=mybug prefix=Mybug
```

What such a run writes:

| Layer | Without a database |
|---|---|
| Exons, junctions, NMD, UTR motifs | Yes |
| Protein domains (InterProScan) | Yes |
| Your own features | Yes |
| UniProt features and UniProt protein IDs | When the configuration has `uniprot_fasta` and `uniprot_dat` (web addresses, or files on disk) |
| NLS (NucImport) | With an `nls_model`. The models are for human and mouse |
| RepeatMasker | When the configuration has `species`, a name that Dfam knows |
| UTR motifs (UTRscan) | Yes. Without `taxonomy_lineage` the motifs of every group of organisms are kept (see note 10) |
| GO | With a table of the genes and their GO terms (`biomart_table`), or with the BioMart dataset of the species (`biomart_dataset`). See [GO and Reactome without the Ensembl annotation](#go-and-reactome-without-the-ensembl-annotation) |
| Reactome | With the same table, `reactome` and `species`, and only for genes that the table pairs with an Ensembl gene ID |
| miRNA binding sites | No: miRWalk gives them on RefSeq mRNAs |

- A layer that the configuration asks for and the run cannot make is left out, with a `WARNING` line at the start of the run that says why.
- To add the UniProt proteome, the species or the addresses of one database (only Ensembl, or only RefSeq), copy `config/mytranscripts/custom/config.yaml`, fill it in and give it with `--configfile` (and `--species custom` when the run has no `--genome`). A database is used when the configuration has all its addresses. With only some of them the run stops.
- An annotation without `CDS` lines has no proteins, so the UniProt features are placed only through the ORFs that SQANTI3 predicts for your isoforms: an isoform gets them when its ORF, or the ORF of another isoform of the run, has exactly the sequence of the UniProt entry or is an exact piece of a UniProt protein (see [UniProt and PhosphoSitePlus features](#uniprot-and-phosphositeplus-features)). An isoform whose ORF differs from the UniProt protein in one residue or more gets fewer UniProt features than with the proteins of the annotation, or none.

#### Running with one database

The species configurations shipped with IsoAnnot have the addresses of both databases, and a run uses both. A run also works with one of them, in the three modes. A database is used when the configuration has all its addresses: `ensembl_reference`, `ensembl_gtf` and `ensembl_proteins` for Ensembl, `refseq_gtf` and `refseq_proteins` for RefSeq. To leave a database out, remove its keys from a copy of the species configuration, or give them without a value (`refseq_gtf:` in the file, or `--config refseq_gtf= refseq_proteins=`). With only some of the addresses of a database the run stops.

- `--database ensembl` needs the Ensembl addresses and `--database refseq` the RefSeq ones.
- **Without Ensembl, give the genome** with `--genome` (not gzipped), in any mode: the genome of the other runs is the Ensembl one. It can name the chromosomes `1`, `chr1` or `NC_000001.11` (see [Chromosome names](#chromosome-names)).
- `refseq_chr_accessions`, NCBI's table of the chromosomes of the assembly (`chr2acc`), is not one of the RefSeq addresses. A run with RefSeq needs it. A run without RefSeq should keep it: the miRNA layer reads it, and `--database ensembl` uses it to leave out the mitochondrion, as a run with both databases does.

```bash
# The RefSeq transcripts of a species that is not in Ensembl, with a configuration that has no Ensembl addresses
./isoannot.sh --database refseq --species mybug --outputdir isoannot_results --genome genome.fa
```

What each run keeps. "Yes" is the result of the run with both databases:

| Layer | `ensembl`, no RefSeq | `refseq`, no Ensembl | `mytranscripts`, no RefSeq | `mytranscripts`, no Ensembl |
|---|---|---|---|---|
| Exons, junctions, NMD, UTR motifs, repeats, protein domains, NLS | Yes | Yes | Yes | Yes. SQANTI3 classifies the isoforms against the RefSeq annotation |
| GO, Reactome | Yes | Yes | Yes | Yes, by gene name (see below) |
| UniProt features, PTMs and UniProt protein IDs | Through the Ensembl proteins | Through the RefSeq proteins | Through the Ensembl proteins and the ORFs of your isoforms | Through the RefSeq proteins and the ORFs of your isoforms |
| miRNA binding sites | Yes, with `refseq_chr_accessions` | Yes | Yes, with `refseq_chr_accessions` | Yes |

- **UniProt.** A UniProt entry reaches a transcript through a protein of a database that UniProt links to the entry. With one database, the entries that UniProt only links to a protein of the other one are not placed, so some transcripts have fewer UniProt features than in the run with both.
- **miRNA binding sites** do not need the RefSeq database. They need the miRWalk keys (`mirwalk_urls`, `rna_fasta_mirwalk`, `gtf_mirwalk`, which are NCBI files with addresses of their own) and `refseq_chr_accessions`. Without one of them the layer is left out, with a `WARNING` line that names the missing key.
- **`--database ensembl` without `refseq_chr_accessions`** annotates the transcripts on every sequence of the genome, the mitochondrion included.

#### GO and Reactome without the Ensembl annotation

The GO and Reactome layers read one table with the genes and their GO terms. IsoAnnot downloads it from BioMart, a web service of Ensembl that needs none of the Ensembl files (`biomart_dataset`, `biomart_host`), or reads the one you give with `biomart_table` (see note 6 of [Configuration Parameters Explained](#configuration-parameters-explained)). Without `biomart_dataset` and without `biomart_table` the two layers are left out, with a `WARNING` line.

The gene of each isoform is looked for in a column of the table that depends on the annotation of the run:

| Run | The gene of an isoform is | Column of the table |
|---|---|---|
| `mytranscripts` with the Ensembl annotation | its Ensembl gene ID (`ENSG00000100345`) | `Gene stable ID` |
| `ensembl`, `refseq` | its gene name (`MYH9`) | `Gene name` |
| `mytranscripts` with RefSeq and no Ensembl | the `gene_id` of the RefSeq annotation, which is the gene name | `Gene name` |
| `mytranscripts` with your annotation alone | the gene ID of your annotation | `Gene stable ID`, and `Gene name` when it is not there. An ID with a version (`ENSG00000100345.22`) is also looked for without it |

A table of your own is tab-separated, with these column names in its first line and one row per gene and GO term:

| Column | What to write | Needed by |
|---|---|---|
| `Gene stable ID` | The gene ID | GO, in the runs that look for it. Reactome, always, and it has to be the Ensembl gene ID |
| `Gene name` | The gene name | GO, in the runs that look for it. Reactome, always |
| `GO term accession` | `GO:0005634` | GO |
| `GO term name` | `nucleus` | GO |
| `GO domain` | `biological_process`, `molecular_function` or `cellular_component` | GO |

```
Gene stable ID	GO term accession	GO term name	GO domain
MYGENE1	GO:0005634	nucleus	cellular_component
MYGENE1	GO:0003677	DNA binding	molecular_function
```

- The layer stops, and names the columns, when the table lacks one that it needs. With your annotation alone, one of the two gene columns is enough for GO.
- The log of each layer (`layer_go.log`, `layer_reactome.log`) gives the number of genes that got terms, and a warning when none did: the table then names the genes in another way than the annotation.
- **Reactome** publishes its pathways by Ensembl gene ID (the file of `reactome`), and chooses those of the species by its name (`species`). A table of your own feeds the layer only when it gives the Ensembl gene ID of each gene in `Gene stable ID` and the gene as your annotation names it in `Gene name` (or when your annotation uses the Ensembl gene IDs). For a species that Reactome does not have, there are no pathways to write.

### Adding your own features

IsoAnnot can add features of your own to the annotation: the results of an experiment, the output of a predictor, or sites described in the literature that no database has. You give them in a GFF3 file, and IsoAnnot writes each feature on every isoform that contains it, with the position on that isoform.

```bash
cd IsoAnnot
./isoannot.sh --database mytranscripts --species hsapiens --outputdir isoannot_results \
    --isoforms isoforms.gtf --annotation my_features.gff3
```

The file is your annotation (`--annotation`, or the config key `custom_annotation`), so it can hold gene models as well: every line that is not part of a gene model is a feature. Lines that describe a chromosome or a region (`chromosome`, `scaffold`, `region`...) are not read.

#### The file

A tab-separated GFF3 with nine columns. Lines that start with `#` are ignored.

| Column | What to write |
|---|---|
| 1. seqid | Where the feature is: a chromosome, a transcript of your annotation or of Ensembl or RefSeq, or one of your isoforms (see below). |
| 2. source | A name for the experiment or tool, for example `my_m6A_experiment`. tappAS groups the features by this name. `tappAS` itself cannot be used. |
| 3. feature | The kind of feature, for example `m6A_site`. |
| 4, 5. start, end | The first and last position, counted from 1. |
| 6. score | `.` |
| 7. strand | `+`, `-` or `.` for features on a chromosome. `.` otherwise. |
| 8. phase | `.` |
| 9. attributes | `ID` is required. `Name`, `Desc` and `PosType` are optional. They are separated by semicolons. |

- `ID` must not contain spaces. A line without `ID`, or with spaces in it, stops the run.
- `PosType` says the level of the feature: `T` for a feature of the transcript (an RNA modification, a binding site, a uORF) and `P` for a feature of the protein (a domain, a modified residue). Without it, the feature is taken as a transcript feature.
- Other attributes are not written to the output.

#### Three ways to say where a feature is

The examples use one gene on the plus strand of chromosome 22, with two isoforms. The protein of both starts at position 50 of the transcript.

| Isoform | Exons | |
|---|---|---|
| `PB.12.1` | 1000–1200, 2000–2299, 3000–3500 | three exons |
| `PB.12.2` | 1000–1200, 3000–3500 | skips the second exon |

**1. On the genome.** Column 1 is a chromosome, and start and end are genome positions. This is the usual way to give the results of an experiment.

```
22	my_m6A_experiment	m6A_site	2100	2100	.	+	.	ID=m6A_17; PosType=T
22	my_proteomics	phosphosite	3100	3102	.	+	.	ID=pS_4; PosType=P
```

IsoAnnot writes:

```
PB.12.1	my_m6A_experiment	m6A_site	302	302	.	.	.	ID=m6A_17; PosType=T
PB.12.1	my_proteomics	phosphosite	185	185	.	.	.	ID=pS_4; PosType=P
PB.12.2	my_proteomics	phosphosite	85	85	.	.	.	ID=pS_4; PosType=P
```

- The m6A site is in the second exon, so `PB.12.2`, which skips it, does not get it.
- The phosphorylated residue is amino acid 185 of one protein and 85 of the other, because the skipped exon codes for 100 amino acids.
- A protein feature is given as the genome positions of its codons. It covers every amino acid whose codon it touches. The stop codon is not an amino acid.
- The chromosome names are those of the genome FASTA of the run (`22` for the Ensembl genome). Other names of the same chromosome (`chr22`, `NC_000022.11`) are accepted when the chromosome table of the run knows them.

**2. On a transcript of an annotation.** Column 1 is the ID of a transcript, and start and end are positions on that transcript (`PosType=T`) or on its protein (`PosType=P`). The transcript can be one of the gene models of your annotation, or one of the Ensembl or RefSeq annotation that the run uses (`ENST00000249014`, `NM_152243.3`). Use it when what you know is tied to a gene model, for example "residues 160 to 180 of protein X".

```
MYGENE1.t1	my_predictor	binding_domain	160	180	.	.	.	ID=dom_3; PosType=P
```

`MYGENE1.t1` has the three exons of `PB.12.1`. IsoAnnot finds where those residues are on the genome (3025–3087, in the third exon) and continues as in the first way:

```
PB.12.1	my_predictor	binding_domain	160	180	.	.	.	ID=dom_3; PosType=P
PB.12.2	my_predictor	binding_domain	60	80	.	.	.	ID=dom_3; PosType=P
```

- A transcript of your annotation must be in your files with its exons, and with its CDS for a protein feature.
- An Ensembl or RefSeq transcript must be in the annotation of the release that the run uses (the `ensembl_gtf` and `refseq_gtf` of the configuration). Its ID can be written with or without the version. With a version that is not the one of that release, the feature is still placed, on the transcript of the release, and the log of the layer says how many features are in that case.
- A protein feature is written only for the isoforms that read those bases in the same frame as the transcript, so that the residues are the same.

**3. On one of your isoforms.** Column 1 is the ID of an isoform of the run, and the positions are counted on it. The line is copied with its `ID`, `Name`, `Desc` and `PosType`.

```
PB.12.1	my_uORF_tool	uORF	10	40	.	.	.	ID=uORF_1; PosType=T
```

- Only that isoform gets the feature. `PB.12.2` has the same first exon and would need its own line.
- The file stops being valid when the isoforms are assembled again and their IDs change. Prefer the first way when you can.

#### When a feature is not written

- **The isoform does not contain the whole feature.** A feature is written for an isoform only when all of it is inside the exons of the isoform, in one piece. A domain at residues 120 to 180 of `MYGENE1.t1` starts in the second exon, so `PB.12.2` does not get it, not even the part in the third exon.
- **A protein feature is not inside the CDS** of the isoform, or the isoform reads it in another frame (second way).
- **The feature is on the other strand.** A feature with `+` or `-` is only written for isoforms of that strand. A feature with `.` is written for both.
- **The feature is outside every exon**, such as a peak in a promoter or a variant in an intron.
- **Its positions are outside the transcript or the isoform** of column 1, or outside its protein, or a protein feature is given on a transcript without a CDS. The protein of an Ensembl or RefSeq transcript does not count its stop codon.

The features that no isoform gets are listed, with the reason and the line of your file, in `layer_custom_left_out.tsv` (in the `layers` folder of the run), and the log of the layer gives the number of features read, written and left out for each reason. With several files, the line is written with the name of its file (`my_m6A_sites.gff3:12`). When none of your files has a feature (an annotation with gene models only), this layer is not made and the run writes no `layer_custom_*` files.

The run stops, and names the lines, when a line has no 9 columns, a wrong start or end, no `ID` or one with spaces, a `PosType` other than `T` or `P`, `tappAS` as source, or a column 1 that is not a chromosome of the genome, a transcript of your annotation, a transcript of the Ensembl or RefSeq annotation of the run or an isoform of the run.

### Layers available for each species

Not every layer exists for every species. The table shows what the configurations shipped with IsoAnnot produce:

| Layer | Human, mouse | Zebrafish, fruit fly | *Arabidopsis* |
|---|---|---|---|
| Exons, junctions, NMD, UTR motifs, repeats | Yes | Yes | Yes |
| Protein domains (InterProScan), GO, UniProt features | Yes | Yes | Yes |
| Pathways | Reactome | Reactome | Plant Reactome |
| PTMs from PhosphoSitePlus | Yes | No | No |
| NLS (NucImport) | Yes | No | No |
| miRNA binding sites (miRWalk) | Yes | No | No |

- NLS and miRNA sites need the `nls_model` and miRWalk keys in the species configuration, which only human and mouse have.
- PhosphoSitePlus is mostly human, mouse and rat. Other species get the PTMs that UniProt reports.
- `mytranscripts` is shipped for human, and as `--species custom` for a run without databases (see [Running without Ensembl and RefSeq](#running-without-ensembl-and-refseq)). For another species, see [Creating a New Config File](#creating-a-new-config-file).

### Command-line Parameters

| Parameter | Description | Required | Values |
|-----------|-------------|----------|--------|
| `--database` | Database source | Yes | `ensembl`, `refseq`, `mytranscripts` |
| `--species` | Species identifier | Yes, except with `--database mytranscripts` and `--genome` | Lowercase species code (e.g., `hsapiens`, `mmusculus`), or `custom` for a run without databases |
| `--outputdir`| Folder of the run | Yes | Path to directory, one per run. A relative path is taken from the current folder |
| `--shareddir` | Folder shared by the runs (downloads, tools, conda environments) | No | Path to directory (`$ISOANNOT_SHARED`, or `~/.isoannot/` by default) |
| `--unlock` | Remove the lock of the run folder and stop | No | No value |
| `--scratch` | Folder RepeatMasker works in | No | Path to a folder on a local disk (the system's temporary folder by default). See note 5 |
| `--isoforms` | Your isoforms (`mytranscripts`). Sets `gtf_cdna` or `fasta_cdna` | With `mytranscripts`* | A GTF (`.gtf`, `.gtf.gz`) or a FASTA (`.fa`, `.fasta`, `.fna`, `.fas`, not gzipped) |
| `--annotation` | Your own annotation: gene models, features or both. Sets `custom_annotation` | No (yes without databases) | A GFF3 or a GTF. Repeat the option for several files |
| `--genome` | Genome of a run without the Ensembl database. Sets `genome_fasta` | Without Ensembl | A FASTA, not gzipped |
| `--chromosome_names` | Table of the other names of each chromosome of the genome. Sets `chromosome_names` | No | A tab-separated table, one chromosome per row. See [Chromosome names](#chromosome-names) |
| `--name` | Name of the species of a run without databases. Sets `species_name` and `prefix` | No | Letters, numbers, `_`, `.` and `-` (`custom` by default) |
| `--config` | Override config values | No | `key=value` pairs |
| `--configfile` | Custom config file path | No | Path to YAML file |
| `--snakefile` | Custom snakefile path | No | Path to Snakefile |
| `--version` | Print the IsoAnnot version and exit. Every run also prints it as its first line | No | |
| `--help` | Print the options and exit | No | |

*Or the same file with `--config gtf_cdna=...` or `--config fasta_cdna=...`

**Species code format**: Write species codes in lowercase using only the first letter of the genus followed by the full species name. Examples:
- *Homo sapiens* → `hsapiens`
- *Mus musculus* → `mmusculus`
- *Drosophila melanogaster* → `dmelanogaster`
- *Solanum tuberosum* → `stuberosum`

---

## Configuration Files

Configuration files control how IsoAnnot processes data for each species and database combination. Snakemake configuration files in IsoAnnot use the YAML file format and are organized on a per-species basis.

### Where to Find Config Files

Configuration files are organized in a hierarchical directory structure:

```
IsoAnnot/config/
├── ensembl/
│   ├── hsapiens/
│   │   ├── config.yaml
│   │   └── Snakefile.smk
│   ├── mmusculus/
│   │   ├── config.yaml
│   │   └── Snakefile.smk
│   └── ...
├── refseq/
│   ├── hsapiens/
│   │   ├── config.yaml
│   │   └── Snakefile.smk
│   └── ...
├── mytranscripts/
│   ├── hsapiens/
│   │   ├── config.yaml
│   │   └── Snakefile.smk
│   └── ...
└── generic/
    ├── config.yaml          # Generic settings
    ├── Snakefile.smk        # Main workflow
    ├── Snakefile_ensembl.smk
    ├── Snakefile_refseq.smk
    └── Snakefile_mytranscripts.smk
```

**Path structure**: `config/<database>/<species>/config.yaml`

**Examples**:
- Human Ensembl: `config/ensembl/hsapiens/config.yaml`
- Mouse RefSeq: `config/refseq/mmusculus/config.yaml`
- Custom human transcripts: `config/mytranscripts/hsapiens/config.yaml`

### How to Modify Config Files

To modify an existing configuration:

1. Navigate to the config file:
   ```bash
   cd IsoAnnot/config/<database>/<species>/
   nano config.yaml
   ```

2. Edit parameters as needed (see [Configuration Parameters Explained](#configuration-parameters-explained))

3. Save the file

4. Run IsoAnnot with the updated configuration:
   ```bash
   cd IsoAnnot
   ./isoannot.sh --database <database> --species <species>
   ```

**Common modifications**:
- Update database URLs to newer releases
- Change file paths for custom data
- Adjust species-specific parameters
- Modify the `transcript_versioned` flag

### Generic Configuration

The generic configuration file (`config/generic/config.yaml`) contains global settings used across all species:

```yaml
interproscan_path: "software/interproscan/interproscan.sh"
pfam_clan_url: ftp://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/Pfam-A.clans.tsv.gz
pfam_clan_desc_url: https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/Pfam-C.gz
dir_sqanti: "scripts/sqanti3/"
nls_chunks: 50
nls_java_memory: 2g
nls_cache: True
utrscan_chunks: 50
```

**Key parameters**:
- `interproscan_path`: Path to InterProScan executable
- `pfam_clan_url`: URL of the Pfam family-to-clan table
- `pfam_clan_desc_url`: URL of Pfam's clan file (`Pfam-C`), which gives the clan names and descriptions written in the clan lines of the GFF3
- `dir_sqanti`: Directory containing SQANTI3 scripts
- `nls_chunks`: Number of chunks the proteins are split into for NucImport. The chunks run in parallel.
- `utrscan_chunks`: Number of chunks the transcripts are split into for UTRscan. The chunks run in parallel. UTRscan uses one CPU, and on a whole human transcriptome it used to take most of the run time.
- `nls_java_memory`: Maximum Java heap of each NucImport run (`-Xmx`). NucImport needs 2g. Each chunk is a separate Java process, so plan for this amount times the number of cores.
- `nls_cache`: Reuse NucImport results from earlier runs (`True` by default). NucImport is the longest step of a run (about 5 days for human Ensembl on 32 cores), and its result depends only on the protein sequence. Each run adds its new results to `nucimport_cache/` in the shared folder (see [The shared folder](#the-shared-folder)), and later runs that use the same shared folder only predict the sequences that are not there yet: another Ensembl release, the RefSeq proteins, or `mytranscripts` ORFs identical to a reference protein. The store files can be copied to the `nucimport_cache/` of another shared folder to share them. A result is only reused with the same `nls_model` and the same NucImport jar. Set `nls_cache=False` to predict every protein.

---

## Creating a New Config File

To enable IsoAnnot for a new species, you need to create configuration files with links to all required data sources.

### Step-by-Step Guide

1. **Choose a template**: Use an existing species config as a starting point
   ```bash
   cd IsoAnnot/config/<database>/
   mkdir <new_species>
   cp hsapiens/config.yaml <new_species>/
   cp hsapiens/Snakefile.smk <new_species>/
   ```

2. **Find required files**: Browse the appropriate database FTP site to locate files for your species:
   - **Ensembl**: https://ftp.ensembl.org/pub/ (or https://ftp.ensemblgenomes.org/ for non-vertebrates)
   - **RefSeq**: https://ftp.ncbi.nlm.nih.gov/genomes/refseq/

3. **Edit the config file**: Update all species-specific parameters (see template below)

4. **Verify the configuration**: Check that all URLs are valid and accessible

5. **Test the configuration**: Run IsoAnnot with the new configuration

### Config File Template

Here's a complete template for creating a new species configuration. The example below shows the config file format for *Homo sapiens* (human) using Ensembl, which is located in `config/ensembl/hsapiens/config.yaml`:

```yaml
species:  Homo sapiens
species_name: human
taxonomy_lineage: [2759, 33208, 7742, 40674]

biomart_host: e108.ensembl.org
biomart_dataset: hsapiens_gene_ensembl

ensembl_proteins: ftp://ftp.ensembl.org/pub/release-108/fasta/homo_sapiens/pep/Homo_sapiens.GRCh38.pep.all.fa.gz
ensembl_gtf:  ftp://ftp.ensembl.org/pub/release-108/gtf/homo_sapiens/Homo_sapiens.GRCh38.108.chr.gtf.gz
ensembl_reference: ftp://ftp.ensembl.org/pub/release-108/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz 

prefix: Hsapiens
db: ensembl
transcript_versioned: False

refseq_protein_dir: ftp://ftp.ncbi.nlm.nih.gov/refseq/H_sapiens/mRNA_Prot/
refseq_protein_fasta: ftp://ftp.ncbi.nlm.nih.gov/genomes/refseq/vertebrate_mammalian/Homo_sapiens/all_assembly_versions/GCF_000001405.40_GRCh38.p14/GCF_000001405.40_GRCh38.p14_protein.faa.gz
refseq_gtf: ftp://ftp.ncbi.nlm.nih.gov/genomes/refseq/vertebrate_mammalian/Homo_sapiens/all_assembly_versions/GCF_000001405.40_GRCh38.p14/GCF_000001405.40_GRCh38.p14_genomic.gtf.gz
refseq_chr_accessions: ftp://ftp.ncbi.nlm.nih.gov/genomes/refseq/vertebrate_mammalian/Homo_sapiens/all_assembly_versions/GCF_000001405.40_GRCh38.p14/GCF_000001405.40_GRCh38.p14_assembly_structure/Primary_Assembly/assembled_chromosomes/chr2acc

uniprot_fasta:
  - ftp://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/reference_proteomes/Eukaryota/UP000005640/UP000005640_9606.fasta.gz
  - ftp://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/reference_proteomes/Eukaryota/UP000005640/UP000005640_9606_additional.fasta.gz

uniprot_dat:
  - ftp://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/reference_proteomes/Eukaryota/UP000005640/UP000005640_9606.dat.gz
  - ftp://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/reference_proteomes/Eukaryota/UP000005640/UP000005640_9606_additional.dat.gz

reactome: https://reactome.org/download/current/Ensembl2Reactome_All_Levels.txt
```

For a conventional species having all the required files in both RefSeq and Ensembl databases, the procedure should be as easy as changing human references and links to the other organism. You would need to:
1. Modify the prefix, scientific name, common name
2. Browse the RefSeq/Ensembl FTP sites to find the correct URLs for each required file
3. Update the BioMart dataset identifier

Here's another example for *Solanum tuberosum* (potato):

```yaml
species: Solanum tuberosum
species_name: potato
taxonomy_lineage: [2759, 33090]

biomart_host: plants.ensembl.org
biomart_dataset: stuberosum_eg_gene

ensembl_proteins: ftp://ftp.ensemblgenomes.org/pub/release-45/plants/fasta/solanum_tuberosum/pep/Solanum_tuberosum.Assembly.pep.all.fa.gz
ensembl_gtf: ftp://ftp.ensemblgenomes.org/pub/release-45/plants/gtf/solanum_tuberosum/Solanum_tuberosum.Assembly.45.gtf.gz
ensembl_reference: ftp://ftp.ensemblgenomes.org/pub/release-45/plants/fasta/solanum_tuberosum/dna/Solanum_tuberosum.Assembly.dna.toplevel.fa.gz

prefix: Stuberosum
db: ensembl
transcript_versioned: True

refseq_protein_dir: ftp://ftp.ncbi.nlm.nih.gov/genomes/refseq/plant/Solanum_tuberosum/latest_assembly_versions/GCF_000226075.1_SolTub_3.0/
refseq_protein_fasta: ftp://ftp.ncbi.nlm.nih.gov/genomes/refseq/plant/Solanum_tuberosum/latest_assembly_versions/GCF_000226075.1_SolTub_3.0/GCF_000226075.1_SolTub_3.0_protein.faa.gz
refseq_chr_accessions: ftp://ftp.ncbi.nlm.nih.gov/genomes/refseq/plant/Solanum_tuberosum/latest_assembly_versions/GCF_000226075.1_SolTub_3.0/GCF_000226075.1_SolTub_3.0_assembly_structure/Primary_Assembly/scaffold_localID2acc
refseq_gtf: ftp://ftp.ncbi.nlm.nih.gov/genomes/refseq/plant/Solanum_tuberosum/latest_assembly_versions/GCF_000226075.1_SolTub_3.0/GCF_000226075.1_SolTub_3.0_genomic.gtf.gz

uniprot_fasta:
  - ftp://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/reference_proteomes/Eukaryota/UP000011115/UP000011115_4113.fasta.gz
  - ftp://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/reference_proteomes/Eukaryota/UP000011115/UP000011115_4113_additional.fasta.gz

uniprot_dat:
  - ftp://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/reference_proteomes/Eukaryota/UP000011115/UP000011115_4113.dat.gz
  - ftp://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/reference_proteomes/Eukaryota/UP000011115/UP000011115_4113_additional.dat.gz

reactome: https://plantreactome.gramene.org/download/current/Ensembl2PlantReactome_All_Levels.txt
```

### Configuration Parameters Explained

| Parameter | Description | Example |
|-----------|-------------|---------|
| `species` | Full scientific name | `Homo sapiens` |
| `species_name` | Common name (lowercase) | `human` |
| `taxonomy_lineage` | NCBI taxonomy IDs of the groups the species belongs to, among the ones of the UTRsite motifs (see note 10). Without it the motifs of every group are kept, with a warning | `[2759, 33208, 7742, 40674]` for a mammal |
| `biomart_host` | BioMart host of the Ensembl release of your files (see note 6) | `e115.ensembl.org` |
| `biomart_dataset` | BioMart dataset identifier | `hsapiens_gene_ensembl` |
| `ensembl_proteins` | Ensembl protein FASTA file URL | URL to .fa.gz file |
| `ensembl_gtf` | Ensembl GTF annotation file URL | URL to .gtf.gz file |
| `ensembl_reference` | Ensembl reference genome URL | URL to .fa.gz file |
| `prefix` | Output directory prefix (capitalized) | `Hsapiens` |
| `db` | Database type | `ensembl`, `refseq`, or `mytranscripts` |
| `transcript_versioned` | Whether transcripts have version numbers | `True` or `False` |
| `refseq_protein_dir` | RefSeq protein directory URL | FTP directory URL |
| `refseq_protein_fasta` | RefSeq protein FASTA URL | URL to .faa.gz file |
| `refseq_chr_accessions` | NCBI's table of the chromosomes of the assembly and their accessions (`chr2acc`). The RefSeq annotation and the miRNA layer are read with it, so keep it in a run without RefSeq (see [Running with one database](#running-with-one-database)) | URL to accession mapping file |
| `refseq_gtf` | RefSeq GTF annotation file URL | URL to .gtf.gz file |
| `uniprot_fasta` | UniProt FASTA files (list) | List of URLs, or of files on disk (absolute path, gzipped or not) |
| `uniprot_dat` | UniProt DAT files (list) | List of URLs, or of files on disk (absolute path, gzipped or not) |
| `reactome` | Reactome pathway mapping file URL | URL or pathway-specific URL; `no` to skip the layer |
| `layer_go` | Include Gene Ontology layer | `si`, `yes` or `true` to include; `no`, `false` or omit to skip |
| `ptm_both_sources` | Write a modification reported by both Swiss-Prot and PhosphoSitePlus once for each source | `False` by default: one row, with Swiss-Prot as the source |
| `custom_annotation` | Your own annotation, a GFF3 or a GTF (absolute path), or several files (a list, or separated by commas after `--config`): gene models used as a reference in `mytranscripts` mode, and features of your own (see [Using your own annotation as a reference](#using-your-own-annotation-as-a-reference) and [Adding your own features](#adding-your-own-features)) | `/abs/path/my_annotation.gff3` |
| `genome_fasta` | The genome FASTA of a run without the Ensembl database, not gzipped (see [Running without Ensembl and RefSeq](#running-without-ensembl-and-refseq)). Not accepted when the configuration has the Ensembl addresses | `/abs/path/genome.fa` |
| `chromosome_names` | A table with the other names of each chromosome of the genome, for inputs that name them in another way (see [Chromosome names](#chromosome-names)) | `/abs/path/names.tsv` |
| `uniprot_anchor` | How the proteins of the run are matched to the UniProt entries whose features they get (see [UniProt and PhosphoSitePlus features](#uniprot-and-phosphositeplus-features)) | `id_first` (default): the cross-references of UniProt first, and then the sequence and the position for the proteins left without a match; `links`: only the cross-references, which gives the UniProt lines of v0.9.3; `sequence`: only a protein with exactly the sequence of the entry or of one of its isoforms. In `mytranscripts` mode, `id_first` and `sequence` also use the ORFs of your isoforms, and a run without one of the databases always does |
| `utrscan_noncoding` | Write the UTRscan motifs of transcripts without a CDS, as `ncRNAmotif` (see note 10) | `True` by default; `False` leaves them out |
| `utrscan_taxon_filter` | Keep a UTRsite motif only when the species belongs to the group of organisms it is described in (see note 10) | `True` by default; `False` keeps the motifs of every group |
| `repeat_masker` | Include the RepeatMasker layer | `True` by default; `False` to leave it out (see note 5) |
| `repeatmasker_dfam` | Dfam repeat families RepeatMasker searches | `curated` (default) or `all` for curated and uncurated (see note 5) |
| `biomart_table` | Table of genes and GO terms read by the GO and Reactome layers instead of downloading it from BioMart: one saved before (optional, see note 6), or one of your own (see [GO and Reactome without the Ensembl annotation](#go-and-reactome-without-the-ensembl-annotation)) | `/abs/path/hsapiens_e115_biomart.tsv` |
| `mirna_regions_to_use` | Regions of each isoform where miRNA binding sites are kept (see note 8); an empty list skips the miRNA layer | `["3UTR", "noncoding"]` by default; also `5UTR`, `CDS` |
| `mirna_mirbase_set` | miRNAs whose sites are kept | `high_confidence` (default) or `all` |
| `mirna_site_types` | Seed match types kept | `canonical` (default), `canonical_6mer` or `all` |
| `mirna_db_evidence_score_threshold` | Minimum miRWalk binding probability | `0.95` |

**Important notes**:

1. **`transcript_versioned`**: Set to `True` if:
   - Using RefSeq database
   - Using mytranscripts mode
   - Annotating plants (EnsemblPlants)

2. **`ensembl_reference`**: 
   - Try `*dna.primary_assembly.fa.gz` first
   - If not available, use `*dna.toplevel.fa.gz`

3. **Finding UniProt proteome IDs**:
   - Search for your species at https://www.uniprot.org/proteomes
   - Look for "reference proteome" entries
   - Use the proteome ID in the URLs (e.g., `UP000005640` for human)
   - A proteome that you have on disk can be given instead of a URL, as the full path of its FASTA and `.dat` files, gzipped or not: `uniprot_fasta: [/abs/my_proteome.fasta.gz]` and `uniprot_dat: [/abs/my_proteome.dat.gz]`. It is read where it is, and nothing is downloaded from UniProt

4. **Reactome URLs**:
   - Animals: `https://reactome.org/download/current/Ensembl2Reactome_All_Levels.txt`
   - Plants: `https://plantreactome.gramene.org/download/current/Ensembl2PlantReactome_All_Levels.txt`

5. **RepeatMasker**:
   - It is on by default. Add `repeat_masker=False` to `--config` to leave it out.
   - IsoAnnot installs RepeatMasker 4.2.6 from its [GitHub release](https://github.com/Dfam-consortium/RepeatMasker/releases) and downloads the Dfam 4.0 library, both into `tools/` in the shared folder (see [The shared folder](#the-shared-folder)). The curated families (the default) are a 90 MB download and take 600 MB on disk. `repeatmasker_dfam=all` adds the uncurated ones: a 4.2 GB download (about 40 minutes on our cluster) that takes 25 GB on disk.
   - RepeatMasker writes thousands of small temporary files, which can block a network filesystem (Ceph, NFS, Lustre...) for every user of a cluster. So it works in a folder of its own on a local disk, and only its result is copied to the output folder. The folder is made in the system's temporary folder (`$TMPDIR`, or `/tmp`), or in the folder you give with `--scratch`, and it is removed when RepeatMasker ends. If that folder is on a network filesystem, the run stops before RepeatMasker starts. ⚠️**Warning**: on a cluster, give the local disk of the compute nodes, for example `--scratch /scr_local/$USER`, and never a folder of your home or of the shared storage.
   - Curated families cover human, mouse and zebrafish well (about 1,400 to 2,000 each) but plants hardly at all: Dfam 4.0 has only 9 curated families for *Arabidopsis thaliana*, and 503 uncurated ones. For plants use `repeatmasker_dfam=all`.

6. **BioMart (`biomart_host` and `biomart_table`)**: the GO and Reactome layers take gene names and GO terms from Ensembl BioMart. IsoAnnot downloads them once per output folder, into `data/<Prefix>/config/biomart/`, and both layers read that table.
   - `biomart_host` has to be the BioMart of the Ensembl release of your files, because `www.ensembl.org` always serves the newest release. Ensembl has one host per release: `e115.ensembl.org` for release 115, and `eg62-plants.ensembl.org` for Ensembl Plants 62. It can be written with or without `https://`.
   - If the release of `biomart_host` is not the release in the `ensembl_gtf` URL, the run goes on and shows a warning. Ensembl does not keep an archive of every old release, above all for plants: in that case use `plants.ensembl.org` or `www.ensembl.org`, and expect the warning.
   - To run without internet, or when BioMart is down, save the table once and give it with `biomart_table` (absolute path). Nothing is downloaded then:
   ```bash
   cd IsoAnnot/scripts
   ./save_biomart_tables.py --biomart_host e115.ensembl.org \
       --biomart_dataset hsapiens_gene_ensembl --output /abs/path/hsapiens_e115_biomart.tsv
   ```
   Run it in the `isoannotpy` environment.
   - BioMart needs none of the Ensembl files, so the two layers are also made in a run without the Ensembl database. The columns of the table, and the column where the gene of an isoform is looked for in each kind of run, are in [GO and Reactome without the Ensembl annotation](#go-and-reactome-without-the-ensembl-annotation).

7. **Transcript sequences of the reference modes**: in ensembl and refseq mode, UTRScan, RepeatMasker and the miRNA layer read the transcripts spliced from the genome (`ensembl_reference`) with the exons of the annotation (`ensembl_gtf` or `refseq_gtf`), so every transcript of the annotation has a sequence and its positions match the exons of the GFF3. The FASTA files of the databases are not used, and the `ensembl_cdna` and `refseq_cdna` keys are ignored.
   - **Ensembl**: `cdna.all.fa` has no lncRNAs or other non-coding RNAs (39% of the transcripts of human release 115), so they had no UTRScan motif, repeat or miRNA site. The sequences of the transcripts it does have are the same as the ones built from the genome.
   - **RefSeq**: some sequences of NCBI's `rna.fna` differ from the genome (a poly(A) tail, or bases the genome does not have), and their positions did not match the exons of the GFF3.
   - **Known limitation**: a RefSeq transcript whose mRNA differs from the genome is annotated on the sequence built from the genome, not on its mRNA. In human, 0.19% of the RefSeq transcripts have an insertion or a deletion against the genome.

8. **miRNA binding sites** (human and mouse): the sites come from miRWalk 3 predictions and are placed on every isoform whose sequence contains them.
   - **Seed match type.** A miRNA finds its targets mainly through its seed, nucleotides 2–8. IsoAnnot classifies each site from the miRWalk duplex, following TargetScan: `8mer` (seed 2–8 paired and an A opposite position 1), `7mer-m8` (2–8), `7mer-A1` (2–7 and the A), `6mer` (2–7), `offset-6mer` (3–8), `seed-GU` (seed paired only with G:U wobbles) and `noncanonical`. About 63% of the miRWalk sites are non-canonical; such sites bind Argonaute but have little effect on target levels (Agarwal et al. 2015, *eLife* 4:e05005). By default only `8mer` and `7mer` sites are kept (`mirna_site_types: canonical`); `canonical_6mer` adds the 6mers and `all` keeps every site. For human, the default keeps about 8% of the sites.
   - **miRNAs.** `high_confidence` keeps the miRBase high-confidence miRNAs (814 in human), `all` every miRBase miRNA with experimental evidence (2,482 in human).
   - **Region.** The region is computed for each isoform from its own CDS: `5UTR`, `CDS` (a site that touches the CDS), `3UTR`, or `noncoding` for isoforms without a CDS. Sites in the CDS and the 5′UTR are much less effective than 3′UTR sites, because ribosomes displace the miRNA complex. One miRWalk file is downloaded for each of `3UTR`, `5UTR` and `CDS` in the list (3′UTR only by default, 6.8 GB for human). Sites on non-coding isoforms come from the downloaded files.
   - **In the GFF3**, each site has feature `miRNA_8mer`, `miRNA_7mer`, `miRNA_6mer` or `miRNA_noncanonical`, so the classes can be selected separately in tappAS, and `Desc=<region>_<type>`, e.g. `ID=hsa-miR-21-5p; Desc=3UTR_7mer-A1`.

9. **Nonsense-mediated decay (NMD)**: a coding isoform gets the `NMD` feature when its stop codon is more than 50 nt before the last exon-exon junction (the 50 nt rule, the same limit as `predicted_NMD` of SQANTI3), in the three modes. The distance is measured on the spliced transcript. SQANTI3 measures it on the genome, which also counts the introns between the stop codon and the last junction, so an isoform whose stop lies two or more exons before the last one is always a predicted target there. IsoAnnot does not follow it in that case, because the NMD feature is read as biology in tappAS: in human, 141 Ensembl and 99 RefSeq transcripts are not NMD targets on the spliced transcript, the main transcript of NRAS among them (its stop codon is 43 nt before the last junction on the transcript and more than 380 nt on the genome). For a long-read isoform, the `NMD` feature can therefore differ from the `predicted_NMD` column of its SQANTI3 classification.

10. **UTR motifs (UTRscan)**: UTRscan searches the 59 motifs of UTRsite along each whole transcript, and its catalogue (`software/bin/UtrSite.Command`) says in which UTR each motif acts. IsoAnnot keeps a motif only there: an upstream ORF, an IRES or a TOP tract in the 5′UTR (`uORF`, `5UTRmotif`), a polyadenylation signal or a Musashi element in the 3′UTR (`PAS`, `3UTRmotif`), and the few motifs defined for both in either. A short ORF found after the CDS is therefore not reported as an upstream ORF. Transcripts without a CDS have no UTR: their motifs are written as `ncRNAmotif` (`PAS` for the polyadenylation signal), without the 5′UTR motifs, which act on the translation of a CDS. `utrscan_noncoding: False` leaves them out. The catalogue also gives the group of organisms where each motif is described, as an NCBI taxonomy ID, and a motif is kept only when the species belongs to that group: the SXL binding site of arthropods is not written in a human annotation. The species config says which groups the species belongs to with `taxonomy_lineage`, and nothing is downloaded for it. `utrscan_taxon_filter: False` keeps the motifs of every group, and so does a configuration without `taxonomy_lineage` (a run without databases, until you give it), with one `WARNING` line at the start of the run. The log of `layer_utrscan` gives the number of motifs left out for each group. The groups of the catalogue are:

    | Taxonomy ID | Group | Motifs | In the lineage of |
    |-------------|-------|--------|-------------------|
    | 2759 | Eukaryota | 7 | every shipped species |
    | 33208 | Metazoa (animals) | 23 | human, mouse, zebrafish, fly |
    | 7742 | Vertebrata | 16 | human, mouse, zebrafish |
    | 40674 | Mammalia | 3 | human, mouse |
    | 6656 | Arthropoda | 4 | fly |
    | 50557 | Insecta | 4 | fly |
    | 33090 | Viridiplantae (green plants) | 2 | arabidopsis |

    For a new species, write the IDs of this table that are in its lineage at [NCBI Taxonomy](https://www.ncbi.nlm.nih.gov/taxonomy): `taxonomy_lineage: [2759, 33208, 7742]` for a fish, or `--config taxonomy_lineage=2759,33208,7742`.

---

## Output

### Output Structure

IsoAnnot writes everything a run makes in the folder given with `--outputdir`. The structure of the `<output_dir>/data/` folder is as follows:

```
<output_dir>/data/
└── <Prefix>/                                    # e.g., Hsapiens/
    ├── <species_name>_tappas_<db>_annotation_file.gff3     # Main output
    ├── <species_name>_tappas_<db>_annotation_file.gff3_mod # Modified GFF3
    ├── config/                                  # Files IsoAnnot computes from the references
    │   ├── ensembl/
    │   ├── refseq/
    │   └── uniprot/                             # uniprot_protein_match.tsv: how each protein was matched to UniProt
    ├── output/
    │   └── <db>/                               # Database-specific outputs
    │       ├── layers/                         # Annotation layers
    │       │   ├── go.gtf
    │       │   ├── interpro.gtf
    │       │   ├── reactome.gtf
    │       │   └── ...
    │       ├── transcripts/                    # Transcript files
    │       ├── proteins/                       # Protein sequences
    │       └── ...
    └── tmp/                                    # Temporary processing files
```

**Directory naming**:
- `<Prefix>`: Capitalized species prefix from config (e.g., `Hsapiens`, `Mmusculus`, `Stuberosum`)
- `<species_name>`: Lowercase common name from config (e.g., `human`, `mouse`, `potato`)
- `<db>`: Database used (e.g., `ensembl`, `refseq`, `mytranscripts`)

### The shared folder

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

### Main Output Files

#### Primary Annotation File

**File**: `<species_name>_tappas_<db>_annotation_file.gff3`

This is the main output file containing comprehensive isoform-level annotations.

**Example**: `human_tappas_ensembl_annotation_file.gff3`

**Location**: `IsoAnnot/data/<Prefix>/`

**Content**: GFF3-formatted annotation with:
- Gene and transcript structures
- Protein-coding predictions
- Functional annotations from multiple databases
- Structural features
- Post-translational modifications

#### Modified Annotation File

**File**: `<species_name>_tappas_<db>_annotation_file.gff3_mod`

A modified version of the main GFF3 file optimized for downstream analysis tools.

#### Record of the Run

**File**: `isoannot_run.yaml`

**Location**: `<output_dir>/`

IsoAnnot writes this file when a run starts, and again when it ends. It says how the run was made, so the run can be described or repeated later, and a run that failed can be understood:

- `isoannot_version`, `command` and `install_folder`: the version of IsoAnnot, the command you typed and the folder it was run from.
- `status`: `running` while the run lasts, then `finished` or `failed`. A run that was killed stays as `running`.
- `settings`: every configuration value of the run, after the defaults, the species config file and `--config` are applied.
- `references`: one entry for each reference file that is in place, so the list is complete when the run ends. It covers the downloads (genome, annotations, UniProt, miRWalk, Dfam...) and your own input files. Each entry has the address it was downloaded from (`source`), its `path`, the date of the file (`file_date`), its `size` in bytes and its `md5` checksum. Two files with the same checksum are identical.

### Understanding the GFF3 Annotation File

The output GFF3 file integrates information from multiple sources:

**Structural information**:
- Gene and transcript coordinates
- Exon/intron structure
- CDS (coding sequence) regions
- UTR regions (5' and 3')

**Functional annotations** (in attributes column):
- **Gene Ontology (GO)**: Biological process, molecular function, cellular component
- **InterPro**: Protein domains, families, and functional sites
- **Pfam**: Protein family classifications
- **Reactome**: Pathway associations
- **UniProt**: Protein function descriptions

**Post-translational modifications**:
- Phosphorylation sites
- Other PTMs from PhosphoSitePlus

**Protein IDs**: the `CDS` and `protein` lines of a coding transcript have the same attributes, for example `ID=Q9HBE1-4; Desc=ENSP00000215919`.
* `ID` is one identifier of the protein sequence of the transcript. IsoAnnot looks for proteins with exactly the same sequence and picks SwissProt first, then TrEMBL, then Ensembl (`ensembl` mode) or RefSeq (`refseq` mode). In `mytranscripts` mode, Ensembl comes before RefSeq, and the proteins of your own annotation (`custom_annotation`) come after both: `ID=MYGENE1.t1` when no database has that sequence.
* `Desc` lists the other identifiers of that sequence, separated by commas. It is left out when there are none.
* All transcripts that encode the same protein get the same `ID` and `Desc`, so tappAS treats them as one protein.
* When the reference protein is not found in `parsed_databases.json`, `ID` is the reference protein of the transcript (`ensembl` and `refseq` modes). In `mytranscripts` mode, an ORF with no protein of the same sequence in `parsed_databases.json` gets `Protein_<isoform>`.
* Ensembl and RefSeq IDs found through the sequence are written without their version (`NP_000005`), as in `parsed_databases.json`. The reference protein used when there is no match is written as in the classification file, so in `refseq` mode it keeps its version (`NP_000005.3`). In Ensembl Plants, where protein IDs are transcript IDs, an ID without version looks like the gene ID (`AT1G01020`).

The lines of each transcript start with its `transcript` line, followed by the transcript, genomic and protein features, as in the legacy tappAS files. tappAS needs the `transcript` line first in each block.

#### UniProt and PhosphoSitePlus features

UniProt gives the features of a protein (modified residues, binding sites, regions, motifs...) as positions on its sequence, and PhosphoSitePlus does the same for its modifications. To write them on a transcript, IsoAnnot first has to match the protein of the transcript to a UniProt protein. It does it in tiers (`uniprot_anchor: id_first`, the default). Each tier only takes the proteins that the tiers before it left without a match:

1. **The ID.** A protein that a UniProt entry lists in its cross-references to Ensembl or RefSeq gets the features of that entry, and nothing else. Its lines are the ones of v0.9.3. The sequences are still compared: the cross-reference is not used when they differ in length or in more than 3 residues. An entry without features, as many unreviewed (TrEMBL) entries, gives the protein nothing. So does an alternative isoform in some cases: UniProt numbers the features on the canonical sequence of an entry, so the isoform gets them through the protein listed for the canonical sequence, and the annotations may have no such protein.
2. **The identical sequence.** A protein that has exactly the sequence of a UniProt entry, or of one of its isoforms, gets the features of that entry.
3. **An exact piece of a UniProt protein.** A protein that is a UniProt protein without a part at the start, at the end or both, with no other difference, gets the features that lie entirely inside the piece, at their position in the piece. A feature that the start or the end of the piece cuts is left out. The first residue of the protein is not compared, because annotations write an `M` or an `X` there by convention. The piece has at least 30 residues after it. Only the main sequence of each UniProt protein is used, not its isoforms. A protein that contains a whole UniProt protein is not matched. A protein that is a piece of two UniProt proteins, or of one at two places, gets nothing in this tier.
4. **The position on the genome** (`ensembl` and `refseq` modes). A protein with no match gets the features that the other proteins of the run place inside its coding region, when the codons of the feature are codons of the transcript, in the same reading frame, and the residues are the same. In `mytranscripts` mode the ORFs that no database has already took the features at their position, without a note, and they still do. They also need the same reading frame, which v0.9.3 did not check: it only compared the residues.

The residue numbers of a feature taken by position come from counting the codons of the coding region of the transcript, so two things are checked first:

* **A coding region that starts inside a codon** (an incomplete 5' end: `cds_start_NF` in Ensembl, phase 1 or 2 in the first CDS line of the GTF). The codons are counted from the first complete one. Ensembl, UniProt and the proteins that IsoAnnot translates from your own annotation write the incomplete codon as an `X` at the start of the protein, so the first complete codon is residue 2.
* **A protein that does not have one residue per codon** (for example a RefSeq protein that is longer than its coding region on the genome). The count cannot be trusted, so the transcript takes no features by position. The features through its own match are not affected. The log has one warning with the number of transcripts, and `data/<Prefix>/output/<db>/uniprot_position_skipped.tsv` lists them (transcript, protein, residues of the protein, bases of the coding region and phase of the first codon). A residue more is accepted for an incomplete last codon, and a residue less when the coding region includes the stop codon.

A match of tiers 1 to 3 has priority when it gives features. A protein that gets no feature at all through its match (the entry has none, the isoform has no canonical protein, or no feature lies inside the piece) is treated as a protein without a match: it gets features by position, as in tier 4 and with the same note, in every mode. A protein that gets one feature through its match takes nothing by position.

In `mytranscripts` mode, the ORF of an isoform has no ID that UniProt can list. It counts as matched by ID when an Ensembl or RefSeq protein that UniProt lists has exactly its sequence.

The features of tiers 3 and 4 say so at the end of their `Desc`, which is the text that tappAS shows for a feature. The `ID` and the `Name` are the ones of any other feature of that kind:

```
NM_900001.1	UniProtKB/Swiss-Prot_Phosphosite	PTM	37	37	.	.	.	ID=Phosphoserine; Name=Phosphoserine; Desc=Phosphoserine_SwissProt; PosType=P
XM_900007.1	UniProtKB/Swiss-Prot_Phosphosite	PTM	3	3	.	.	.	ID=Phosphoserine; Name=Phosphoserine; Desc=Phosphoserine_SwissProt (piece of P0SYA1); PosType=P
XM_900008.1	UniProtKB/Swiss-Prot_Phosphosite	PTM	37	37	.	.	.	ID=Phosphoserine; Name=Phosphoserine; Desc=Phosphoserine_SwissProt (by position); PosType=P
```

* `(piece of P0SYA1)`: the feature was placed through a protein that is a piece of the UniProt protein `P0SYA1` (tier 3).
* `(by position)`: the protein of the transcript has no match (tier 4), or its match gives it no features, and the feature comes from another protein at the same codons.
* A partial match does not change the protein ID of the transcript: the `CDS` and `protein` lines keep the ID described above, and never get the UniProt ID of the protein they are a piece of.

`data/<Prefix>/config/uniprot/uniprot_protein_match.tsv` lists every protein of the run (Ensembl, RefSeq, your own annotation and, in `mytranscripts` mode, the ORFs of your isoforms) with its match:

| Column | Content |
|---|---|
| `protein` | The protein ID, without its version for Ensembl and RefSeq |
| `match` | `id`, `id_isoform` (matched by ID to an alternative isoform of an entry whose canonical sequence has no protein matched by ID), `sequence`, `fragment`, `several_fragments` (a piece of two UniProt proteins, or of one at two places) or `none` |
| `uniprot` | The UniProt ID or IDs, or `NA` |
| `uniprot_residues` | For a piece, the residues of the UniProt protein that it has (`35-150`) |

The proteins with `none` and `several_fragments` are the ones left without a match. In the `ensembl` and `refseq` modes they get features by position when another protein of the run has them at the same codons, and no UniProt features otherwise. The proteins with `id`, `id_isoform`, `sequence` and `fragment` get features by position in every mode, but only when they have none through their match: the table still says how they were matched, and the note `(by position)` on their lines says where the features come from. The log of the run (`logs/<Prefix>/get_genomic_coordinates.log`) has the number of proteins of each tier.

`uniprot_anchor: links` turns the tiers 2 to 4 off and gives the UniProt and PhosphoSitePlus lines of v0.9.3. The matches by sequence and by position add lines, mostly in `refseq` mode, where many predicted proteins (`XP_`) have no cross-reference in UniProt.

**Example lines** of a `.gff3_mod` file, for one transcript of the small test dataset (some exon and junction lines left out). The columns are tab-separated: seqid, source, feature, start, end, score, strand, phase and attributes. The `.gff3` file has the same lines without `PosType`.
```
ENST00000000001	tappAS	transcript	1	750	.	+	.	ID=ENST00000000001; primary_class=protein_coding; PosType=T
ENST00000000001	tappAS	gene	1	750	.	+	.	ID=SYNA; Name=SYNA; PosType=T
ENST00000000001	tappAS	CDS	101	550	.	+	.	ID=P0SYA1; Desc=ENSP00000000001; PosType=T
ENST00000000001	tappAS	genomic	1	1	.	+	.	Chr=chr1; PosType=G
ENST00000000001	tappAS	exon	1001	1200	.	+	.	Chr=chr1; PosType=G
ENST00000000001	tappAS	splice_junction	1201	2000	.	+	.	ID=known_canonical; Chr=chr1; PosType=G
ENST00000000001	tappAS	protein	1	150	.	+	.	ID=P0SYA1; Desc=ENSP00000000001; PosType=P
ENST00000000001	GeneOntology	C	.	.	.	.	.	ID=GO:0005737; Name=cytoplasm; PosType=N
```

**Using the output**:
- Import into genome browsers (IGV, UCSC Genome Browser)
- Use with tappAS for isoform-level functional analysis
- Parse programmatically for custom analyses
- Filter by specific annotation types

---

## Working with Snakemake

IsoAnnot uses Snakemake for workflow management. Here are common Snakemake operations:

### Unlocking the Working Directory

While a run lasts, its folder is locked, so a second run started in the same folder by mistake stops at once instead of overwriting the files of the first. A run that was killed (a cluster time limit, a crash) leaves the lock behind. Remove it with `--unlock`, with the same options as the run, and then start the run again:

```bash
./isoannot.sh --database <db> --species <species> --outputdir <run folder> --unlock
./isoannot.sh --database <db> --species <species> --outputdir <run folder>
```

### Resuming Interrupted Runs

If execution stops, IsoAnnot will automatically resume from the last completed step on the next run. Completed steps are not re-executed.

### Dry Run (Preview)

To see which steps will be executed without running them:

1. Edit the last line of `IsoAnnot/isoannot.sh` and add `-n`:
   ```bash
   exec snakemake ... -n
   ```

2. Run the pipeline

3. Remove `-n` to execute normally

### Force Re-run

To force IsoAnnot to re-execute all steps:

1. Edit the last line of `IsoAnnot/isoannot.sh` and add `-F`:
   ```bash
   exec snakemake ... -F
   ```

2. Run the pipeline

3. Remove `-F` for subsequent runs

### Adjusting CPU Cores

To change the number of CPU cores used:

1. Edit the last line of `IsoAnnot/isoannot.sh`
2. Modify the `--cores` parameter (default is 8):
   ```bash
   exec snakemake ... --cores 16  # Use 16 cores
   ```

### Common Snakemake Options

Add these to the last line of `isoannot.sh` after the existing parameters:

| Option | Description |
|--------|-------------|
| `-n` or `--dry-run` | Show what would be done without executing |
| `-F` or `--force` | Force re-execution of all steps |
| `--cores N` | Use N CPU cores |
| `-p` | Print shell commands (already included) |
| `--rerun-incomplete` | Re-run incomplete jobs (already included) |

---

## Troubleshooting

**Problem**: "The snakefile or configfile requested do not exist"
- **Solution**: Ensure config files exist for your species at `config/<database>/<species>/`

**Problem**: InterProScan not found
- **Solution**: Run `./InterproScan_install.sh` (see [InterProScan](#2-interproscan)) or verify `interproscan_path` in `config/generic/config.yaml`. `./InterproScan_install.sh --check` lists what is missing from an install

**Problem**: "No match of MOBIDB_LITE in ... proteins" (or of another analysis) in `logs/<Prefix>/<db>/parse_interproscan.log`
- **Solution**: InterProScan ended without error, but one of its analyses gave no result at all. With 1000 proteins or more IsoAnnot takes it as a failed analysis and stops; with fewer it is a warning, because a few proteins may really have no match. Look for errors in `run_interproscan.log`, check the install with `./InterproScan_install.sh --check`, and run InterProScan on a few proteins on the same computer

**Problem**: "Analysis SignalP_EUK does not exist or is deactivated" (or TMHMM) in `run_interproscan.log`
- **Solution**: SignalP or TMHMM are not installed inside InterProScan. Install InterProScan again with the installation script, which adds them

**Problem**: "CHROMOSOME CONSISTENCY ERROR" in `logs/<Prefix>/check_chromosomes.log`
- **Solution**: More than half of the transcripts of your GTF are on sequences that the genome of the run does not have. If the GTF names the chromosomes in a way of its own, give the table of names with `--chromosome_names` (see [Chromosome names](#chromosome-names)). Otherwise, build the isoforms on the genome of the run

**Problem**: Out of memory errors
- **Solution**: Increase available RAM or reduce the number of cores used

**Problem**: Download errors for database files
- **Solution**: Check internet connection and verify URLs in config file are current

**Problem**: Snakemake directory locked
- **Solution**: Run `isoannot.sh` with `--unlock` (see [Unlocking the Working Directory](#unlocking-the-working-directory))

---

## Citation

If you use IsoAnnot in your research, please cite:

[Citation information to be added]

---

## Support

For issues, questions, or contributions:
- **GitHub Issues**: https://github.com/ConesaLab/IsoAnnot/issues
- **Documentation**: This README

---

## License

[License information to be added]
