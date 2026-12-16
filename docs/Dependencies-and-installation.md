### Table of contents:

* <a href="#requirements">Requirements</a>

    * <a href="#computational">Computational requirements</a>

    * <a href="#software">Software prerequisites</a>

* <a href="#prerequisites">Installation prerequisites</a>

    * <a href="#conda">Installing Conda</a>

    * <a href="#snakemake">Installing Snakemake</a>

    * <a href="#external">External software</a>

        * <a href="#utrscan">1. UTRScan</a>

        * <a href="#interproscan">2. InterProScan</a>

        * <a href="#psp">3. PhosphoSitePlus files</a>

* <a href="#installation">Installation</a>

* <a href="#licences">Licences of the programs and data</a>

______________________________________________________________________

<a name="requirements"></a>

## Requirements

<a name="computational"></a>

### Computational requirements

The computational requirements to run IsoAnnot may vary depending on the organism of interest and the size of the transcriptome you want to annotate. 

**Reference benchmark** (Human transcriptome):

- **Transcriptome size**: 252,205 isoforms
- **CPU cores**: 8 cores
- **Memory**: 12 GB RAM
- **Disk space**: 14 GB
- **Execution time**: ~20 hours

IsoAnnot uses the CPUs of the SLURM job it runs in (`--cpus-per-task`), and 8 cores outside SLURM.

IsoAnnot also reuses the results of previous runs. The first time you run it on a human dataset, every protein has to be analysed by NucImport, which can take about 16 hours for a long-read transcriptome of 55,000 isoforms. In a later run on the same dataset or a similar one, the proteins with a sequence that was already analysed are skipped and their NLS are copied, so the run takes far less. The results are kept in [the shared folder](Running-IsoAnnot.md#shared), so every run that uses the same shared folder reuses them.

<a name="software"></a>

### Software prerequisites

IsoAnnot requires the following software to be installed before use:

1. **Conda**: For dependency management
2. **Snakemake**: Workflow management system (version 8; IsoAnnot is developed and tested with 8.28)

<a name="prerequisites"></a>

## Installation prerequisites

<a name="conda"></a>

### Installing Conda

Conda is required for automatic dependency management. IsoAnnot has been tested under GNU/Linux and is built using conda environments.

**Installation steps:**

1. Download and install Miniconda or Anaconda following the official instructions:
    - Official Conda installation guide: https://docs.conda.io/projects/conda/en/latest/user-guide/install/index.html

2. Verify conda installation:
    ```bash
    conda --version
    ```

<a name="snakemake"></a>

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

<a name="external"></a>

### External software

The workflow uses different programs to generate annotations. While many dependencies are automatically installed by conda, some require manual installation:

<a name="utrscan"></a>

#### 1. UTRScan

- **Status**: Currently bundled with IsoAnnot
- **Action required**: None (already included)

<a name="interproscan"></a>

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

<a name="psp"></a>

#### 3. PhosphoSitePlus files

IsoAnnot adds the post-translational modifications of [PhosphoSitePlus](https://www.phosphosite.org) to the ones of UniProt. The tables are not part of IsoAnnot, because PhosphoSitePlus gives them to each user under its own licence, so you download them yourself:

1. Ask for a login at https://www.phosphosite.org and accept its terms of use. PhosphoSitePlus is free for non-commercial use; a commercial use needs a licence of Cell Signaling Technology.

2. Download these seven tables from its Downloads page:
    - `Acetylation_site_dataset.gz`
    - `Methylation_site_dataset.gz`
    - `O-GalNAc_site_dataset.gz`
    - `O-GlcNAc_site_dataset.gz`
    - `Phosphorylation_site_dataset.gz`
    - `Sumoylation_site_dataset.gz`
    - `Ubiquitination_site_dataset.gz`

3. Put them in the folder `phosphosite/` of [the shared folder](Running-IsoAnnot.md#shared) (`~/.isoannot/phosphosite/` by default), as they are downloaded or decompressed. For any other folder, run IsoAnnot with `--config uniprot_phosphosite_dir=/path/to/folder`.

- **Without the tables** IsoAnnot runs and writes the UniProt features alone. A warning lists the tables it did not find.
- **The tables have every species of PhosphoSitePlus**, so one download is enough for all your runs.
- **If you publish results that use them**, PhosphoSitePlus asks you to write "PhosphoSitePlus®, www.phosphosite.org" in the text and to cite: Hornbeck PV, Zhang B, Murray B, Kornhauser JM, Latham V, Skrzypek E. PhosphoSitePlus, 2014: mutations, PTMs and recalibrations. Nucleic Acids Res. 2015 43:D512-20.

<a name="installation"></a>

## Installation

IsoAnnot is distributed as the source code of each release, in the [releases page](https://github.com/ConesaLab/IsoAnnot/releases). The tool is in the `IsoAnnot` folder inside it, and every command of this documentation is run from that folder.

**Installation steps:**

1. Download the source code (`tar.gz`) of the latest release, extract it in your installation folder and go to the `IsoAnnot` folder inside it:
    ```bash
    tar -xzf IsoAnnot-<version>.tar.gz
    cd IsoAnnot-<version>/IsoAnnot
    ```

2. Ensure all prerequisites are installed (see [Installation prerequisites](#prerequisites))

3. Install external software (see [External software](#external))

4. Activate the snakemake conda environment:
    ```bash
    conda activate snakemake
    ```

You're now ready to run IsoAnnot!

<a name="licences"></a>

## Licences of the programs and data

IsoAnnot is distributed under the GNU General Public License v3.0. The programs and data it uses keep their own licences:

| Program or data | How IsoAnnot gets it | Licence |
|---|---|---|
| SQANTI3 | Conda | GPL-3.0 |
| InterProScan, Pfam | You install InterProScan; Pfam is downloaded | Apache 2.0; CC0 |
| SignalP 4.1, TMHMM 2.0c | You download them | Academic licence of DTU; a commercial use needs another licence |
| RepeatMasker, Dfam | Downloaded | Open Software License 2.1; CC0 |
| NucImport | Included | GNU General Public License |
| UTRscan and the UTRsite motifs | Included | Publicly available from their authors (Grillo et al., 2010) |
| miRBase | Included | Public domain |
| miRWalk | Downloaded | CC BY-NC-SA 4.0 (non-commercial) |
| PhosphoSitePlus | You download it | Its terms of use (non-commercial) |
| UniProt, Gene Ontology | Downloaded | CC BY 4.0 |
| Reactome | Downloaded | CC0 |
| Ensembl, RefSeq | Downloaded | No restrictions on the use of the data |

⚠️**Warning**: the miRNA binding sites come from miRWalk and the PhosphoSitePlus modifications from PhosphoSitePlus, and both are for non-commercial use only. An annotation file that has them carries the same limit. For a commercial use, leave the miRNA layer out with `--skip mirna` and run without the PhosphoSitePlus tables.
