# IsoAnnot

IsoAnnot is a tool for generating functional and structural annotation at isoform level, capable of collecting and integrating information from different databases to categorize and describe each isoform, including functional and structural information for both transcript and protein. It annotates the reference transcripts of Ensembl or RefSeq, or your own isoforms (for example from long reads), and writes a GFF3 annotation file that tappAS reads.

⚠️ IsoAnnot is in pre-release. Please download it from the [releases page](https://github.com/ConesaLab/IsoAnnot/releases) and report any problem in the [issues](https://github.com/ConesaLab/IsoAnnot/issues).

The documentation is in the pages of [`docs/`](docs/index.md), listed in [Documentation](#documentation).

## Requirements

- **Conda**: For dependency management
- **Snakemake**: Workflow management system (version 8; IsoAnnot is developed and tested with 8.28)

The computational requirements, and the details of each program, are in [Dependencies and installation](docs/Dependencies-and-installation.md).

## Installation

1. Download the source code (`tar.gz`) of the latest release from the [releases page](https://github.com/ConesaLab/IsoAnnot/releases), extract it in your installation folder and go to the `IsoAnnot` folder inside it:
   ```bash
   tar -xzf IsoAnnot-<version>.tar.gz
   cd IsoAnnot-<version>/IsoAnnot
   ```

2. Create and activate the Snakemake conda environment:
   ```bash
   conda env create -f snakemake.yaml
   conda activate snakemake
   ```

3. Install InterProScan with the SignalP and TMHMM packages:
   ```bash
   ./InterproScan_install.sh \
       --signalp /path/to/signalp-4.1g.Linux.tar.gz \
       --tmhmm /path/to/tmhmm-2.0c.Linux.tar.gz
   ```

4. Optional: download the [PhosphoSitePlus](https://www.phosphosite.org) tables with your login into `~/.isoannot/phosphosite/`. Without them IsoAnnot writes the UniProt features alone.

Every step is explained in [Dependencies and installation](docs/Dependencies-and-installation.md).

## Examples

`./isoannot.sh --help` lists every option, and [Running IsoAnnot](docs/Running-IsoAnnot.md) explains them.

**Ensembl reference annotation.** To generate *Homo sapiens* reference annotation from Ensembl (the first database of `--databases` is the one that is annotated):

```bash
cd IsoAnnot
./isoannot.sh \
    --species hsapiens \
    --databases ensembl,refseq \
    --outputdir isoannot_results
```

**Output location**: `isoannot_results/data/Hsapiens/hsapiens_tappas_ensembl_annotation_file.gff3`, which is the file to load in tappAS (see [Main output files](docs/Understanding-the-output-of-IsoAnnot.md#main)).

**Your own transcripts, with a database.** To annotate your own isoforms (e.g., from PacBio sequencing) with the Ensembl and RefSeq files of the species:

```bash
cd IsoAnnot
./isoannot.sh \
    --species hsapiens \
    --isoforms isoforms.gtf \
    --outputdir isoannot_results
```

Every layer is made by default. `--skip repeatmasker,mirna` leaves layers out.

**Your own annotation, without databases.** For a species that is in no database, give a name of your own after `--species`, with the genome, the annotation and the isoforms:

```bash
cd IsoAnnot
./isoannot.sh \
    --species mybug \
    --genome genome.fa \
    --annotation my_annotation.gff3 \
    --isoforms isoforms.gtf \
    --outputdir isoannot_results
```

## Documentation

* [Dependencies and installation](docs/Dependencies-and-installation.md)
* [Version history](docs/Version-history.md)
* [Running IsoAnnot](docs/Running-IsoAnnot.md)
* [Using your own annotation as a reference](docs/Using-your-own-annotation-as-a-reference.md)
* [Adding your own features](docs/Adding-your-own-features.md)
* [Chromosome names](docs/Chromosome-names.md)
* [Configuration files](docs/Configuration-files.md)
* [Understanding the output of IsoAnnot](docs/Understanding-the-output-of-IsoAnnot.md)
* [Working with Snakemake and troubleshooting](docs/Working-with-Snakemake-and-troubleshooting.md)

## Citation

If you use IsoAnnot in your research, please cite:

[Citation information to be added]

## Support

For issues, questions, or contributions:
- **GitHub Issues**: https://github.com/ConesaLab/IsoAnnot/issues
- **Documentation**: the pages in [`docs/`](docs/index.md)

## License

IsoAnnot is distributed under the [GNU General Public License v3.0](LICENSE). The programs and data files it includes or downloads keep their own licences, listed in [Licences of the programs and data](docs/Dependencies-and-installation.md#licences). Two of them, PhosphoSitePlus and miRWalk, are for non-commercial use only.
