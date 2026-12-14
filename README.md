# IsoAnnot

IsoAnnot is a new tool for generating functional and structural annotation at isoform level, capable of collecting and integrating information from different databases to categorize and describe each isoform, including functional and structural information for both transcript and protein. It annotates the reference transcripts of Ensembl or RefSeq, or your own isoforms (for example from long reads), and writes a GFF3 annotation file that tappAS reads.

⚠️ IsoAnnot is in pre-release. Please download it from the [releases page](https://github.com/ConesaLab/IsoAnnot/releases) and report any problem in the [issues](https://github.com/ConesaLab/IsoAnnot/issues).

The documentation is in the pages of [`docs/`](docs/index.md), listed in [Documentation](#documentation).

## Requirements

- **Operating System**: GNU/Linux (tested and supported)
- **Conda**: For dependency management
- **Snakemake**: Workflow management system (version 8; IsoAnnot is developed and tested with 8.28)
- **InterProScan 5.78-109.0**, with **SignalP 4.1** and **TMHMM 2.0c**. They are licensed programs, free for academic use, and InterProScan does not include them, so you download them yourself.
- Perl 5 on the computer that runs IsoAnnot.

The computational requirements, and the details of each program, are in [Dependencies and installation](docs/Dependencies-and-installation.md).

## Installation

1. Extract the package to your desired installation folder:
   ```bash
   tar -xzf IsoAnnot.tar.gz
   cd IsoAnnot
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

Every step is explained in [Dependencies and installation](docs/Dependencies-and-installation.md).

## Examples

`./isoannot.sh --help` lists every option, and [Running IsoAnnot](docs/Running-IsoAnnot.md) explains them.

**Ensembl reference annotation.** To generate *Homo sapiens* reference annotation from Ensembl:

```bash
cd IsoAnnot
./isoannot.sh \
    --database ensembl \
    --species hsapiens \
    --outputdir isoannot_results
```

**Output location**: `isoannot_results/data/Hsapiens/human_tappas_ensembl_annotation_file.gff3`

**Your own transcripts, with a database.** To annotate your own isoforms (e.g., from PacBio sequencing) with the Ensembl and RefSeq files of the species:

```bash
cd IsoAnnot
./isoannot.sh \
    --database mytranscripts \
    --species hsapiens \
    --outputdir isoannot_results \
    --isoforms isoforms.gtf
```

**Your own annotation, without databases.** For a species that is in no database, or to use only your own annotation, give the genome, the annotation and the isoforms, and no `--species`:

```bash
cd IsoAnnot
./isoannot.sh \
    --database mytranscripts \
    --outputdir isoannot_results \
    --genome genome.fa \
    --annotation my_annotation.gff3 \
    --isoforms isoforms.gtf \
    --name mybug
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

[License information to be added]
