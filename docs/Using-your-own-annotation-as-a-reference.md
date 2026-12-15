### Table of contents:

* <a href="#annotation">Using your own annotation as a reference</a>

* <a href="#nodb">Running without Ensembl and RefSeq</a>

* <a href="#onedb">Running with one database</a>

* <a href="#go">GO and Reactome without the Ensembl annotation</a>

______________________________________________________________________

<a name="annotation"></a>

## Using your own annotation as a reference

In a run that annotates your isoforms (`--isoforms`) you can give an annotation of your own with `--annotation` (the config key `annotation`): a GFF3 or a GTF with gene models (the genes of a species that is not in Ensembl or RefSeq, or genes you annotated yourself). IsoAnnot uses it as one more reference, next to Ensembl and RefSeq:

- **SQANTI3 classifies your isoforms against it.** With a database, the reference of SQANTI3 is the database annotation and your gene models together. A transcript ID that is in both stops the run.
- **Its proteins name the proteins of your isoforms.** IsoAnnot translates the CDS of each transcript from the genome. An isoform whose ORF has exactly the sequence of one of them gets its ID (see [Protein IDs](Understanding-the-output-of-IsoAnnot.md#proteinids)).
- **UniProt features reach your isoforms through them**, when the configuration has the UniProt proteome of the species.
- The same file can also hold features of your own (see [Adding your own features](Adding-your-own-features.md)).

```bash
cd IsoAnnot
./isoannot.sh \
    --species hsapiens \
    --outputdir isoannot_results \
    --isoforms isoforms.gtf \
    --annotation my_annotation.gff3
```

**Several files.** You can give one file or several: for example your gene models in one file and the results of each experiment in another, or everything in one file. Each file can hold gene models, features or both, and the result is the one of a single file with all their lines. Repeat `--annotation` for each file. With `--config`, separate the files with commas and no spaces (`annotation=/abs/my_genes.gff3,/abs/my_m6A_sites.gff3`). In a config file, write a list.

```bash
./isoannot.sh \
    --species hsapiens \
    --outputdir isoannot_results \
    --isoforms isoforms.gtf \
    --annotation my_genes.gff3 \
    --annotation my_m6A_sites.gff3
```

```yaml
annotation:
  - /abs/my_genes.gff3
  - /abs/my_m6A_sites.gff3
```

- A transcript has all its `exon` and `CDS` lines in one file. A transcript ID with lines in two files stops the run.
- A feature can be on a transcript whose gene model is in another file.

**The gene models.** In a GFF3, the `exon` and `CDS` lines give their transcript in `Parent`, and the transcript line gives its gene in `Parent`. In a GTF, they are `transcript_id` and `gene_id`. A transcript with `CDS` lines and no `exon` lines takes its exons from its CDS and UTR lines. The prefixes of an Ensembl GFF3 (`transcript:`, `gene:`) are removed from the IDs. The protein of a transcript is named with the `protein_id` of its CDS lines, or with the transcript ID. Its first residue is written as Ensembl and UniProt publish it: `M` for a start codon other than ATG, when the transcript has a 5' UTR or a `start_codon` line, and `X` for a CDS that starts inside a codon (phase 1 or 2). The chromosome names have to be those of the genome; with a database, the names of the other database (`chr22`, `NC_000022.11`) are translated. Transcripts on other chromosomes are left out with a warning, and the run stops when they are more than half.

<a name="nodb"></a>

## Running without Ensembl and RefSeq

For a species that is in no database, give a name of your own after `--species`, with the genome, the annotation and the isoforms:

```bash
cd IsoAnnot
./isoannot.sh \
    --species mybug \
    --outputdir isoannot_results \
    --genome genome.fa \
    --annotation my_annotation.gff3 \
    --isoforms isoforms.gtf
```

| Option | Config key | What to give |
|---|---|---|
| `--species` | `species` | A name of your own, which names the output file and the folders of the run: `--species mybug` writes `mybug_tappas_mytranscripts_annotation_file.gff3` in `data/Mybug/`. Letters, numbers, `_`, `.` and `-` |
| `--genome` | `genome` | The genome FASTA, not gzipped. It decides the chromosome names of the run (see [Chromosome names](Chromosome-names.md)) |
| `--annotation` | `annotation` | Your annotation, a GFF3 or a GTF. It must have gene models |
| `--isoforms` | `isoforms` | Your isoforms, a GTF or a FASTA |
| `--scientific_name` | `scientific_name` | The scientific name of the species (`"Danio rerio"`), for RepeatMasker and Reactome. Optional |

- A species that has no file in `config/species/` is a species without a configuration. The run says so in its first lines, and it stops when the genome or the annotation is missing, with the list of the species that have a configuration: a typo in the name of a species is therefore not taken for a new species.
- To use only your own files for a species that has a configuration, add `--databases none`:

```bash
./isoannot.sh \
    --species hsapiens \
    --databases none \
    --outputdir isoannot_results \
    --genome genome.fa \
    --annotation my_annotation.gff3 \
    --isoforms isoforms.gtf
```

What such a run writes:

| Layer | Without a database |
|---|---|
| Exons, junctions, NMD, UTR motifs | Yes |
| Protein domains (InterProScan) | Yes |
| Your own features | Yes |
| UniProt features and UniProt protein IDs | When the configuration has `uniprot_fasta` and `uniprot_dat` (web addresses, or files on disk) |
| NLS (NucImport) | With an `nls_model`. The models are for human and mouse |
| RepeatMasker | With `--scientific_name`, a name that Dfam knows |
| UTR motifs (UTRscan) | Yes. Without `taxonomy_lineage` the motifs of every group of organisms are kept (see [note 10](Configuration-files.md#note10)) |
| GO | With a table of the genes and their GO terms (`biomart_table`), or with the BioMart dataset of the species (`biomart_dataset`). See [GO and Reactome without the Ensembl annotation](#go) |
| Reactome | With the same table, `reactome_pathways` and `--scientific_name`, and only for genes that the table pairs with an Ensembl gene ID |
| miRNA binding sites | No: miRWalk gives them on RefSeq mRNAs |

- A layer that the run cannot make is left out, with a `WARNING` line at the start of the run that says why.
- To add the UniProt proteome, a table of GO terms or the addresses of one database (only Ensembl, or only RefSeq), copy the lines you need from `config/generic/new_species.yaml` to a file of your own, fill them in and give it with `--configfile`. A database is used when the configuration has all its addresses. With only some of them the run stops. See [A species without a configuration](Configuration-files.md#new).
- An annotation without `CDS` lines has no proteins, so the UniProt features are placed only through the ORFs that SQANTI3 predicts for your isoforms: an isoform gets them when its ORF, or the ORF of another isoform of the run, has exactly the sequence of the UniProt entry or is an exact piece of a UniProt protein (see [UniProt and PhosphoSitePlus features](Understanding-the-output-of-IsoAnnot.md#uniprot)). An isoform whose ORF differs from the UniProt protein in one residue or more gets fewer UniProt features than with the proteins of the annotation, or none.

<a name="onedb"></a>

## Running with one database

The species configurations that come with IsoAnnot have the addresses of both databases. `--databases` says which ones a run uses: `--databases ensembl` or `--databases refseq` is a run with one database, with or without isoforms. A database can be named when the configuration has all its addresses: `ensembl_genome`, `ensembl_gtf` and `ensembl_proteins` for Ensembl, `refseq_gtf` and `refseq_proteins` for RefSeq. With only some of the addresses of a database the run stops.

- **Without Ensembl, give the genome** with `--genome` (not gzipped): the genome of the other runs is the Ensembl one. It can name the chromosomes `1`, `chr1` or `NC_000001.11` (see [Chromosome names](Chromosome-names.md)).
- `refseq_chromosome_names`, NCBI's table of the chromosomes of the assembly (`chr2acc`), is not one of the RefSeq addresses. A run with RefSeq needs it. A run without RefSeq should keep it: the miRNA layer reads it, and `--databases ensembl` uses it to leave out the mitochondrion, as a run with both databases does.

```bash
# The RefSeq transcripts of human, without the Ensembl database
./isoannot.sh \
    --species hsapiens \
    --databases refseq \
    --outputdir isoannot_results \
    --genome genome.fa

# The RefSeq transcripts of a species that is not in Ensembl, with a configuration of your own that has its RefSeq addresses
./isoannot.sh \
    --species mybug \
    --databases refseq \
    --configfile mybug.yaml \
    --outputdir isoannot_results \
    --genome genome.fa
```

What each run keeps. "Yes" is the result of the run with both databases:

| Layer | `--databases ensembl` | `--databases refseq` | `--isoforms` with `--databases ensembl` | `--isoforms` with `--databases refseq` |
|---|---|---|---|---|
| Exons, junctions, NMD, UTR motifs, repeats, protein domains, NLS | Yes | Yes | Yes | Yes. SQANTI3 classifies the isoforms against the RefSeq annotation |
| GO, Reactome | Yes | Yes | Yes | Yes, by gene name (see below) |
| UniProt features, PTMs and UniProt protein IDs | Through the Ensembl proteins | Through the RefSeq proteins | Through the Ensembl proteins and the ORFs of your isoforms | Through the RefSeq proteins and the ORFs of your isoforms |
| miRNA binding sites | Yes, with `refseq_chromosome_names` | Yes | Yes, with `refseq_chromosome_names` | Yes |

- **UniProt.** A UniProt entry reaches a transcript through a protein of a database that UniProt links to the entry. With one database, the entries that UniProt only links to a protein of the other one are not placed, so some transcripts have fewer UniProt features than in the run with both.
- **miRNA binding sites** do not need the RefSeq database. They need the miRWalk keys (`mirna_mirwalk_sites`, and `mirna_refseq_rna` and `mirna_refseq_gtf`, which are NCBI files with addresses of their own) and `refseq_chromosome_names`. Without one of them the layer is left out, with a `WARNING` line that names the missing key.
- **`--databases ensembl` without `refseq_chromosome_names`** annotates the transcripts on every sequence of the genome, the mitochondrion included.

<a name="go"></a>

## GO and Reactome without the Ensembl annotation

The GO and Reactome layers read one table with the genes and their GO terms. IsoAnnot downloads it from BioMart, a web service of Ensembl that needs none of the Ensembl files (`biomart_dataset`, `biomart_host`), or reads the one you give with `biomart_table` (see [note 6](Configuration-files.md#note6) of [Configuration files](Configuration-files.md#notes)). Without `biomart_dataset` and without `biomart_table` the two layers are left out, with a `WARNING` line.

The gene of each isoform is looked for in a column of the table that depends on the annotation of the run:

| Run | The gene of an isoform is | Column of the table |
|---|---|---|
| Your isoforms, with Ensembl as the main database | its Ensembl gene ID (`ENSG00000100345`) | `Gene stable ID` |
| The transcripts of Ensembl or RefSeq | its gene name (`MYH9`) | `Gene name` |
| Your isoforms, with RefSeq as the main database | the `gene_id` of the RefSeq annotation, which is the gene name | `Gene name` |
| Your isoforms, with your annotation alone | the gene ID of your annotation | `Gene stable ID`, and `Gene name` when it is not there. An ID with a version (`ENSG00000100345.22`) is also looked for without it |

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
- **Reactome** publishes its pathways by Ensembl gene ID (the file of `reactome_pathways`), and chooses those of the species by its name (`scientific_name`). A table of your own feeds the layer only when it gives the Ensembl gene ID of each gene in `Gene stable ID` and the gene as your annotation names it in `Gene name` (or when your annotation uses the Ensembl gene IDs). For a species that Reactome does not have, there are no pathways to write.
