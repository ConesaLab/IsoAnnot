### Table of contents:

* <a href="#annotation">Using your own annotation as a reference</a>

* <a href="#nodb">Running without Ensembl and RefSeq</a>

* <a href="#onedb">Running with one database</a>

* <a href="#go">GO and Reactome without the Ensembl annotation</a>

______________________________________________________________________

<a name="annotation"></a>

## Using your own annotation as a reference

In `mytranscripts` mode you can give an annotation of your own with `--annotation` (the config key `custom_annotation`): a GFF3 or a GTF with gene models (the genes of a species that is not in Ensembl or RefSeq, or genes you annotated yourself). IsoAnnot uses it as one more reference, next to Ensembl and RefSeq:

- **SQANTI3 classifies your isoforms against it.** With a database, the reference of SQANTI3 is the database annotation and your gene models together. A transcript ID that is in both stops the run.
- **Its proteins name the proteins of your isoforms.** IsoAnnot translates the CDS of each transcript from the genome. An isoform whose ORF has exactly the sequence of one of them gets its ID (see [Protein IDs](Understanding-the-output-of-IsoAnnot.md#proteinids)).
- **UniProt features reach your isoforms through them**, when the configuration has the UniProt proteome of the species.
- The same file can also hold features of your own (see [Adding your own features](Adding-your-own-features.md)).

```bash
cd IsoAnnot
./isoannot.sh \
    --database mytranscripts \
    --species hsapiens \
    --outputdir isoannot_results \
    --isoforms isoforms.gtf \
    --annotation my_annotation.gff3
```

**Several files.** You can give one file or several: for example your gene models in one file and the results of each experiment in another, or everything in one file. Each file can hold gene models, features or both, and the result is the one of a single file with all their lines. Repeat `--annotation` for each file. With `--config`, separate the files with commas and no spaces (`custom_annotation=/abs/my_genes.gff3,/abs/my_m6A_sites.gff3`). In a config file, write a list.

```bash
./isoannot.sh \
    --database mytranscripts \
    --species hsapiens \
    --outputdir isoannot_results \
    --isoforms isoforms.gtf \
    --annotation my_genes.gff3 \
    --annotation my_m6A_sites.gff3
```

```yaml
custom_annotation:
  - /abs/my_genes.gff3
  - /abs/my_m6A_sites.gff3
```

- A transcript has all its `exon` and `CDS` lines in one file. A transcript ID with lines in two files stops the run.
- A feature can be on a transcript whose gene model is in another file.

**The gene models.** In a GFF3, the `exon` and `CDS` lines give their transcript in `Parent`, and the transcript line gives its gene in `Parent`. In a GTF, they are `transcript_id` and `gene_id`. A transcript with `CDS` lines and no `exon` lines takes its exons from its CDS and UTR lines. The prefixes of an Ensembl GFF3 (`transcript:`, `gene:`) are removed from the IDs. The protein of a transcript is named with the `protein_id` of its CDS lines, or with the transcript ID. Its first residue is written as Ensembl and UniProt publish it: `M` for a start codon other than ATG, when the transcript has a 5' UTR or a `start_codon` line, and `X` for a CDS that starts inside a codon (phase 1 or 2). The chromosome names have to be those of the genome; with a database, the names of the other database (`chr22`, `NC_000022.11`) are translated. Transcripts on other chromosomes are left out with a warning, and the run stops when they are more than half.

<a name="nodb"></a>

## Running without Ensembl and RefSeq

For a species that is in no database, or to use only your own annotation, give the genome, the annotation and the isoforms, and no `--species`:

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

| Option | Config key | What to give |
|---|---|---|
| `--genome` | `genome_fasta` | The genome FASTA, not gzipped. It decides the chromosome names of the run (see [Chromosome names](Chromosome-names.md)) |
| `--annotation` | `custom_annotation` | Your annotation, a GFF3 or a GTF. It must have gene models |
| `--isoforms` | `gtf_cdna` or `fasta_cdna` | Your isoforms |
| `--name` | `species_name`, `prefix` | A name for the output file and the folders of the run: `--name mybug` writes `mybug_tappas_mytranscripts_annotation_file.gff3` in `data/Mybug/`. Letters, numbers, `_`, `.` and `-`. Without it they are `custom` and `Custom` |

This run is `--species custom`, which the launcher chooses when `--database mytranscripts` comes with `--genome` and without `--species`. The same run with the config keys, which stays valid:

```bash
./isoannot.sh \
    --database mytranscripts \
    --species custom \
    --outputdir isoannot_results \
    --config genome_fasta=/abs/genome.fa \
             custom_annotation=/abs/my_annotation.gff3 \
             gtf_cdna=/abs/isoforms.gtf \
             species_name=mybug \
             prefix=Mybug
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
| UTR motifs (UTRscan) | Yes. Without `taxonomy_lineage` the motifs of every group of organisms are kept (see [note 10](Configuration-files.md#note10)) |
| GO | With a table of the genes and their GO terms (`biomart_table`), or with the BioMart dataset of the species (`biomart_dataset`). See [GO and Reactome without the Ensembl annotation](#go) |
| Reactome | With the same table, `reactome` and `species`, and only for genes that the table pairs with an Ensembl gene ID |
| miRNA binding sites | No: miRWalk gives them on RefSeq mRNAs |

- A layer that the configuration asks for and the run cannot make is left out, with a `WARNING` line at the start of the run that says why.
- To add the UniProt proteome, the species or the addresses of one database (only Ensembl, or only RefSeq), copy `config/mytranscripts/custom/config.yaml`, fill it in and give it with `--configfile` (and `--species custom` when the run has no `--genome`). A database is used when the configuration has all its addresses. With only some of them the run stops.
- An annotation without `CDS` lines has no proteins, so the UniProt features are placed only through the ORFs that SQANTI3 predicts for your isoforms: an isoform gets them when its ORF, or the ORF of another isoform of the run, has exactly the sequence of the UniProt entry or is an exact piece of a UniProt protein (see [UniProt and PhosphoSitePlus features](Understanding-the-output-of-IsoAnnot.md#uniprot)). An isoform whose ORF differs from the UniProt protein in one residue or more gets fewer UniProt features than with the proteins of the annotation, or none.

<a name="onedb"></a>

## Running with one database

The species configurations shipped with IsoAnnot have the addresses of both databases, and a run uses both. A run also works with one of them, in the three modes. A database is used when the configuration has all its addresses: `ensembl_reference`, `ensembl_gtf` and `ensembl_proteins` for Ensembl, `refseq_gtf` and `refseq_proteins` for RefSeq. To leave a database out, remove its keys from a copy of the species configuration, or give them without a value (`refseq_gtf:` in the file, or `--config refseq_gtf= refseq_proteins=`). With only some of the addresses of a database the run stops.

- `--database ensembl` needs the Ensembl addresses and `--database refseq` the RefSeq ones.
- **Without Ensembl, give the genome** with `--genome` (not gzipped), in any mode: the genome of the other runs is the Ensembl one. It can name the chromosomes `1`, `chr1` or `NC_000001.11` (see [Chromosome names](Chromosome-names.md)).
- `refseq_chr_accessions`, NCBI's table of the chromosomes of the assembly (`chr2acc`), is not one of the RefSeq addresses. A run with RefSeq needs it. A run without RefSeq should keep it: the miRNA layer reads it, and `--database ensembl` uses it to leave out the mitochondrion, as a run with both databases does.

```bash
# The RefSeq transcripts of a species that is not in Ensembl, with a configuration that has no Ensembl addresses
./isoannot.sh \
    --database refseq \
    --species mybug \
    --outputdir isoannot_results \
    --genome genome.fa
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

<a name="go"></a>

## GO and Reactome without the Ensembl annotation

The GO and Reactome layers read one table with the genes and their GO terms. IsoAnnot downloads it from BioMart, a web service of Ensembl that needs none of the Ensembl files (`biomart_dataset`, `biomart_host`), or reads the one you give with `biomart_table` (see [note 6](Configuration-files.md#note6) of [Configuration parameters explained](Configuration-files.md#parameters)). Without `biomart_dataset` and without `biomart_table` the two layers are left out, with a `WARNING` line.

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
