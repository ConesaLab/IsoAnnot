<a name="names"></a>

## Chromosome names

**The genome of the run decides the chromosome names.** Your isoforms, your annotation and the Ensembl and RefSeq annotations can name the chromosomes in another way, and IsoAnnot writes them with the names of the genome before it compares positions. The genome is the Ensembl one, or yours when you give `--genome`.

Without any option, IsoAnnot knows these other names of a chromosome:

- `chr1` and `1`, in upper or lower case, and `chrM`, `M` and `MT` for the mitochondrion.
- The NCBI accessions (`NC_000001.11`), when the configuration has NCBI's table of the species (`refseq_chromosome_names`). A run with RefSeq and a genome of your own therefore works with a genome that names the chromosomes `1`, `chr1` or `NC_000001.11`.

For any other naming (`Chr01`, `groupA`, `scaffold_12`), give a table with `--chromosome_names table.tsv` (the config key `chromosome_names`), in any run:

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
