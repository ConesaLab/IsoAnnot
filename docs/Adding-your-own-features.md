### Table of contents:

* <a href="#features">Adding your own features</a>

    * <a href="#file">The file</a>

    * <a href="#ways">Three ways to say where a feature is</a>

    * <a href="#notwritten">When a feature is not written</a>

______________________________________________________________________

<a name="features"></a>

## Adding your own features

IsoAnnot can add features of your own to the annotation: the results of an experiment, the output of a predictor, or sites described in the literature that no database has. You give them in a GFF3 file, and IsoAnnot writes each feature on every isoform that contains it, with the position on that isoform.

```bash
cd IsoAnnot
./isoannot.sh \
    --database mytranscripts \
    --species hsapiens \
    --outputdir isoannot_results \
    --isoforms isoforms.gtf \
    --annotation my_features.gff3
```

The file is your annotation (`--annotation`, or the config key `custom_annotation`), so it can hold gene models as well: every line that is not part of a gene model is a feature. Lines that describe a chromosome or a region (`chromosome`, `scaffold`, `region`...) are not read.

<a name="file"></a>

### The file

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

<a name="ways"></a>

### Three ways to say where a feature is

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

<a name="notwritten"></a>

### When a feature is not written

- **The isoform does not contain the whole feature.** A feature is written for an isoform only when all of it is inside the exons of the isoform, in one piece. A domain at residues 120 to 180 of `MYGENE1.t1` starts in the second exon, so `PB.12.2` does not get it, not even the part in the third exon.
- **A protein feature is not inside the CDS** of the isoform, or the isoform reads it in another frame (second way).
- **The feature is on the other strand.** A feature with `+` or `-` is only written for isoforms of that strand. A feature with `.` is written for both.
- **The feature is outside every exon**, such as a peak in a promoter or a variant in an intron.
- **Its positions are outside the transcript or the isoform** of column 1, or outside its protein, or a protein feature is given on a transcript without a CDS. The protein of an Ensembl or RefSeq transcript does not count its stop codon.

The features that no isoform gets are listed, with the reason and the line of your file, in `layer_custom_left_out.tsv` (in the `layers` folder of the run), and the log of the layer gives the number of features read, written and left out for each reason. With several files, the line is written with the name of its file (`my_m6A_sites.gff3:12`). When none of your files has a feature (an annotation with gene models only), this layer is not made and the run writes no `layer_custom_*` files.

The run stops, and names the lines, when a line has no 9 columns, a wrong start or end, no `ID` or one with spaces, a `PosType` other than `T` or `P`, `tappAS` as source, or a column 1 that is not a chromosome of the genome, a transcript of your annotation, a transcript of the Ensembl or RefSeq annotation of the run or an isoform of the run.
