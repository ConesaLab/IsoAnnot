### Table of contents:

* <a href="#output">Output</a>

    * <a href="#structure">Output structure</a>

    * <a href="#main">Main output files</a>

        * <a href="#primary">Final annotation file</a>

* <a href="#gff3">Understanding the GFF3 annotation file</a>

    * <a href="#uniprot">UniProt and PhosphoSitePlus features</a>

______________________________________________________________________

<a name="output"></a>

## Output

<a name="structure"></a>

### Output structure

IsoAnnot writes everything a run makes in the folder given with `--outputdir`. The final annotation is at the top of that folder, and the files of the steps are in `steps/`:

```
<output_dir>/
├── <species>_tappas_<db>_annotation_file.gff3   # Final annotation (main output)
├── isoannot_run.yaml                            # Record of the run: settings, reference files and state
├── reports/                                     # Tables to read after the run
│   ├── uniprot_protein_match.tsv                # How each protein was matched to UniProt
│   ├── uniprot_position_skipped.tsv             # Transcripts that take no UniProt feature by position
│   ├── isoforms_not_in_genome.tsv               # Isoforms on sequences the genome does not have (isoforms given as a GTF)
│   └── custom_features_left_out.tsv             # Features of your own that no isoform gets (--annotation with features)
├── logs/                                        # One log per step (<step>.log)
└── steps/                                       # Files of the steps of the run
    ├── references/                              # Files IsoAnnot computes from the references
    │   ├── chromosome_names.tsv                 # Chromosome names of the run
    │   ├── ensembl/
    │   ├── refseq/
    │   └── uniprot/
    ├── layers/                                  # One file per annotation layer (layer_go.gtf, layer_uniprot.gtf...)
    ├── interproscan/                            # InterProScan results
    ├── nls/                                     # NucImport results
    ├── repeat_masker/                           # RepeatMasker results
    ├── utrscan/                                 # UtrScan results
    └── ...                                      # Tables of the steps (SQANTI3 files in a run of your isoforms)
```

**Directory naming**:

- `<species>`: The species given with `--species` (e.g., `hsapiens`, `mmusculus`, `stuberosum`)
- `<db>`: What the run annotated: `ensembl` or `refseq` for the transcripts of that database (the first one of `--databases`), and `mytranscripts` for your isoforms (`--isoforms`). This page calls them `ensembl`, `refseq` and `mytranscripts` runs

<a name="main"></a>

### Main output files

<a name="primary"></a>

#### Final annotation file

**File**: `<species>_tappas_<db>_annotation_file.gff3`

This is the main output file, with the annotation of every isoform. It is the file to load in tappAS.

**Example**: `hsapiens_tappas_ensembl_annotation_file.gff3`

**Location**: `<output_dir>/`, the folder given with `--outputdir`

**Content**: GFF3-formatted annotation with:

- Gene and transcript structures
- Protein-coding predictions
- Functional annotations from multiple databases
- Structural features
- Post-translational modifications
- `PosType` in every line, which says whether its positions are on the transcript (`T`), the protein (`P`) or the genome (`G`), or that the feature has no position (`N`). tappAS needs it

The run folder also has the record of the run, `isoannot_run.yaml` (see [Record of the run](Running-IsoAnnot.md#record)). The files that every run can reuse are kept in the shared folder (see [The shared folder](Running-IsoAnnot.md#shared)).

<a name="gff3"></a>

## Understanding the GFF3 annotation file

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
- Other PTMs from PhosphoSitePlus, when the run has its tables (see [PhosphoSitePlus files](Dependencies-and-installation.md#psp))

<a name="proteinids"></a>**Protein IDs**: the `CDS` and `protein` lines of a coding transcript have the same attributes, for example `ID=Q9HBE1-4; Desc=ENSP00000215919`.

* `ID` is one identifier of the protein sequence of the transcript. IsoAnnot looks for proteins with exactly the same sequence and picks SwissProt first, then TrEMBL, then Ensembl (`ensembl` runs) or RefSeq (`refseq` runs). In `mytranscripts` runs, Ensembl comes before RefSeq, and the proteins of your own annotation (`--annotation`) come after both: `ID=MYGENE1.t1` when no database has that sequence.
* `Desc` lists the other identifiers of that sequence, separated by commas. It is left out when there are none.
* All transcripts that encode the same protein get the same `ID` and `Desc`, so tappAS treats them as one protein.
* When the reference protein is not found in `parsed_databases.json`, `ID` is the reference protein of the transcript (`ensembl` and `refseq` runs). In `mytranscripts` runs, an ORF with no protein of the same sequence in `parsed_databases.json` gets `Protein_<isoform>`.
* Ensembl and RefSeq IDs found through the sequence are written without their version (`NP_000005`), as in `parsed_databases.json`. The reference protein used when there is no match is written as in the classification file, so in `refseq` runs it keeps its version (`NP_000005.3`). In Ensembl Plants, where protein IDs are transcript IDs, an ID without version looks like the gene ID (`AT1G01020`).

The lines of each transcript start with its `transcript` line, followed by the transcript, genomic and protein features, as in the legacy tappAS files. tappAS needs the `transcript` line first in each block.

<a name="uniprot"></a>

### UniProt and PhosphoSitePlus features

UniProt gives the features of a protein (modified residues, binding sites, regions, motifs...) as positions on its sequence, and PhosphoSitePlus does the same for its modifications. To write them on a transcript, IsoAnnot first has to match the protein of the transcript to a UniProt protein. It does it in tiers (`uniprot_match: id_first`, the default). Each tier only takes the proteins that the tiers before it left without a match:

1. **The ID.** A protein that a UniProt entry lists in its cross-references to Ensembl or RefSeq gets the features of that entry, and nothing else. Its lines are the ones of v0.9.3. The sequences are still compared: the cross-reference is not used when they differ in length or in more than 3 residues. An entry without features, as many unreviewed (TrEMBL) entries, gives the protein nothing. So does an alternative isoform in some cases: UniProt numbers the features on the canonical sequence of an entry, so the isoform gets them through the protein listed for the canonical sequence, and the annotations may have no such protein.
2. **The identical sequence.** A protein that has exactly the sequence of a UniProt entry, or of one of its isoforms, gets the features of that entry.
3. **An exact piece of a UniProt protein.** A protein that is a UniProt protein without a part at the start, at the end or both, with no other difference, gets the features that lie entirely inside the piece, at their position in the piece. A feature that the start or the end of the piece cuts is left out. The first residue of the protein is not compared, because annotations write an `M` or an `X` there by convention. The piece has at least 30 residues after it. Only the main sequence of each UniProt protein is used, not its isoforms. A protein that contains a whole UniProt protein is not matched. A protein that is a piece of two UniProt proteins, or of one at two places, gets nothing in this tier.
4. **The position on the genome** (`ensembl` and `refseq` runs). A protein with no match gets the features that the other proteins of the run place inside its coding region, when the codons of the feature are codons of the transcript, in the same reading frame, and the residues are the same. In `mytranscripts` runs the ORFs that no database has already took the features at their position, without a note, and they still do. They also need the same reading frame, which v0.9.3 did not check: it only compared the residues.

The residue numbers of a feature taken by position come from counting the codons of the coding region of the transcript, so two things are checked first:

* **A coding region that starts inside a codon** (an incomplete 5' end: `cds_start_NF` in Ensembl, phase 1 or 2 in the first CDS line of the GTF). The codons are counted from the first complete one. Ensembl, UniProt and the proteins that IsoAnnot translates from your own annotation write the incomplete codon as an `X` at the start of the protein, so the first complete codon is residue 2.
* **A protein that does not have one residue per codon** (for example a RefSeq protein that is longer than its coding region on the genome). The count cannot be trusted, so the transcript takes no features by position. The features through its own match are not affected. The log has one warning with the number of transcripts, and `reports/uniprot_position_skipped.tsv` lists them (transcript, protein, residues of the protein, bases of the coding region and phase of the first codon). A residue more is accepted for an incomplete last codon, and a residue less when the coding region includes the stop codon.

A match of tiers 1 to 3 has priority when it gives features. A protein that gets no feature at all through its match (the entry has none, the isoform has no canonical protein, or no feature lies inside the piece) is treated as a protein without a match: it gets features by position, as in tier 4 and with the same note, in every kind of run. A protein that gets one feature through its match takes nothing by position.

In `mytranscripts` runs, the ORF of an isoform has no ID that UniProt can list. It counts as matched by ID when an Ensembl or RefSeq protein that UniProt lists has exactly its sequence.

The features of tiers 3 and 4 say so at the end of their `Desc`, which is the text that tappAS shows for a feature. The `ID` and the `Name` are the ones of any other feature of that kind:

```
NM_900001.1	UniProtKB/Swiss-Prot_Phosphosite	PTM	37	37	.	.	.	ID=Phosphoserine; Name=Phosphoserine; Desc=Phosphoserine_SwissProt; PosType=P
XM_900007.1	UniProtKB/Swiss-Prot_Phosphosite	PTM	3	3	.	.	.	ID=Phosphoserine; Name=Phosphoserine; Desc=Phosphoserine_SwissProt (piece of P0SYA1); PosType=P
XM_900008.1	UniProtKB/Swiss-Prot_Phosphosite	PTM	37	37	.	.	.	ID=Phosphoserine; Name=Phosphoserine; Desc=Phosphoserine_SwissProt (by position); PosType=P
```

* `(piece of P0SYA1)`: the feature was placed through a protein that is a piece of the UniProt protein `P0SYA1` (tier 3).
* `(by position)`: the protein of the transcript has no match (tier 4), or its match gives it no features, and the feature comes from another protein at the same codons.
* A partial match does not change the protein ID of the transcript: the `CDS` and `protein` lines keep the ID described above, and never get the UniProt ID of the protein they are a piece of.

`reports/uniprot_protein_match.tsv` lists every protein of the run (Ensembl, RefSeq, your own annotation and, in `mytranscripts` runs, the ORFs of your isoforms) with its match:

| Column | Content |
|---|---|
| `protein` | The protein ID, without its version for Ensembl and RefSeq |
| `match` | `id`, `id_isoform` (matched by ID to an alternative isoform of an entry whose canonical sequence has no protein matched by ID), `sequence`, `fragment`, `several_fragments` (a piece of two UniProt proteins, or of one at two places) or `none` |
| `uniprot` | The UniProt ID or IDs, or `NA` |
| `uniprot_residues` | For a piece, the residues of the UniProt protein that it has (`35-150`) |

The proteins with `none` and `several_fragments` are the ones left without a match. In the `ensembl` and `refseq` runs they get features by position when another protein of the run has them at the same codons, and no UniProt features otherwise. The proteins with `id`, `id_isoform`, `sequence` and `fragment` get features by position in every kind of run, but only when they have none through their match: the table still says how they were matched, and the note `(by position)` on their lines says where the features come from. The log of the run (`logs/get_genomic_coordinates.log`) has the number of proteins of each tier.

`uniprot_match: links` turns the tiers 2 to 4 off and gives the UniProt and PhosphoSitePlus lines of v0.9.3. The matches by sequence and by position add lines, mostly in `refseq` runs, where many predicted proteins (`XP_`) have no cross-reference in UniProt.

**Example lines** of the final file, for one transcript of the small test dataset (some exon and junction lines left out). The columns are tab-separated: seqid, source, feature, start, end, score, strand, phase and attributes.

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
