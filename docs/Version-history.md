# Introduction

This page contains a time-aware (DD/MM/YYYY) account of the **IsoAnnot releases** and of the changes introduced in each of them.

See the dedicated page for [installation instructions](Dependencies-and-installation.md).

[See all IsoAnnot releases](https://github.com/ConesaLab/IsoAnnot/tags)

## IsoAnnot v1.0 [LATEST, date to set]

#### Major changes:
- **A new command line**: `--database` is gone. `--isoforms` says that the run annotates your isoforms, and `--databases` says which databases the run uses (`ensembl`, `refseq`, both or `none`), the main one first: the main database is the one that is annotated in a run without isoforms, and the one your isoforms are compared with otherwise. `--databases refseq,ensembl` with isoforms, which compares them with the RefSeq annotation, is new. `--species` is always given, and it names the output file (`hsapiens_tappas_ensembl_annotation_file.gff3`, before `human_tappas_ensembl_annotation_file.gff3_mod`). The final file ends in `.gff3` now, so tappAS opens it as it is. See [Running IsoAnnot](Running-IsoAnnot.md) and the table of old and new names below.
- **Every layer is made by default, and `--skip` leaves layers out**: `--skip go,reactome` replaces the keys that switched each layer in its own way (`layer_go`, `repeat_masker`, `reactome: no`, removing `nls_model`). A layer that is left out runs none of its jobs and installs none of its tools. A layer whose data the species does not have is left out with a warning.
- **One configuration file per species** (`config/species/hsapiens.yaml`), read by every run of the species, instead of one folder per database and species. The configuration keys with unclear names were renamed, and [Configuration files](Configuration-files.md) has one table with every key.
- **The configuration is checked before the run starts**: a key that IsoAnnot does not know, a value that a key does not take, a file that does not exist, an address that is not one, or InterProScan missing stop the run before any job, and every problem is reported in one message.
- **A simpler run folder**: the final annotation is at the top of the folder given with `--outputdir`, the logs are in `logs/` the tables to read after the run in `reports/` and the files of the steps in `steps/`, with the files computed from the references in `steps/references/`. The folders named after the species and the database (`data/Hsapiens/output/ensembl/`) are gone, and the annotation without `PosType` is deleted when the final file is written.
- **Your own annotation as the reference**: `--genome`, `--annotation` and `--isoforms`, with a name of your own after `--species`, annotate the isoforms of any species from its genome and one annotation file (GFF3 or GTF), without Ensembl and RefSeq, for example a species that is in no database. SQANTI3 classifies the isoforms against the annotation, and an isoform whose ORF is a protein of the annotation takes that protein's ID. With Ensembl or RefSeq in the configuration, your annotation is joined to them, so genes that the databases lack are also known. See [Using your own annotation as a reference](Using-your-own-annotation-as-a-reference.md).
- **Your own features**: a GFF3 of features of your own is written as one more layer of the output, with its own sources and feature types (for example the phosphosites of a proteomics experiment, m6A sites or uORFs). There are three ways to say where a feature is: on the genome, on a transcript or on a protein. A feature given on an Ensembl or RefSeq transcript or protein is placed on every isoform of the run that has that position. The features that cannot be placed are listed in a table with the reason, and the run goes on. See [Adding your own features](Adding-your-own-features.md).
- **One database is enough**: a run needs only the databases it names. A run with `--databases ensembl` no longer reads RefSeq files, and one with `--databases refseq` runs without Ensembl when you give the genome with `--genome`. Before, every species needed the addresses of both. GO terms and Reactome pathways can be written without the Ensembl annotation: from the BioMart dataset of the species by gene name, or from a table of your own with the genes and their GO terms (`biomart_table`). A layer that the run cannot make is left out with a warning at the start of the run that says why.
- **Chromosome names**: the genome of the run decides the chromosome names, and every other input is translated to them (`1`, `chr1` and `NC_000001.11` are the same chromosome). A long-read GTF with `chr1` names no longer has to be renamed by hand. Transcripts on sequences that the genome does not have (spike-ins, scaffolds) are left out and listed, instead of stopping the run. See [Chromosome names](Chromosome-names.md).
- **UniProt and PhosphoSitePlus features by position**: a protein is first matched to UniProt by its ID, then by an identical sequence, then as an exact piece of a UniProt protein. A protein with no match, or whose match has no features, takes the features that the other proteins of the gene place on the same genome position, in the same reading frame and on the same residue. These lines end with the note `(by position)` or `(piece of P15289)` in their description. In the full human runs, the transcripts with UniProt or PhosphoSitePlus features go from 118,472 to 226,237 in Ensembl and from 63,961 to 128,974 in RefSeq. No transcript that had features before lost or changed a line. `uniprot_match: links` gives the lines of v0.9.3.
- **The PhosphoSitePlus tables are not included any more**: PhosphoSitePlus gives them to each user with a login, so you download them once into the shared folder (see [PhosphoSitePlus files](Dependencies-and-installation.md#psp)). Without them the run writes the UniProt features alone.
- **Ensembl non-coding transcripts get UTRscan, RepeatMasker and miRNA features**: the transcript sequences are now built from the genome with the exons of the annotation, as the RefSeq ones, so lncRNAs are included.
- **InterProScan 5.78-109.0** replaces 5.62. The install script is no longer interactive, the disordered regions are the same on every machine, and a run stops when one of the five analyses gives no match at all in 1,000 proteins or more, instead of writing an annotation that silently lacks it. An installation of 5.62 still works, with a warning. TODO: one sentence on the disordered sub-regions, after the decision.

⚠️**Warning**: the commands and the configuration files of v0.9.3 do not work with v1.0. An option or a key of v0.9.3 stops the run with a message that names it, and the table below gives the new name. The output of the same run also differs in the UniProt, UTRscan, RepeatMasker and InterProScan layers, as described above, and in the name of the output file.

| v0.9.3 | v1.0 |
|--------|------|
| `--database ensembl` (or `refseq`) | `--databases ensembl,refseq` (or `refseq,ensembl`) is the same run. `--databases ensembl` uses Ensembl alone |
| `--database mytranscripts --isoforms <file>` | `--isoforms <file>` |
| `--name mybug`, `--species custom` | `--species mybug` |
| `--config layer_go=no reactome=no repeat_masker=False` | `--skip go,reactome,repeatmasker` |
| `config/<database>/<species>/config.yaml` | `config/species/<species>.yaml` |
| Keys `species` (scientific name), `species_name`, `prefix`, `db` | `scientific_name`. The others are gone: `--species` gives the name |
| `transcript_versioned` | `ensembl_transcript_versioned`, only for Ensembl Plants |
| `gtf_cdna`, `fasta_cdna` | `isoforms` |
| `custom_annotation`, `genome_fasta` | `annotation`, `genome` |
| `path_output`, `shared_dir`, `scratch_dir` | `outputdir`, `shareddir`, `scratch` |
| `ensembl_reference`, `refseq_chr_accessions` | `ensembl_genome`, `refseq_chromosome_names` |
| `reactome` | `reactome_pathways` |
| `uniprot_anchor`, `ptm_both_sources` | `uniprot_match`, `uniprot_ptm_both_sources` |
| `mirna_regions_to_use`, `mirna_db_evidence_score_threshold` | `mirna_regions`, `mirna_min_score` |
| `mirwalk_urls`, `rna_fasta_mirwalk`, `gtf_mirwalk` | `mirna_mirwalk_sites`, `mirna_refseq_rna`, `mirna_refseq_gtf` |
| `transcript_gtf`, `genomic_gtf`, `protein_gtf` | `extra_transcript_layers`, `extra_genomic_layers`, `extra_protein_layers` |
| `ensembl_cdna`, `refseq_cdna`, `biomart_schema` | Removed: no rule read them |

#### Minor fixes/enhancements:
- New options: `--databases`, `--skip`, `--genome`, `--annotation` (repeat it for several files), `--isoforms`, `--scientific_name` and `--help`.
- New options `--cores`, `--dry-run` and `--force`, so the launcher is no longer edited to set the cores, to list the jobs of a run or to run every job again.
- IsoAnnot stops before the run starts when the command has an option it does not know or an option without its value. Before, a typo was ignored and the run went on with the default. The messages of the launcher go to the standard error.
- `--isoforms` takes a GTF or a FASTA whatever the name of the file: IsoAnnot reads from the file which one it is.
- `--configfile` adds to the configuration of the species, instead of replacing it.
- UTR motifs are kept only for the organisms they are described in (`taxonomy_lineage`), so a human annotation has no motifs described only in insects.
- A chromosome named with an accession keeps its name in the `Chr=` field (`Chr=NC_000022.11`).
- A table says how each protein was matched to UniProt (`uniprot_protein_match.tsv`), and another lists the transcripts that take nothing by position because their protein does not fit their CDS (`uniprot_position_skipped.tsv`).
- Glycosylation sites keep their whole description (`N-Linked (Glcnac...) Asparagine`), which was cut at the first dot.
- UniProt files can be given from disk, not only as web addresses.
- The configuration keys of the unused cDNA downloads (`ensembl_cdna`, `refseq_cdna`) were removed.

#### TODO before the release (from the draft of the release notes):
- TODO: the result of the reference panel with InterProScan 5.78.
- TODO: the GFF3 size of the fly and Arabidopsis long-read runs without databases.
- TODO: the full-size numbers of the hold-out test of the features placed by position.
- TODO: the size at full scale of the PhosphoSitePlus sites on a codon split by an intron that are not written.

> [Download release](https://github.com/ConesaLab/IsoAnnot/releases/tag/v1.0)

_______

## IsoAnnot v0.9.3 (04/12/2026)

#### Major changes:
- **Run folders**: `--outputdir` is required. Each run keeps its results, logs, intermediate files and Snakemake's working files in that folder, so the installation folder can be read-only (for example, a shared installation on a cluster). A run folder is locked while a run works in it, so a second run in the same folder is refused instead of overwriting the first. After a killed job, `isoannot.sh --unlock` (with the same options) removes the lock, and the run can be resumed.
- **The shared folder**: `--shareddir` (default: `$ISOANNOT_SHARED`, or `~/.isoannot/`) keeps what every run can reuse: the reference downloads, in one folder per species, source and release (`references/Hsapiens/ensembl-115/`), Dfam and RepeatMasker (`tools/`), the NucImport cache and the conda environments. A run in a new folder downloads and installs nothing that is already there. See [The shared folder](Running-IsoAnnot.md#shared).
- **UtrScan runs on chunks of the transcripts in parallel** (`utrscan_chunks`, 50 by default). On the full human Ensembl transcripts it gives exactly the same 3,755,124 hits in 63 minutes instead of 14.5 hours, so a full human run takes about 3.5 hours instead of 14.6 when NucImport results are reused.
- **False coiled coils are left out**: the coiled-coil program of InterProScan 5.62 reads past the end of each protein and reports short coiled coils at the last residue of some proteins, which change from run to run. IsoAnnot now leaves out the COILS matches shorter than the 21-residue window that end at the last residue of the protein: 3,444 lines in a full human Ensembl run and 1,960 in a RefSeq run. This is the only change in the output.

⚠️**Warning**: give `--outputdir` in every call, and `--scratch` with a folder on a local disk when RepeatMasker is on (on a cluster, the local disk of the compute node). Finish the runs in progress before you update: a run folder resumed with a newer version can download its references again.

#### Minor fixes/enhancements:
- Each run writes `isoannot_run.yaml` in its folder, at the start and at the end: the IsoAnnot version, the command, the state of the run (running, finished or failed), every setting, and each reference file with its address, path, date, size and md5.
- Each folder of the shared folder has a `downloaded_from.tsv` table with the address and the day of download of its files. A run stops when it asks for a file that is already in the shared folder but came from another address.
- Every download, decompressed copy and tool installation is written under a temporary name and moved into place when it is complete, so a run never reads a half-written file from another run.
- Downloads run one at a time, and a download is tried again (up to 20 times over about 3 minutes) when the server refuses the connection or answers that it is busy, instead of stopping the run.
- A Reactome address that returns an error now stops the run instead of saving the error page as the table.
- Output folders of older versions keep their downloads inside them. They are not moved to the shared folder, and a new run downloads the references once.

> [Download release](https://github.com/ConesaLab/IsoAnnot/releases/tag/v0.9.3)

_______

## IsoAnnot v0.9.2 (26/11/2026)

#### Major changes:
- **Run time**: a full human run that reuses earlier NucImport results takes under a day (about five days in v0.9.1), and the GFF3 is 1.5–2.6 GB instead of 12–15 GB. UniProt and PhosphoSitePlus features are looked up by protein, or by genomic position for novel ORFs: 11 minutes instead of 34 hours for human Ensembl, with identical output. The miRNA layer is sorted in 22 minutes instead of 33 hours. Long-read ORFs are matched to reference proteins 40 times faster.
- **NucImport results are kept and reused** (`nls_cache`, on by default). The prediction depends only on the protein sequence, so later runs (another database, a new release, long-read ORFs identical to a reference protein) only predict new sequences.
- **miRNA binding sites**: by default the layer keeps the canonical seed matches (8mer, 7mer-m8, 7mer-A1) of miRBase high-confidence miRNAs, in the 3′UTR of coding isoforms and in non-coding isoforms. The region is computed from each isoform's own CDS. Each class is a separate feature (`miRNA_8mer`, `miRNA_7mer`) so it can be selected in tappAS. Other regions, 6mer and non-canonical sites, and all miRBase miRNAs are options (`mirna_regions_to_use`, `mirna_site_types`, `mirna_mirbase_set`).
- **UniProt features of alternative isoforms** are transferred through the genome with a reading-frame check, instead of reusing the residue numbers of the canonical isoform. In a full human run, the proteins with features at a wrong residue went from 36,089 to 764.
- **NMD** is predicted when the stop codon lies more than 50 nt upstream of the last exon–exon junction, measured on the spliced transcript (before: on the genome, introns included). This differs from SQANTI3 on purpose.
- **UTR motifs** are kept only in the UTR where UTRsite says they act (e.g. uORFs only in the 5′UTR): 1.1 million lines instead of 2.8 million in human Ensembl. Motifs on non-coding transcripts are written as `ncRNAmotif` (`utrscan_noncoding`).
- **RepeatMasker is on by default.** IsoAnnot installs RepeatMasker 4.2.6 and the curated Dfam 4.0 families itself (`repeatmasker_dfam: all` adds the uncurated ones). It works in a folder on a local disk (`--scratch`), and the run stops if that folder is on a network filesystem, because its temporary files can block a shared cluster filesystem.

#### Minor fixes/enhancements:
- Different miRNAs binding at the same position are no longer merged into one line, and RefSeq transcripts that NCBI also places on alternate loci keep their sites.
- A modification reported by both Swiss-Prot and PhosphoSitePlus is written once, as Swiss-Prot (`ptm_both_sources: True` keeps both).
- Identifiers with spaces, such as `(Microbial infection) Phosphoserine`, are written as `ID=Phosphoserine` with the note in `Desc`, so tappAS loads the GFF3 of a full run.
- Protein identifiers keep the version form of their annotation: Ensembl without version, RefSeq with version (`NP_000398.1`), Ensembl Plants with the isoform number.
- `mytranscripts`: the `protein` line has the number of amino acids, not the genomic span of the CDS.
- RefSeq mode reads transcript sequences spliced from the genome with the RefSeq exons, so transcript positions match the exons tappAS draws.
- The GO and Reactome layers use the BioMart of the Ensembl release of the input files (`biomart_host`, e.g. `e115.ensembl.org`), downloaded once per output folder, and warn when the releases differ.
- `mytranscripts` detects FASTA or GTF input from the file content and stops at the start on FASTQ. The human configuration uses Ensembl 115.
- SQANTI3 6.1 and Snakemake 8.28, from `conda-forge` and `bioconda` only.
- `isoannot.sh --version` prints the version, and every run prints it first.
- InterProScan lines are written in a fixed order.

> [Download release](https://github.com/ConesaLab/IsoAnnot/releases/tag/v0.9.2)

_______

## IsoAnnot v0.9.1 (23/11/2026)

#### Major changes:
- **Protein identifiers** are no longer cut to one character (`ID=E`). They are chosen by exact sequence (Swiss-Prot, TrEMBL, then the Ensembl/RefSeq protein), in the legacy tappAS format: `ID=Q9HBE1-4; Desc=ENSP00000215919` ([issue #10](https://github.com/ConesaLab/IsoAnnot/issues/10)).
- **Protein coordinates are integers**, which IsoAnnotLite requires ([issue #10](https://github.com/ConesaLab/IsoAnnot/issues/10)).
- **The `transcript` line is always first** in each transcript block, as tappAS requires, and the file is no longer truncated at an unknown feature.
- **The NLS layer is no longer empty**, and InterProScan results are complete when it runs in several pieces.
- **RefSeq mode produces output.** Chromosome names were translated in the wrong direction, which left the classification and most layers empty. *D. melanogaster* keeps its chromosome arms, and zebrafish uses GRCz11 throughout.
- **`mytranscripts`: ORFs are matched to reference proteins.** Before, every protein was reported as novel.

#### Minor fixes/enhancements:
- No duplicate Reactome and Pfam clan lines. Clans carry their name and description, and coiled coils use the ID `Coil` (tappAS rejects IDs with spaces).
- `--config` accepts several `key=value` pairs, and a relative `--outputdir` works.
- BioMart failures are retried or avoided with a saved table (`biomart_table`).

> [Download release](https://github.com/ConesaLab/IsoAnnot/releases/tag/v0.9.1)

_______
