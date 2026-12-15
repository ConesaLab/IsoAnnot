### Table of contents:

* <a href="#config">Configuration files</a>

    * <a href="#where">Where the configuration comes from</a>

    * <a href="#modify">How to change a value</a>

* <a href="#parameters">Every configuration key</a>

* <a href="#new">A species without a configuration</a>

    * <a href="#steps">Step-by-step guide</a>

    * <a href="#template">Config file template</a>

* <a href="#notes">Notes</a>

* <a href="#layers">Layers available for each species</a>

______________________________________________________________________

<a name="config"></a>

## Configuration files

The options of `isoannot.sh` say what a run annotates (see [Running IsoAnnot](Running-IsoAnnot.md)). The configuration says where the data of each species is and how each layer is made. It is written in YAML files, and every value can also be given on the command line.

<a name="where"></a>

### Where the configuration comes from

```
IsoAnnot/config/
├── species/
│   ├── hsapiens.yaml        # One file per species, read by every run of that species
│   ├── mmusculus.yaml
│   ├── drerio.yaml
│   ├── dmelanogaster.yaml
│   └── athaliana.yaml
└── generic/
    ├── config.yaml          # Settings of every run, whatever the species
    ├── new_species.yaml     # Settings of a species that has no file in species/
    ├── Snakefile_run.smk    # The workflow that isoannot.sh runs
    └── ...
```

A run reads its values from four places. A place that comes later changes the values of the ones before it:

1. `config/generic/config.yaml`: the settings that do not depend on the species. They are in three groups: what the annotation has, how fast the run goes, and the install.
2. `config/species/<species>.yaml`: the file of the species given with `--species`, with the addresses of its databases and the settings of its layers. There is one file per species, whatever the run annotates. A species without a file gets `config/generic/new_species.yaml` (see [A species without a configuration](#new)).
3. The file given with `--configfile`, if there is one. It only needs the keys that change or that are added.
4. The options of `isoannot.sh` and the `key=value` pairs after `--config`.

The layers are not switched in the configuration. Every layer is made, a layer whose data the species does not have is left out with a warning, and a run leaves layers out with `--skip` (see [Leaving layers out](Running-IsoAnnot.md#skip)).

<a name="modify"></a>

### How to change a value

- **For one run**, give it after `--config`: `--config nls_chunks=20 uniprot_match=links`. A value with a space is quoted with its key: `--config "scientific_name=Danio rerio"`.
- **For several runs**, write the keys in a YAML file of your own and give it with `--configfile my_settings.yaml`.
- **For every run of a species**, edit `config/species/<species>.yaml`, for example to move to a newer release of Ensembl.

IsoAnnot checks the configuration when the run starts, before any job:

- A key that is not in the table below stops the run, and the message names the key and the closest known one. A key with a typo is therefore never ignored.
- The values are checked too: the keys that take one of a few values, the numbers, the files of your own, which have to exist, and the addresses of the databases the run uses, which have to be web addresses. Every problem is reported in one message, so they can all be fixed before the run is launched again.
- A run that is not a dry run also checks that InterProScan is installed, unless the run leaves that layer out.

The `settings` of `isoannot_run.yaml`, in the folder of the run, list every value the run used (see [Record of the run](Running-IsoAnnot.md#record)).

<a name="parameters"></a>

## Every configuration key

The table has every key that IsoAnnot knows. "Species file" means that the value depends on the species and is written in `config/species/<species>.yaml`. The other keys have the default shown, which comes from `config/generic/config.yaml`.

| Key | What it is | Values and default |
|-----|------------|--------------------|
| **The run** | *Set by the options of `isoannot.sh`. They can also be given with `--config`* | |
| `species` | The species of the run (`--species`). It chooses the species file, and names the output file and the folders of the run | `hsapiens`, `mmusculus`... or a name of your own. Required |
| `outputdir` | Folder of the run (`--outputdir`) | A folder, one per run. Required |
| `shareddir` | Folder shared by the runs (`--shareddir`): downloads, tools and the NucImport cache (see [The shared folder](Running-IsoAnnot.md#shared)) | A folder. `$ISOANNOT_SHARED`, or `~/.isoannot/` |
| `databases` | The databases the run uses (`--databases`), the main one first (see [What a run annotates](Running-IsoAnnot.md#what)) | `ensembl`, `refseq`, `ensembl,refseq`, `refseq,ensembl` or `none`. With isoforms, the databases of the species file by default |
| `isoforms` | Your isoforms (`--isoforms`), which are then what the run annotates | A GTF (also gzipped) or a FASTA (not gzipped), with its full path. IsoAnnot reads from the file which one it is |
| `annotation` | Your own annotation (`--annotation`): gene models used as a reference, features of your own, or both (see [Using your own annotation as a reference](Using-your-own-annotation-as-a-reference.md) and [Adding your own features](Adding-your-own-features.md)) | A GFF3 or a GTF with its full path, or several files (a list, or separated by commas after `--config`) |
| `genome` | The genome FASTA of a run without the Ensembl database (`--genome`). Not accepted in a run that uses Ensembl | A FASTA, not gzipped, with its full path |
| `chromosome_names` | A table with the other names of each chromosome of the genome (`--chromosome_names`), for inputs that name them in another way (see [Chromosome names](Chromosome-names.md)) | A tab-separated table with its full path |
| `skip_layers` | The layers the run leaves out (`--skip`) | `go`, `reactome`, `interproscan`, `uniprot`, `nls`, `utrscan`, `repeatmasker`, `mirna`, separated by commas. None by default |
| `scratch` | Folder on a local disk where RepeatMasker works (`--scratch`), and where InterProScan writes its temporary files (see [note 5](#note5)) | A folder. The system's temporary folder by default |
| `check_install` | Check that InterProScan is installed before the run starts. `isoannot.sh` sets it in every run that is not a dry run | `true` or `false` |
| **The species** | | |
| `scientific_name` | Scientific name of the species (`--scientific_name`). RepeatMasker chooses its repeat families with it, and Reactome its pathways. Without it, both layers are left out | Species file. `Homo sapiens` |
| `taxonomy_lineage` | NCBI taxonomy IDs of the groups the species belongs to, among the ones of the UTRsite motifs (see [note 10](#note10)). Without it the motifs of every group are kept, with a warning | Species file. `[2759, 33208, 7742, 40674]` for a mammal |
| `ensembl_transcript_versioned` | Whether the number after the dot is part of the Ensembl transcript IDs (see [note 1](#note1)) | `False`. `True` for the species of Ensembl Plants |
| **Addresses of the databases** | *A database is used when its addresses are in the configuration* | |
| `ensembl_genome` | Genome FASTA of Ensembl (see [note 2](#note2)) | Species file. Address of a `.fa.gz` file |
| `ensembl_gtf` | Ensembl annotation | Species file. Address of a `.gtf.gz` file |
| `ensembl_proteins` | Ensembl proteins | Species file. Address of a `.pep.all.fa.gz` file |
| `refseq_gtf` | RefSeq annotation | Species file. Address of a `.gtf.gz` file |
| `refseq_proteins` | RefSeq proteins | Species file. Address of a `.faa.gz` file |
| `refseq_chromosome_names` | NCBI's table of the chromosomes of the assembly and their accessions (`chr2acc`). The RefSeq annotation and the miRNA layer are read with it, so keep it in a run without RefSeq (see [Running with one database](Using-your-own-annotation-as-a-reference.md#onedb)) | Species file. Address of the `chr2acc` file |
| `ensembl_fasta_regex`, `refseq_fasta_regex` | Regular expression that finds the protein ID in the header lines of the protein FASTA of the database, for a FASTA whose headers are not the usual ones | Not set: the usual headers of Ensembl and RefSeq |
| `uniprot_fasta` | FASTA files of the UniProt proteome of the species (see [note 3](#note3)). Without them and `uniprot_dat`, the UniProt layer is left out | Species file. A list of addresses, or of files on disk with their full path, gzipped or not |
| `uniprot_dat` | `.dat` files of the UniProt proteome, which hold the features | Species file. A list, as `uniprot_fasta` |
| **GO and Reactome** | | |
| `biomart_host` | BioMart host of the Ensembl release of your files (see [note 6](#note6)) | Species file. `e115.ensembl.org`; `www.ensembl.org` when it is not set |
| `biomart_dataset` | BioMart dataset of the species. Without it and `biomart_table`, the GO and Reactome layers are left out | Species file. `hsapiens_gene_ensembl` |
| `biomart_table` | Table of genes and GO terms read by the GO and Reactome layers instead of downloading it from BioMart: one saved before (see [note 6](#note6)), or one of your own (see [GO and Reactome without the Ensembl annotation](Using-your-own-annotation-as-a-reference.md#go)) | A table with its full path. Not set |
| `reactome_pathways` | The Reactome file that maps genes to pathways (see [note 4](#note4)). Without it the Reactome layer is left out | Species file. A web address |
| **UniProt and PhosphoSitePlus** | | |
| `uniprot_match` | How the proteins of the run are matched to the UniProt entries whose features they get (see [UniProt and PhosphoSitePlus features](Understanding-the-output-of-IsoAnnot.md#uniprot)) | `id_first` (default): the cross-references of UniProt first, and then the sequence and the position for the proteins left without a match. `links`: only the cross-references, which gives the UniProt lines of v0.9.3. `sequence`: only a protein with exactly the sequence of the entry or of one of its isoforms. With your isoforms, `id_first` and `sequence` also use their ORFs, and a run without one of the databases always does |
| `uniprot_ptm_both_sources` | Write a modification reported by both Swiss-Prot and PhosphoSitePlus once for each source | `False`: one row, with Swiss-Prot as the source |
| `uniprot_phosphosite_dir` | Folder with the PhosphoSitePlus tables you downloaded (see [PhosphoSitePlus files](Dependencies-and-installation.md#psp)). Without the tables only the UniProt features are written | A folder. `phosphosite/` in the shared folder |
| **InterProScan** | | |
| `interproscan_path` | The InterProScan program. A path that is not absolute is taken from the install folder | `software/interproscan/interproscan.sh`, where `InterproScan_install.sh` puts it |
| `pfam_clan_url` | Pfam table of families and clans | The file of the current Pfam release |
| `pfam_clan_desc_url` | Pfam's clan file (`Pfam-C`), which gives the clan names and descriptions written in the clan lines of the GFF3 | The file of the current Pfam release |
| **NLS (NucImport)** | | |
| `nls_model` | NucImport model of the species. Without it the NLS layer is left out | Species file. `Model4` for human and mouse |
| `nls_threshold_import` | Minimum import probability that NucImport gives a protein for its NLS to be written | A number from 0 to 1. `0.7` |
| `nls_threshold_cnls` | Minimum probability that NucImport gives a classical NLS (cNLS) for it to be written | A number from 0 to 1. `0.3` |
| `nls_chunks` | Number of chunks the proteins are split into for NucImport. The chunks run in parallel | A whole number. `50` |
| `nls_java_memory` | Maximum Java memory of each NucImport chunk (`-Xmx`). NucImport needs 2g. Each chunk is a separate Java process, so plan for this amount times the number of cores | A number and a unit. `2g` |
| `nls_cache` | Reuse the NucImport results of earlier runs. NucImport is the longest step of a run (about 5 days for human Ensembl on 32 cores), and its result depends only on the protein sequence. Each run adds its new results to `nucimport_cache/` in the shared folder, and later runs only predict the sequences that are not there yet. A result is only reused with the same `nls_model` and the same NucImport jar | `True`. `False` predicts every protein |
| **UTR motifs (UTRscan)** | | |
| `utrscan_noncoding` | Write the UTRscan motifs of transcripts without a CDS, as `ncRNAmotif` (see [note 10](#note10)) | `True`. `False` leaves them out |
| `utrscan_taxon_filter` | Keep a UTRsite motif only when the species belongs to the group of organisms it is described in (see [note 10](#note10)) | `True`. `False` keeps the motifs of every group |
| `utrscan_chunks` | Number of chunks the transcripts are split into for UTRscan. The chunks run in parallel. UTRscan uses one CPU, and on a whole human transcriptome it used to take most of the run time | A whole number. `50` |
| **Repeats (RepeatMasker)** | | |
| `repeatmasker_dfam` | Dfam repeat families RepeatMasker searches (see [note 5](#note5)) | `curated` (default), or `all` for curated and uncurated |
| `dfam_url`, `dfam_prefix` | Address of the Dfam release and start of the names of its files. A fixed release, so the results do not change when Dfam publishes a new one | Dfam 4.0 |
| `repeatmasker_url`, `repeatmasker_sha256` | Address of the RepeatMasker release that IsoAnnot installs, and its SHA-256 checksum | RepeatMasker 4.2.6 |
| **miRNA binding sites** | *The layer is left out when one of the first four is missing (see [note 8](#note8))* | |
| `mirna_mirwalk_sites` | The miRWalk file of each region: `3UTR`, `5UTR` and `CDS` | Species file (human and mouse). One address per region, which can only be written in a file |
| `mirna_refseq_rna` | The RefSeq mRNAs that miRWalk gives its sites on | Species file. Address of a `rna.fna.gz` file |
| `mirna_refseq_gtf` | The RefSeq annotation that places those mRNAs on the genome | Species file. Address of a `.gtf.gz` file |
| `mirna_regions` | Regions of each isoform where miRNA binding sites are kept | Species file. `["3UTR", "noncoding"]`; also `5UTR`, `CDS` |
| `mirna_mirbase_set` | miRNAs whose sites are kept | `high_confidence` (default) or `all` |
| `mirna_site_types` | Seed match types kept | `canonical` (default), `canonical_6mer` or `all` |
| `mirna_min_score` | Lowest miRWalk binding probability of a site | Species file. A number from 0 to 1 (`0.95`) |
| **Layers made outside IsoAnnot** | | |
| `extra_transcript_layers`, `extra_genomic_layers`, `extra_protein_layers` | Files with annotation lines made outside IsoAnnot, in the format of its layers, which are added to the transcript, genomic or protein block of each isoform. For features of your own, a GFF3 given with `--annotation` is simpler (see [Adding your own features](Adding-your-own-features.md)) | A list of files with their full path, which can only be written in a file. Not set |

Three keys of v0.9.3 do not exist any more: `layer_go`, `repeat_masker` and `reactome: no` switched layers, which `--skip` does now. The other keys that changed their name are listed in the [version history](Version-history.md).

<a name="new"></a>

## A species without a configuration

IsoAnnot comes with the configuration of human, mouse, zebrafish, fruit fly and *Arabidopsis*. A run of any other species is launched with a name of your own after `--species`, and there are two ways to give its data:

- **With your own files**: the genome (`--genome`) and your annotation of the species (`--annotation`). Nothing is downloaded from Ensembl or RefSeq. See [Running without Ensembl and RefSeq](Using-your-own-annotation-as-a-reference.md#nodb).
- **With a configuration file of the species**, given with `--configfile`, which has the addresses of its databases. To keep it for later runs, save it as `config/species/<species>.yaml`: the species is then one more of the list.

In both cases the run starts from `config/generic/new_species.yaml`, which has the settings a new species needs and, as comments, the keys you can add.

<a name="steps"></a>

### Step-by-step guide

1. **Start from a species that is close to yours**:
    ```bash
    cd IsoAnnot/config/species/
    cp hsapiens.yaml stuberosum.yaml
    ```

2. **Find the files of your species** in the FTP sites of the databases:
    - **Ensembl**: https://ftp.ensembl.org/pub/ (or https://ftp.ensemblgenomes.org/ for non-vertebrates)
    - **RefSeq**: https://ftp.ncbi.nlm.nih.gov/genomes/refseq/
    - **UniProt**: https://www.uniprot.org/proteomes (see [note 3](#note3))

3. **Edit the file**: change the scientific name, the lineage, the addresses and the BioMart dataset. Remove the keys the species has no data for (for example `nls_model` and the `mirna_` keys outside human and mouse): the layers that need them are left out with a warning.

4. **Check it with a dry run**, which reads the configuration, reports every problem it finds and lists the jobs without running them:
    ```bash
    ./isoannot.sh --species stuberosum --databases ensembl --outputdir test_run --dry-run
    ```

<a name="template"></a>

### Config file template

The file of *Homo sapiens*, `config/species/hsapiens.yaml`, has every kind of key:

```yaml
scientific_name: Homo sapiens
taxonomy_lineage: [2759, 33208, 7742, 40674]

biomart_host: e115.ensembl.org
biomart_dataset: hsapiens_gene_ensembl

ensembl_proteins: https://ftp.ensembl.org/pub/release-115/fasta/homo_sapiens/pep/Homo_sapiens.GRCh38.pep.all.fa.gz
ensembl_gtf: https://ftp.ensembl.org/pub/release-115/gtf/homo_sapiens/Homo_sapiens.GRCh38.115.chr.gtf.gz
ensembl_genome: https://ftp.ensembl.org/pub/release-115/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz

refseq_proteins: https://ftp.ncbi.nlm.nih.gov/genomes/refseq/vertebrate_mammalian/Homo_sapiens/all_assembly_versions/GCF_000001405.40_GRCh38.p14/GCF_000001405.40_GRCh38.p14_protein.faa.gz
refseq_gtf: https://ftp.ncbi.nlm.nih.gov/genomes/refseq/vertebrate_mammalian/Homo_sapiens/all_assembly_versions/GCF_000001405.40_GRCh38.p14/GCF_000001405.40_GRCh38.p14_genomic.gtf.gz
refseq_chromosome_names: https://ftp.ncbi.nlm.nih.gov/genomes/refseq/vertebrate_mammalian/Homo_sapiens/all_assembly_versions/GCF_000001405.40_GRCh38.p14/GCF_000001405.40_GRCh38.p14_assembly_structure/Primary_Assembly/assembled_chromosomes/chr2acc

uniprot_fasta:
  - https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/reference_proteomes/Eukaryota/UP000005640/UP000005640_9606.fasta.gz
  - https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/reference_proteomes/Eukaryota/UP000005640/UP000005640_9606_additional.fasta.gz

uniprot_dat:
  - https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/reference_proteomes/Eukaryota/UP000005640/UP000005640_9606.dat.gz
  - https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/reference_proteomes/Eukaryota/UP000005640/UP000005640_9606_additional.dat.gz

reactome_pathways: https://reactome.org/download/current/Ensembl2Reactome_All_Levels.txt

nls_model: Model4
nls_threshold_import: 0.7
nls_threshold_cnls: 0.3

mirna_mirwalk_sites:
  5UTR: http://mirwalk.umm.uni-heidelberg.de/download/hsa_miRWalk_5UTR.zip
  CDS:  http://mirwalk.umm.uni-heidelberg.de/download/hsa_miRWalk_CDS.zip
  3UTR: http://mirwalk.umm.uni-heidelberg.de/download/hsa_miRWalk_3UTR.zip
mirna_regions: ["3UTR", "noncoding"]
mirna_mirbase_set: high_confidence
mirna_site_types: canonical
mirna_min_score: 0.95
mirna_refseq_rna: https://ftp.ncbi.nlm.nih.gov/genomes/all/annotation_releases/9606/110/GCF_000001405.40_GRCh38.p14/GCF_000001405.40_GRCh38.p14_rna.fna.gz
mirna_refseq_gtf: https://ftp.ncbi.nlm.nih.gov/genomes/all/annotation_releases/9606/110/GCF_000001405.40_GRCh38.p14/GCF_000001405.40_GRCh38.p14_genomic.gtf.gz
```

A species of Ensembl Plants, such as *Solanum tuberosum* (potato), has fewer keys. It has no NLS model and no miRWalk files, so those two layers are left out:

```yaml
scientific_name: Solanum tuberosum
taxonomy_lineage: [2759, 33090]
ensembl_transcript_versioned: True

biomart_host: plants.ensembl.org
biomart_dataset: stuberosum_eg_gene

ensembl_proteins: https://ftp.ensemblgenomes.org/pub/release-45/plants/fasta/solanum_tuberosum/pep/Solanum_tuberosum.Assembly.pep.all.fa.gz
ensembl_gtf: https://ftp.ensemblgenomes.org/pub/release-45/plants/gtf/solanum_tuberosum/Solanum_tuberosum.Assembly.45.gtf.gz
ensembl_genome: https://ftp.ensemblgenomes.org/pub/release-45/plants/fasta/solanum_tuberosum/dna/Solanum_tuberosum.Assembly.dna.toplevel.fa.gz

refseq_proteins: https://ftp.ncbi.nlm.nih.gov/genomes/refseq/plant/Solanum_tuberosum/latest_assembly_versions/GCF_000226075.1_SolTub_3.0/GCF_000226075.1_SolTub_3.0_protein.faa.gz
refseq_gtf: https://ftp.ncbi.nlm.nih.gov/genomes/refseq/plant/Solanum_tuberosum/latest_assembly_versions/GCF_000226075.1_SolTub_3.0/GCF_000226075.1_SolTub_3.0_genomic.gtf.gz
refseq_chromosome_names: https://ftp.ncbi.nlm.nih.gov/genomes/refseq/plant/Solanum_tuberosum/latest_assembly_versions/GCF_000226075.1_SolTub_3.0/GCF_000226075.1_SolTub_3.0_assembly_structure/Primary_Assembly/scaffold_localID2acc

uniprot_fasta:
  - https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/reference_proteomes/Eukaryota/UP000011115/UP000011115_4113.fasta.gz
  - https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/reference_proteomes/Eukaryota/UP000011115/UP000011115_4113_additional.fasta.gz

uniprot_dat:
  - https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/reference_proteomes/Eukaryota/UP000011115/UP000011115_4113.dat.gz
  - https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/reference_proteomes/Eukaryota/UP000011115/UP000011115_4113_additional.dat.gz

reactome_pathways: https://plantreactome.gramene.org/download/current/Ensembl2PlantReactome_All_Levels.txt
```

This example shows the form of the file. Its addresses are not checked against the current releases of the databases: look for the ones of the release you want.

## Notes

<a name="notes"></a>

1. <a name="note1"></a>**`ensembl_transcript_versioned`**: Ensembl writes the transcript IDs of most species without their version (`ENST00000215919`), and IsoAnnot writes them that way. In the IDs of Ensembl Plants the number after the dot is the isoform (`AT1G01010.1`), so the configuration of a plant has `ensembl_transcript_versioned: True`. RefSeq IDs and the IDs of your isoforms always keep their dots, whatever the value.

2. <a name="note2"></a>**`ensembl_genome`**: 
    - Try `*dna.primary_assembly.fa.gz` first
    - If not available, use `*dna.toplevel.fa.gz`

3. <a name="note3"></a>**Finding UniProt proteome IDs**:
    - Search for your species at https://www.uniprot.org/proteomes
    - Look for "reference proteome" entries
    - Use the proteome ID in the URLs (e.g., `UP000005640` for human)
    - A proteome that you have on disk can be given instead of a URL, as the full path of its FASTA and `.dat` files, gzipped or not: `uniprot_fasta: [/abs/my_proteome.fasta.gz]` and `uniprot_dat: [/abs/my_proteome.dat.gz]`. It is read where it is, and nothing is downloaded from UniProt

4. <a name="note4"></a>**Reactome URLs**:
    - Animals: `https://reactome.org/download/current/Ensembl2Reactome_All_Levels.txt`
    - Plants: `https://plantreactome.gramene.org/download/current/Ensembl2PlantReactome_All_Levels.txt`

5. <a name="note5"></a>**RepeatMasker**:
    - It is made by default. `--skip repeatmasker` leaves it out, and then RepeatMasker and Dfam are not installed.
    - IsoAnnot installs RepeatMasker 4.2.6 from its [GitHub release](https://github.com/Dfam-consortium/RepeatMasker/releases) and downloads the Dfam 4.0 library, both into `tools/` in the shared folder (see [The shared folder](Running-IsoAnnot.md#shared)). The curated families (the default) are a 90 MB download and take 600 MB on disk. `repeatmasker_dfam=all` adds the uncurated ones: a 4.2 GB download (about 40 minutes on our cluster) that takes 25 GB on disk.
    - RepeatMasker writes thousands of small temporary files, which can block a network filesystem (Ceph, NFS, Lustre...) for every user of a cluster. So it works in a folder of its own on a local disk, and only its result is copied to the output folder. The folder is made in the system's temporary folder (`$TMPDIR`, or `/tmp`), or in the folder you give with `--scratch`, and it is removed when RepeatMasker ends. If that folder is on a network filesystem, the run stops before RepeatMasker starts. ⚠️**Warning**: on a cluster, give the local disk of the compute nodes, for example `--scratch /scr_local/$USER`, and never a folder of your home or of the shared storage.
    - Curated families cover human, mouse and zebrafish well (about 1,400 to 2,000 each) but plants hardly at all: Dfam 4.0 has only 9 curated families for *Arabidopsis thaliana*, and 503 uncurated ones. For plants use `repeatmasker_dfam=all`.

6. <a name="note6"></a>**BioMart (`biomart_host` and `biomart_table`)**: the GO and Reactome layers take gene names and GO terms from Ensembl BioMart. IsoAnnot downloads them once, into the shared folder, and both layers read that table.
    - `biomart_host` has to be the BioMart of the Ensembl release of your files, because `www.ensembl.org` always serves the newest release. Ensembl has one host per release: `e115.ensembl.org` for release 115, and `eg62-plants.ensembl.org` for Ensembl Plants 62. It can be written with or without `https://`.
    - If the release of `biomart_host` is not the release in the `ensembl_gtf` URL, the run goes on and shows a warning. Ensembl does not keep an archive of every old release, above all for plants: in that case use `plants.ensembl.org` or `www.ensembl.org`, and expect the warning.
    - To run without internet, or when BioMart is down, save the table once and give it with `biomart_table` (absolute path). Nothing is downloaded then:
    ```bash
    cd IsoAnnot/scripts
    ./save_biomart_tables.py \
        --biomart_host e115.ensembl.org \
        --biomart_dataset hsapiens_gene_ensembl \
        --output /abs/path/hsapiens_e115_biomart.tsv
    ```
    Run it in the `isoannotpy` environment.

    - BioMart needs none of the Ensembl files, so the two layers are also made in a run without the Ensembl database. The columns of the table, and the column where the gene of an isoform is looked for in each kind of run, are in [GO and Reactome without the Ensembl annotation](Using-your-own-annotation-as-a-reference.md#go).

7. <a name="note7"></a>**Transcript sequences of a run that annotates a database**: UTRScan, RepeatMasker and the miRNA layer read the transcripts spliced from the genome (`ensembl_genome`) with the exons of the annotation (`ensembl_gtf` or `refseq_gtf`), so every transcript of the annotation has a sequence and its positions match the exons of the GFF3. The cDNA FASTA files of the databases are not used: the keys `ensembl_cdna` and `refseq_cdna` of earlier versions do not exist any more, and a configuration that still has them stops the run.
    - **Ensembl**: `cdna.all.fa` has no lncRNAs or other non-coding RNAs (39% of the transcripts of human release 115), so they had no UTRScan motif, repeat or miRNA site. The sequences of the transcripts it does have are the same as the ones built from the genome.
    - **RefSeq**: some sequences of NCBI's `rna.fna` differ from the genome (a poly(A) tail, or bases the genome does not have), and their positions did not match the exons of the GFF3.
    - **Known limitation**: a RefSeq transcript whose mRNA differs from the genome is annotated on the sequence built from the genome, not on its mRNA. In human, 0.19% of the RefSeq transcripts have an insertion or a deletion against the genome.

8. <a name="note8"></a>**miRNA binding sites** (human and mouse): the sites come from miRWalk 3 predictions and are placed on every isoform whose sequence contains them.
    - **Seed match type.** A miRNA finds its targets mainly through its seed, nucleotides 2–8. IsoAnnot classifies each site from the miRWalk duplex, following TargetScan: `8mer` (seed 2–8 paired and an A opposite position 1), `7mer-m8` (2–8), `7mer-A1` (2–7 and the A), `6mer` (2–7), `offset-6mer` (3–8), `seed-GU` (seed paired only with G:U wobbles) and `noncanonical`. About 63% of the miRWalk sites are non-canonical; such sites bind Argonaute but have little effect on target levels (Agarwal et al. 2015, *eLife* 4:e05005). By default only `8mer` and `7mer` sites are kept (`mirna_site_types: canonical`); `canonical_6mer` adds the 6mers and `all` keeps every site. For human, the default keeps about 8% of the sites.
    - **miRNAs.** `high_confidence` keeps the miRBase high-confidence miRNAs (814 in human), `all` every miRBase miRNA with experimental evidence (2,482 in human).
    - **Region.** The region is computed for each isoform from its own CDS: `5UTR`, `CDS` (a site that touches the CDS), `3UTR`, or `noncoding` for isoforms without a CDS. Sites in the CDS and the 5′UTR are much less effective than 3′UTR sites, because ribosomes displace the miRNA complex. One miRWalk file is downloaded for each of `3UTR`, `5UTR` and `CDS` in the list (3′UTR only by default, 6.8 GB for human). Sites on non-coding isoforms come from the downloaded files.
    - **In the GFF3**, each site has feature `miRNA_8mer`, `miRNA_7mer`, `miRNA_6mer` or `miRNA_noncanonical`, so the classes can be selected separately in tappAS, and `Desc=<region>_<type>`, e.g. `ID=hsa-miR-21-5p; Desc=3UTR_7mer-A1`.

9. <a name="note9"></a>**Nonsense-mediated decay (NMD)**: a coding isoform gets the `NMD` feature when its stop codon is more than 50 nt before the last exon-exon junction (the 50 nt rule, the same limit as `predicted_NMD` of SQANTI3), in every kind of run. The distance is measured on the spliced transcript. SQANTI3 measures it on the genome, which also counts the introns between the stop codon and the last junction, so an isoform whose stop lies two or more exons before the last one is always a predicted target there. IsoAnnot does not follow it in that case, because the NMD feature is read as biology in tappAS: in human, 141 Ensembl and 99 RefSeq transcripts are not NMD targets on the spliced transcript, the main transcript of NRAS among them (its stop codon is 43 nt before the last junction on the transcript and more than 380 nt on the genome). For a long-read isoform, the `NMD` feature can therefore differ from the `predicted_NMD` column of its SQANTI3 classification.

10. <a name="note10"></a>**UTR motifs (UTRscan)**: UTRscan searches the 59 motifs of UTRsite along each whole transcript, and its catalogue (`software/bin/UtrSite.Command`) says in which UTR each motif acts. IsoAnnot keeps a motif only there: an upstream ORF, an IRES or a TOP tract in the 5′UTR (`uORF`, `5UTRmotif`), a polyadenylation signal or a Musashi element in the 3′UTR (`PAS`, `3UTRmotif`), and the few motifs defined for both in either. A short ORF found after the CDS is therefore not reported as an upstream ORF. Transcripts without a CDS have no UTR: their motifs are written as `ncRNAmotif` (`PAS` for the polyadenylation signal), without the 5′UTR motifs, which act on the translation of a CDS. `utrscan_noncoding: False` leaves them out. The catalogue also gives the group of organisms where each motif is described, as an NCBI taxonomy ID, and a motif is kept only when the species belongs to that group: the SXL binding site of arthropods is not written in a human annotation. The species config says which groups the species belongs to with `taxonomy_lineage`, and nothing is downloaded for it. `utrscan_taxon_filter: False` keeps the motifs of every group, and so does a configuration without `taxonomy_lineage` (a species without a configuration, until you give it), with one `WARNING` line at the start of the run. The log of `layer_utrscan` gives the number of motifs left out for each group. The groups of the catalogue are:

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

<a name="layers"></a>

## Layers available for each species

Every layer is made by default. A layer whose data the species does not have is left out, and the run says so in one `WARNING` line at its start. The table shows what the configurations that come with IsoAnnot produce:

| Layer | Name for `--skip` | Human, mouse | Zebrafish, fruit fly | *Arabidopsis* |
|---|---|---|---|---|
| Exons, junctions, NMD | Cannot be left out | Yes | Yes | Yes |
| UTR motifs (UTRscan) | `utrscan` | Yes | Yes | Yes |
| Repeats (RepeatMasker) | `repeatmasker` | Yes | Yes | Yes |
| Protein domains (InterProScan) | `interproscan` | Yes | Yes | Yes |
| GO terms | `go` | Yes | Yes | Yes |
| Pathways | `reactome` | Reactome | Reactome | Plant Reactome |
| UniProt features, and PTMs from PhosphoSitePlus | `uniprot` | Yes | UniProt only | UniProt only |
| NLS (NucImport) | `nls` | Yes | No | No |
| miRNA binding sites (miRWalk) | `mirna` | Yes | No | No |

- NLS and miRNA sites need `nls_model` and the `mirna_` keys in the species file, which only human and mouse have.
- PhosphoSitePlus is mostly human, mouse and rat. Other species get the PTMs that UniProt reports. Its PTMs need the tables that you download yourself (see [PhosphoSitePlus files](Dependencies-and-installation.md#psp)).
- With `--skip uniprot` the UniProt proteome is still downloaded, because the protein IDs of the GFF3 come from it.
- The five species can be run on a database (`--databases`) or on your isoforms (`--isoforms`). For another species, see [A species without a configuration](#new).
