### Table of contents:

* <a href="#config">Configuration files</a>

    * <a href="#where">Where to find config files</a>

    * <a href="#modify">How to modify config files</a>

    * <a href="#generic">Generic configuration</a>

* <a href="#new">Creating a new config file</a>

    * <a href="#steps">Step-by-step guide</a>

    * <a href="#template">Config file template</a>

    * <a href="#parameters">Configuration parameters explained</a>

* <a href="#layers">Layers available for each species</a>

______________________________________________________________________

<a name="config"></a>

## Configuration files

Configuration files control how IsoAnnot processes data for each species and database combination. Snakemake configuration files in IsoAnnot use the YAML file format and are organized on a per-species basis.

<a name="where"></a>

### Where to find config files

Configuration files are organized in a hierarchical directory structure:

```
IsoAnnot/config/
├── ensembl/
│   ├── hsapiens/
│   │   ├── config.yaml
│   │   └── Snakefile.smk
│   ├── mmusculus/
│   │   ├── config.yaml
│   │   └── Snakefile.smk
│   └── ...
├── refseq/
│   ├── hsapiens/
│   │   ├── config.yaml
│   │   └── Snakefile.smk
│   └── ...
├── mytranscripts/
│   ├── hsapiens/
│   │   ├── config.yaml
│   │   └── Snakefile.smk
│   └── ...
└── generic/
    ├── config.yaml          # Generic settings
    ├── Snakefile.smk        # Main workflow
    ├── Snakefile_ensembl.smk
    ├── Snakefile_refseq.smk
    └── Snakefile_mytranscripts.smk
```

**Path structure**: `config/<database>/<species>/config.yaml`

**Examples**:

- Human Ensembl: `config/ensembl/hsapiens/config.yaml`
- Mouse RefSeq: `config/refseq/mmusculus/config.yaml`
- Custom human transcripts: `config/mytranscripts/hsapiens/config.yaml`

<a name="modify"></a>

### How to modify config files

To modify an existing configuration:

1. Navigate to the config file:
    ```bash
    cd IsoAnnot/config/<database>/<species>/
    nano config.yaml
    ```

2. Edit parameters as needed (see [Configuration parameters explained](#parameters))

3. Save the file

4. Run IsoAnnot with the updated configuration:
    ```bash
    cd IsoAnnot
    ./isoannot.sh --database <database> --species <species>
    ```

**Common modifications**:

- Update database URLs to newer releases
- Change file paths for custom data
- Adjust species-specific parameters
- Modify the `transcript_versioned` flag

<a name="generic"></a>

### Generic configuration

The generic configuration file (`config/generic/config.yaml`) contains global settings used across all species:

```yaml
interproscan_path: "software/interproscan/interproscan.sh"
pfam_clan_url: ftp://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/Pfam-A.clans.tsv.gz
pfam_clan_desc_url: https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/Pfam-C.gz
dir_sqanti: "scripts/sqanti3/"
nls_chunks: 50
nls_java_memory: 2g
nls_cache: True
utrscan_chunks: 50
```

**Key parameters**:

- `interproscan_path`: Path to InterProScan executable
- `pfam_clan_url`: URL of the Pfam family-to-clan table
- `pfam_clan_desc_url`: URL of Pfam's clan file (`Pfam-C`), which gives the clan names and descriptions written in the clan lines of the GFF3
- `dir_sqanti`: Directory containing SQANTI3 scripts
- `nls_chunks`: Number of chunks the proteins are split into for NucImport. The chunks run in parallel.
- `utrscan_chunks`: Number of chunks the transcripts are split into for UTRscan. The chunks run in parallel. UTRscan uses one CPU, and on a whole human transcriptome it used to take most of the run time.
- `nls_java_memory`: Maximum Java heap of each NucImport run (`-Xmx`). NucImport needs 2g. Each chunk is a separate Java process, so plan for this amount times the number of cores.
- `nls_cache`: Reuse NucImport results from earlier runs (`True` by default). NucImport is the longest step of a run (about 5 days for human Ensembl on 32 cores), and its result depends only on the protein sequence. Each run adds its new results to `nucimport_cache/` in the shared folder (see [The shared folder](Running-IsoAnnot.md#shared)), and later runs that use the same shared folder only predict the sequences that are not there yet: another Ensembl release, the RefSeq proteins, or `mytranscripts` ORFs identical to a reference protein. The store files can be copied to the `nucimport_cache/` of another shared folder to share them. A result is only reused with the same `nls_model` and the same NucImport jar. Set `nls_cache=False` to predict every protein.

<a name="new"></a>

## Creating a new config file

To enable IsoAnnot for a new species, you need to create configuration files with links to all required data sources.

<a name="steps"></a>

### Step-by-step guide

1. **Choose a template**: Use an existing species config as a starting point
    ```bash
    cd IsoAnnot/config/<database>/
    mkdir <new_species>
    cp hsapiens/config.yaml <new_species>/
    cp hsapiens/Snakefile.smk <new_species>/
    ```

2. **Find required files**: Browse the appropriate database FTP site to locate files for your species:
    - **Ensembl**: https://ftp.ensembl.org/pub/ (or https://ftp.ensemblgenomes.org/ for non-vertebrates)
    - **RefSeq**: https://ftp.ncbi.nlm.nih.gov/genomes/refseq/

3. **Edit the config file**: Update all species-specific parameters (see template below)

4. **Verify the configuration**: Check that all URLs are valid and accessible

5. **Test the configuration**: Run IsoAnnot with the new configuration

<a name="template"></a>

### Config file template

Here's a complete template for creating a new species configuration. The example below shows the config file format for *Homo sapiens* (human) using Ensembl, which is located in `config/ensembl/hsapiens/config.yaml`:

```yaml
species:  Homo sapiens
species_name: human
taxonomy_lineage: [2759, 33208, 7742, 40674]

biomart_host: e108.ensembl.org
biomart_dataset: hsapiens_gene_ensembl

ensembl_proteins: ftp://ftp.ensembl.org/pub/release-108/fasta/homo_sapiens/pep/Homo_sapiens.GRCh38.pep.all.fa.gz
ensembl_gtf:  ftp://ftp.ensembl.org/pub/release-108/gtf/homo_sapiens/Homo_sapiens.GRCh38.108.chr.gtf.gz
ensembl_reference: ftp://ftp.ensembl.org/pub/release-108/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz 

prefix: Hsapiens
db: ensembl
transcript_versioned: False

refseq_protein_dir: ftp://ftp.ncbi.nlm.nih.gov/refseq/H_sapiens/mRNA_Prot/
refseq_protein_fasta: ftp://ftp.ncbi.nlm.nih.gov/genomes/refseq/vertebrate_mammalian/Homo_sapiens/all_assembly_versions/GCF_000001405.40_GRCh38.p14/GCF_000001405.40_GRCh38.p14_protein.faa.gz
refseq_gtf: ftp://ftp.ncbi.nlm.nih.gov/genomes/refseq/vertebrate_mammalian/Homo_sapiens/all_assembly_versions/GCF_000001405.40_GRCh38.p14/GCF_000001405.40_GRCh38.p14_genomic.gtf.gz
refseq_chr_accessions: ftp://ftp.ncbi.nlm.nih.gov/genomes/refseq/vertebrate_mammalian/Homo_sapiens/all_assembly_versions/GCF_000001405.40_GRCh38.p14/GCF_000001405.40_GRCh38.p14_assembly_structure/Primary_Assembly/assembled_chromosomes/chr2acc

uniprot_fasta:
  - ftp://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/reference_proteomes/Eukaryota/UP000005640/UP000005640_9606.fasta.gz
  - ftp://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/reference_proteomes/Eukaryota/UP000005640/UP000005640_9606_additional.fasta.gz

uniprot_dat:
  - ftp://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/reference_proteomes/Eukaryota/UP000005640/UP000005640_9606.dat.gz
  - ftp://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/reference_proteomes/Eukaryota/UP000005640/UP000005640_9606_additional.dat.gz

reactome: https://reactome.org/download/current/Ensembl2Reactome_All_Levels.txt
```

For a conventional species having all the required files in both RefSeq and Ensembl databases, the procedure should be as easy as changing human references and links to the other organism. You would need to:

1. Modify the prefix, scientific name, common name
2. Browse the RefSeq/Ensembl FTP sites to find the correct URLs for each required file
3. Update the BioMart dataset identifier

Here's another example for *Solanum tuberosum* (potato):

```yaml
species: Solanum tuberosum
species_name: potato
taxonomy_lineage: [2759, 33090]

biomart_host: plants.ensembl.org
biomart_dataset: stuberosum_eg_gene

ensembl_proteins: ftp://ftp.ensemblgenomes.org/pub/release-45/plants/fasta/solanum_tuberosum/pep/Solanum_tuberosum.Assembly.pep.all.fa.gz
ensembl_gtf: ftp://ftp.ensemblgenomes.org/pub/release-45/plants/gtf/solanum_tuberosum/Solanum_tuberosum.Assembly.45.gtf.gz
ensembl_reference: ftp://ftp.ensemblgenomes.org/pub/release-45/plants/fasta/solanum_tuberosum/dna/Solanum_tuberosum.Assembly.dna.toplevel.fa.gz

prefix: Stuberosum
db: ensembl
transcript_versioned: True

refseq_protein_dir: ftp://ftp.ncbi.nlm.nih.gov/genomes/refseq/plant/Solanum_tuberosum/latest_assembly_versions/GCF_000226075.1_SolTub_3.0/
refseq_protein_fasta: ftp://ftp.ncbi.nlm.nih.gov/genomes/refseq/plant/Solanum_tuberosum/latest_assembly_versions/GCF_000226075.1_SolTub_3.0/GCF_000226075.1_SolTub_3.0_protein.faa.gz
refseq_chr_accessions: ftp://ftp.ncbi.nlm.nih.gov/genomes/refseq/plant/Solanum_tuberosum/latest_assembly_versions/GCF_000226075.1_SolTub_3.0/GCF_000226075.1_SolTub_3.0_assembly_structure/Primary_Assembly/scaffold_localID2acc
refseq_gtf: ftp://ftp.ncbi.nlm.nih.gov/genomes/refseq/plant/Solanum_tuberosum/latest_assembly_versions/GCF_000226075.1_SolTub_3.0/GCF_000226075.1_SolTub_3.0_genomic.gtf.gz

uniprot_fasta:
  - ftp://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/reference_proteomes/Eukaryota/UP000011115/UP000011115_4113.fasta.gz
  - ftp://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/reference_proteomes/Eukaryota/UP000011115/UP000011115_4113_additional.fasta.gz

uniprot_dat:
  - ftp://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/reference_proteomes/Eukaryota/UP000011115/UP000011115_4113.dat.gz
  - ftp://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/reference_proteomes/Eukaryota/UP000011115/UP000011115_4113_additional.dat.gz

reactome: https://plantreactome.gramene.org/download/current/Ensembl2PlantReactome_All_Levels.txt
```

<a name="parameters"></a>

### Configuration parameters explained

| Parameter | Description | Example |
|-----------|-------------|---------|
| `species` | Full scientific name | `Homo sapiens` |
| `species_name` | Common name (lowercase) | `human` |
| `taxonomy_lineage` | NCBI taxonomy IDs of the groups the species belongs to, among the ones of the UTRsite motifs (see [note 10](#note10)). Without it the motifs of every group are kept, with a warning | `[2759, 33208, 7742, 40674]` for a mammal |
| `biomart_host` | BioMart host of the Ensembl release of your files (see [note 6](#note6)) | `e115.ensembl.org` |
| `biomart_dataset` | BioMart dataset identifier | `hsapiens_gene_ensembl` |
| `ensembl_proteins` | Ensembl protein FASTA file URL | URL to .fa.gz file |
| `ensembl_gtf` | Ensembl GTF annotation file URL | URL to .gtf.gz file |
| `ensembl_reference` | Ensembl reference genome URL | URL to .fa.gz file |
| `prefix` | Output directory prefix (capitalized) | `Hsapiens` |
| `db` | Database type | `ensembl`, `refseq`, or `mytranscripts` |
| `transcript_versioned` | Whether transcripts have version numbers | `True` or `False` |
| `refseq_protein_dir` | RefSeq protein directory URL | FTP directory URL |
| `refseq_protein_fasta` | RefSeq protein FASTA URL | URL to .faa.gz file |
| `refseq_chr_accessions` | NCBI's table of the chromosomes of the assembly and their accessions (`chr2acc`). The RefSeq annotation and the miRNA layer are read with it, so keep it in a run without RefSeq (see [Running with one database](Using-your-own-annotation-as-a-reference.md#onedb)) | URL to accession mapping file |
| `refseq_gtf` | RefSeq GTF annotation file URL | URL to .gtf.gz file |
| `uniprot_fasta` | UniProt FASTA files (list) | List of URLs, or of files on disk (absolute path, gzipped or not) |
| `uniprot_dat` | UniProt DAT files (list) | List of URLs, or of files on disk (absolute path, gzipped or not) |
| `reactome` | Reactome pathway mapping file URL | URL or pathway-specific URL; `no` to skip the layer |
| `layer_go` | Include Gene Ontology layer | `si`, `yes` or `true` to include; `no`, `false` or omit to skip |
| `phosphosite_dir` | Folder with the PhosphoSitePlus tables you downloaded (see [PhosphoSitePlus files](Dependencies-and-installation.md#psp)) | `phosphosite/` in the shared folder by default. Without the tables only the UniProt features are written |
| `ptm_both_sources` | Write a modification reported by both Swiss-Prot and PhosphoSitePlus once for each source | `False` by default: one row, with Swiss-Prot as the source |
| `custom_annotation` | Your own annotation, a GFF3 or a GTF (absolute path), or several files (a list, or separated by commas after `--config`): gene models used as a reference in `mytranscripts` mode, and features of your own (see [Using your own annotation as a reference](Using-your-own-annotation-as-a-reference.md) and [Adding your own features](Adding-your-own-features.md)) | `/abs/path/my_annotation.gff3` |
| `genome_fasta` | The genome FASTA of a run without the Ensembl database, not gzipped (see [Running without Ensembl and RefSeq](Using-your-own-annotation-as-a-reference.md#nodb)). Not accepted when the configuration has the Ensembl addresses | `/abs/path/genome.fa` |
| `chromosome_names` | A table with the other names of each chromosome of the genome, for inputs that name them in another way (see [Chromosome names](Chromosome-names.md)) | `/abs/path/names.tsv` |
| `uniprot_anchor` | How the proteins of the run are matched to the UniProt entries whose features they get (see [UniProt and PhosphoSitePlus features](Understanding-the-output-of-IsoAnnot.md#uniprot)) | `id_first` (default): the cross-references of UniProt first, and then the sequence and the position for the proteins left without a match; `links`: only the cross-references, which gives the UniProt lines of v0.9.3; `sequence`: only a protein with exactly the sequence of the entry or of one of its isoforms. In `mytranscripts` mode, `id_first` and `sequence` also use the ORFs of your isoforms, and a run without one of the databases always does |
| `utrscan_noncoding` | Write the UTRscan motifs of transcripts without a CDS, as `ncRNAmotif` (see [note 10](#note10)) | `True` by default; `False` leaves them out |
| `utrscan_taxon_filter` | Keep a UTRsite motif only when the species belongs to the group of organisms it is described in (see [note 10](#note10)) | `True` by default; `False` keeps the motifs of every group |
| `repeat_masker` | Include the RepeatMasker layer | `True` by default; `False` to leave it out (see [note 5](#note5)) |
| `repeatmasker_dfam` | Dfam repeat families RepeatMasker searches | `curated` (default) or `all` for curated and uncurated (see [note 5](#note5)) |
| `biomart_table` | Table of genes and GO terms read by the GO and Reactome layers instead of downloading it from BioMart: one saved before (optional, see [note 6](#note6)), or one of your own (see [GO and Reactome without the Ensembl annotation](Using-your-own-annotation-as-a-reference.md#go)) | `/abs/path/hsapiens_e115_biomart.tsv` |
| `mirna_regions_to_use` | Regions of each isoform where miRNA binding sites are kept (see [note 8](#note8)); an empty list skips the miRNA layer | `["3UTR", "noncoding"]` by default; also `5UTR`, `CDS` |
| `mirna_mirbase_set` | miRNAs whose sites are kept | `high_confidence` (default) or `all` |
| `mirna_site_types` | Seed match types kept | `canonical` (default), `canonical_6mer` or `all` |
| `mirna_db_evidence_score_threshold` | Minimum miRWalk binding probability | `0.95` |

<a name="notes"></a>**Important notes**:

1. <a name="note1"></a>**`transcript_versioned`**: Set to `True` if:
    - Using RefSeq database
    - Using mytranscripts mode
    - Annotating plants (EnsemblPlants)

2. <a name="note2"></a>**`ensembl_reference`**: 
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
    - It is on by default. Add `repeat_masker=False` to `--config` to leave it out.
    - IsoAnnot installs RepeatMasker 4.2.6 from its [GitHub release](https://github.com/Dfam-consortium/RepeatMasker/releases) and downloads the Dfam 4.0 library, both into `tools/` in the shared folder (see [The shared folder](Running-IsoAnnot.md#shared)). The curated families (the default) are a 90 MB download and take 600 MB on disk. `repeatmasker_dfam=all` adds the uncurated ones: a 4.2 GB download (about 40 minutes on our cluster) that takes 25 GB on disk.
    - RepeatMasker writes thousands of small temporary files, which can block a network filesystem (Ceph, NFS, Lustre...) for every user of a cluster. So it works in a folder of its own on a local disk, and only its result is copied to the output folder. The folder is made in the system's temporary folder (`$TMPDIR`, or `/tmp`), or in the folder you give with `--scratch`, and it is removed when RepeatMasker ends. If that folder is on a network filesystem, the run stops before RepeatMasker starts. ⚠️**Warning**: on a cluster, give the local disk of the compute nodes, for example `--scratch /scr_local/$USER`, and never a folder of your home or of the shared storage.
    - Curated families cover human, mouse and zebrafish well (about 1,400 to 2,000 each) but plants hardly at all: Dfam 4.0 has only 9 curated families for *Arabidopsis thaliana*, and 503 uncurated ones. For plants use `repeatmasker_dfam=all`.

6. <a name="note6"></a>**BioMart (`biomart_host` and `biomart_table`)**: the GO and Reactome layers take gene names and GO terms from Ensembl BioMart. IsoAnnot downloads them once per output folder, into `data/<Prefix>/config/biomart/`, and both layers read that table.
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

7. <a name="note7"></a>**Transcript sequences of the reference modes**: in ensembl and refseq mode, UTRScan, RepeatMasker and the miRNA layer read the transcripts spliced from the genome (`ensembl_reference`) with the exons of the annotation (`ensembl_gtf` or `refseq_gtf`), so every transcript of the annotation has a sequence and its positions match the exons of the GFF3. The FASTA files of the databases are not used, and the `ensembl_cdna` and `refseq_cdna` keys are ignored.
    - **Ensembl**: `cdna.all.fa` has no lncRNAs or other non-coding RNAs (39% of the transcripts of human release 115), so they had no UTRScan motif, repeat or miRNA site. The sequences of the transcripts it does have are the same as the ones built from the genome.
    - **RefSeq**: some sequences of NCBI's `rna.fna` differ from the genome (a poly(A) tail, or bases the genome does not have), and their positions did not match the exons of the GFF3.
    - **Known limitation**: a RefSeq transcript whose mRNA differs from the genome is annotated on the sequence built from the genome, not on its mRNA. In human, 0.19% of the RefSeq transcripts have an insertion or a deletion against the genome.

8. <a name="note8"></a>**miRNA binding sites** (human and mouse): the sites come from miRWalk 3 predictions and are placed on every isoform whose sequence contains them.
    - **Seed match type.** A miRNA finds its targets mainly through its seed, nucleotides 2–8. IsoAnnot classifies each site from the miRWalk duplex, following TargetScan: `8mer` (seed 2–8 paired and an A opposite position 1), `7mer-m8` (2–8), `7mer-A1` (2–7 and the A), `6mer` (2–7), `offset-6mer` (3–8), `seed-GU` (seed paired only with G:U wobbles) and `noncanonical`. About 63% of the miRWalk sites are non-canonical; such sites bind Argonaute but have little effect on target levels (Agarwal et al. 2015, *eLife* 4:e05005). By default only `8mer` and `7mer` sites are kept (`mirna_site_types: canonical`); `canonical_6mer` adds the 6mers and `all` keeps every site. For human, the default keeps about 8% of the sites.
    - **miRNAs.** `high_confidence` keeps the miRBase high-confidence miRNAs (814 in human), `all` every miRBase miRNA with experimental evidence (2,482 in human).
    - **Region.** The region is computed for each isoform from its own CDS: `5UTR`, `CDS` (a site that touches the CDS), `3UTR`, or `noncoding` for isoforms without a CDS. Sites in the CDS and the 5′UTR are much less effective than 3′UTR sites, because ribosomes displace the miRNA complex. One miRWalk file is downloaded for each of `3UTR`, `5UTR` and `CDS` in the list (3′UTR only by default, 6.8 GB for human). Sites on non-coding isoforms come from the downloaded files.
    - **In the GFF3**, each site has feature `miRNA_8mer`, `miRNA_7mer`, `miRNA_6mer` or `miRNA_noncanonical`, so the classes can be selected separately in tappAS, and `Desc=<region>_<type>`, e.g. `ID=hsa-miR-21-5p; Desc=3UTR_7mer-A1`.

9. <a name="note9"></a>**Nonsense-mediated decay (NMD)**: a coding isoform gets the `NMD` feature when its stop codon is more than 50 nt before the last exon-exon junction (the 50 nt rule, the same limit as `predicted_NMD` of SQANTI3), in the three modes. The distance is measured on the spliced transcript. SQANTI3 measures it on the genome, which also counts the introns between the stop codon and the last junction, so an isoform whose stop lies two or more exons before the last one is always a predicted target there. IsoAnnot does not follow it in that case, because the NMD feature is read as biology in tappAS: in human, 141 Ensembl and 99 RefSeq transcripts are not NMD targets on the spliced transcript, the main transcript of NRAS among them (its stop codon is 43 nt before the last junction on the transcript and more than 380 nt on the genome). For a long-read isoform, the `NMD` feature can therefore differ from the `predicted_NMD` column of its SQANTI3 classification.

10. <a name="note10"></a>**UTR motifs (UTRscan)**: UTRscan searches the 59 motifs of UTRsite along each whole transcript, and its catalogue (`software/bin/UtrSite.Command`) says in which UTR each motif acts. IsoAnnot keeps a motif only there: an upstream ORF, an IRES or a TOP tract in the 5′UTR (`uORF`, `5UTRmotif`), a polyadenylation signal or a Musashi element in the 3′UTR (`PAS`, `3UTRmotif`), and the few motifs defined for both in either. A short ORF found after the CDS is therefore not reported as an upstream ORF. Transcripts without a CDS have no UTR: their motifs are written as `ncRNAmotif` (`PAS` for the polyadenylation signal), without the 5′UTR motifs, which act on the translation of a CDS. `utrscan_noncoding: False` leaves them out. The catalogue also gives the group of organisms where each motif is described, as an NCBI taxonomy ID, and a motif is kept only when the species belongs to that group: the SXL binding site of arthropods is not written in a human annotation. The species config says which groups the species belongs to with `taxonomy_lineage`, and nothing is downloaded for it. `utrscan_taxon_filter: False` keeps the motifs of every group, and so does a configuration without `taxonomy_lineage` (a run without databases, until you give it), with one `WARNING` line at the start of the run. The log of `layer_utrscan` gives the number of motifs left out for each group. The groups of the catalogue are:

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

Not every layer exists for every species. The table shows what the configurations shipped with IsoAnnot produce:

| Layer | Human, mouse | Zebrafish, fruit fly | *Arabidopsis* |
|---|---|---|---|
| Exons, junctions, NMD, UTR motifs, repeats | Yes | Yes | Yes |
| Protein domains (InterProScan), GO, UniProt features | Yes | Yes | Yes |
| Pathways | Reactome | Reactome | Plant Reactome |
| PTMs from PhosphoSitePlus | Yes | No | No |
| NLS (NucImport) | Yes | No | No |
| miRNA binding sites (miRWalk) | Yes | No | No |

- NLS and miRNA sites need the `nls_model` and miRWalk keys in the species configuration, which only human and mouse have.
- PhosphoSitePlus is mostly human, mouse and rat. Other species get the PTMs that UniProt reports.
- `mytranscripts` is shipped for human, and as `--species custom` for a run without databases (see [Running without Ensembl and RefSeq](Using-your-own-annotation-as-a-reference.md#nodb)). For another species, see [Creating a new config file](#new).
