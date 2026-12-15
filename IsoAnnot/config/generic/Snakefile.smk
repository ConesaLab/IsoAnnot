import glob
import os
import re
import sys
from urllib.parse import urlparse

# Snakemake works in the run folder (--directory), so the scripts, the bundled software and data are
# found through the install folder: two levels above this file
install_dir = os.path.dirname(os.path.dirname(str(workflow.current_basedir)))

configfile: os.path.join(install_dir, "config", "generic", "config.yaml")

sys.path.insert(0, os.path.join(install_dir, "scripts"))
from run_record import write_run_record
from IsoAnnot import has_feature_lines
from config_keys import check_config_keys
from run_settings import DATABASE_KEYS, isoforms_format, run_databases, skipped_layers

# A key that IsoAnnot does not know (a typo in --config or in a config file) stops the run before any job
check_config_keys(config, workflow.configfiles)

# The isoforms of the user are a GTF or a FASTA: the file says which, and a file that is neither stops the run here
isoforms_are = isoforms_format(config) if MODE == "mytranscripts" else None

def is_fasta_input():
    if MODE in ["ensembl", "refseq"]:
        return True
    return isoforms_are == "fasta"

def select_gmap_index(wildcards):
    if not is_fasta_input():
        return []
    return rules.run_gmap_index.output

# The species of the run (--species): the word names the output file, and with a capital letter the folders of
# the run and of its downloads (hsapiens: hsapiens_tappas_..., data/Hsapiens/)
if not config.get("species"):
    sys.exit("ERROR: The run needs the species (--species hsapiens, or --config species=hsapiens): it names the output "
             "file and the folders of the run.")
species_name = str(config["species"])
if not re.fullmatch(r"[A-Za-z0-9_.-]+", species_name):
    sys.exit(f"ERROR: The species can only have letters, numbers, underscores, dots and hyphens, because it names "
             f"the output file and the folders of the run: {species_name}. The scientific name is scientific_name.")
prefix = species_name[0].upper() + species_name[1:]
# The mode, set by the Snakefile of the mode that includes this one: ensembl, refseq or mytranscripts. It names
# the output file and the folders of the layers
db = MODE
path_output = config["outputdir"]
nls_model = config.get("nls_model", None)
nls_chunks = int(config.get("nls_chunks", 50))
utrscan_chunks = int(config.get("utrscan_chunks", 50))
nls_java_memory = config.get("nls_java_memory", "2g")
repeatmasker_dfam = str(config.get("repeatmasker_dfam", "curated")).lower()


# Whether the version is part of the transcript IDs that are annotated. Ensembl IDs are written without it
# (ENST00000215919), except in the species that say it is part of the ID (ensembl_transcript_versioned: the
# TAIR IDs of Arabidopsis, AT1G01010.1). RefSeq IDs and the IDs of the user always keep it
transcript_versioned = db != "ensembl" or str(config.get("ensembl_transcript_versioned", False)).lower() == "true"


def is_feature_enabled(key, default=True):
    val = config.get(key, None)
    # An empty value counts as not set
    if val is None or val == "":
        return default
    if isinstance(val, bool):
        return val
    if isinstance(val, str):
        return val.lower() not in ["false", "no", "0", "off"]
    return bool(val)


# The download rules expect a text, so an address given without a value (read as None) becomes an empty text
for key in DATABASE_KEYS["ensembl"] + DATABASE_KEYS["refseq"] + ["refseq_chromosome_names"]:
    if key in config and config[key] is None:
        config[key] = ""

# The databases of the run (--databases), the main one first: both, one or none. The main database is the one
# that is annotated in the ensembl and refseq modes, and the one SQANTI3 compares the isoforms of the user with
# in a long-read run (mytranscripts), where the custom annotation of the user takes the place of what is missing.
# Without --databases the run uses the databases whose addresses are in the species config.
# Kept in the configuration, so the record of the run (isoannot_run.yaml) says which ones were used
databases = run_databases(config, db)
config["databases"] = databases
main_database = databases[0] if databases else None

def has_database(name):
    return name in databases

# First line of the run after the version: what is annotated and with which databases
print("IsoAnnot annotates " + ("your isoforms" if db == "mytranscripts" else f"the transcripts of {db}") + ". Databases: "
      + (", ".join(f"{name} (main)" if name == main_database else name for name in databases) or "none"), file=sys.stderr)

def _of_the_databases(files):
    """Of a dictionary with one entry per database, the entries of the databases of the run."""
    return {database: database_files for database, database_files in files.items() if has_database(database)}

# prepare_refseq_gtf reads it to know which sequences of the RefSeq annotation are chromosomes
if has_database("refseq") and not config.get("refseq_chromosome_names"):
    sys.exit("ERROR: The configuration has the RefSeq addresses but no refseq_chromosome_names: the address of NCBI's "
             "table of the chromosomes of the assembly (chr2acc), which the RefSeq annotation is read with.")

def user_genome():
    """The genome FASTA of the user (genome). A run without the Ensembl database needs it."""
    genome = config.get("genome")
    if has_database("ensembl"):
        if genome:
            sys.exit("ERROR: genome is for runs without the Ensembl database. This run uses the Ensembl genome of "
                     "the species config (ensembl_genome), so leave genome out, or leave Ensembl out of --databases.")
        return None
    if not genome:
        sys.exit("ERROR: The run does not use the Ensembl database, so it needs the genome of the species: "
                 "--genome genome.fa, or --config genome=/abs/genome.fa")
    if str(genome).endswith(".gz"):
        sys.exit(f"ERROR: genome has to be a plain FASTA, because SQANTI3 does not read a gzipped genome. "
                 f"Decompress it first: gunzip -k {genome}")
    return genome

def chromosome_names_table():
    """
    The table that translates the chromosome names of the inputs to those of the genome of the run
    (chromosome_names.py). It is made when there are names to translate: with NCBI's chr2acc, with the table of
    the user (chromosome_names) or with the genome of the user. Without them the names are used as they come.
    """
    if config.get("refseq_chromosome_names") or config.get("chromosome_names") or config.get("genome"):
        return rules.chromosome_names.output
    return []

def config_list(key):
    """
    A configuration value that can be one file or several: a YAML list in a config file, or the files separated
    by commas after --config (annotation=/abs/a.gff3,/abs/b.gff3). Always returned as a list.
    """
    value = config.get(key) or []
    if isinstance(value, str):
        value = value.split(",")
    return [str(item).strip() for item in value if str(item).strip()]

# Every layer is made by default. A run leaves layers out with --skip (skip_layers)
skip_layers = skipped_layers(config)

# The key only holds the address of the file: the value that used to turn the layer off stops the run
if str(config.get("reactome_pathways", "")).strip().lower() in ("no", "false", "off", "0", "none"):
    sys.exit(f"ERROR: reactome_pathways is the address of the Reactome file, and its value is {config.get('reactome_pathways')}. "
             f"To leave the Reactome layer out, use --skip reactome.")

def unavailable_layers():
    """
    The layers that the run cannot make, with the reason: the species has no data for them, or the configuration
    does not say where it is. They are left out with a warning, instead of stopping the run. A layer that the run
    leaves out itself (--skip) gives no warning.
    """
    reasons = {}
    has_biomart = config.get("biomart_table") or config.get("biomart_dataset")
    # BioMart is a web service: it gives the table of any species of Ensembl, also to a run without the Ensembl files
    if not has_biomart:
        reasons["go"] = ("The GO layer is left out: it reads a table of genes and GO terms, and the configuration has no "
                         "biomart_dataset (the BioMart dataset of the species) and no biomart_table (a table on disk).")
    if not config.get("reactome_pathways"):
        reasons["reactome"] = ("The Reactome layer is left out: the configuration has no reactome_pathways (the address of the "
                               "Reactome file of pathways).")
    elif not has_biomart:
        reasons["reactome"] = ("The Reactome layer is left out: it reads a table of genes and GO terms, and the configuration has no "
                               "biomart_dataset (the BioMart dataset of the species) and no biomart_table (a table on disk).")
    elif not config.get("scientific_name"):
        reasons["reactome"] = ("The Reactome layer is left out: the pathways of the Reactome file are chosen by the name of the "
                               "species (--scientific_name, or scientific_name: a scientific name, such as Danio rerio).")
    missing = [key for key in ("mirna_regions", "mirna_mirwalk_sites", "mirna_refseq_rna", "mirna_refseq_gtf", "refseq_chromosome_names")
               if not config.get(key)]
    if missing:
        reasons["mirna"] = f"The miRNA layer is left out: miRWalk gives its sites on RefSeq mRNAs, and the configuration has no {', '.join(missing)}."
    if not (config.get("uniprot_fasta") and config.get("uniprot_dat")):
        reasons["uniprot"] = ("The UniProt and PhosphoSitePlus layer is left out: the configuration has no uniprot_fasta and "
                              "uniprot_dat (the addresses or the files of the UniProt proteome of the species).")
    if not config.get("scientific_name"):
        reasons["repeatmasker"] = ("The RepeatMasker layer is left out: RepeatMasker needs the species (--scientific_name, or scientific_name: a name that "
                                   "Dfam knows, such as Danio rerio).")
    if not config.get("nls_model"):
        reasons["nls"] = ("The NLS layer is left out: the configuration has no nls_model (the NucImport model of the "
                          "species, such as Model4).")
    return {layer: reason for layer, reason in reasons.items() if layer not in skip_layers}

def biomart_gene_column():
    """
    The column of the BioMart table where layer_go.py and layer_reactome.py look for the gene of an isoform, when it
    is not the one of the mode: the Ensembl gene ID in a long-read run and the gene name in the reference modes.
    A long-read run without the Ensembl annotation has no Ensembl gene IDs. With RefSeq, SQANTI3 gives the gene_id
    of the RefSeq annotation, which is the gene name. With the annotation of the user alone it is the gene ID the
    user wrote, which can be either, so both columns are tried.
    """
    if db != "mytranscripts" or main_database == "ensembl":
        return ""
    return " --gene_column name" if main_database == "refseq" else " --gene_column any"

unavailable = unavailable_layers()
for reason in unavailable.values():
    print(f"WARNING: {reason}", file=sys.stderr)

def layer_on(layer):
    """Whether the run writes a layer: every layer, except the ones left out with --skip and the ones it cannot make."""
    return layer not in skip_layers and layer not in unavailable

def species_lineage():
    """
    NCBI taxonomy IDs of the groups the species belongs to (taxonomy_lineage), which layer_utrscan uses to leave
    out the UTRsite motifs described in other organisms. Empty when utrscan_taxon_filter is off or the
    configuration has no lineage: every motif is kept then. --config gives one ID as a number and several
    as "2759,33208".
    """
    lineage = config.get("taxonomy_lineage")
    if not is_feature_enabled("utrscan_taxon_filter", True) or not lineage:
        return []
    if not isinstance(lineage, (list, tuple)):
        lineage = str(lineage).replace(",", " ").split()
    return [str(taxon).strip() for taxon in lineage]

if is_feature_enabled("utrscan_taxon_filter", True) and not species_lineage():
    print("WARNING: The UTRsite motifs of every group of organisms are kept: the configuration has no taxonomy_lineage "
          "(the NCBI taxonomy IDs of the groups the species belongs to, such as taxonomy_lineage=2759,33208,7742 for a fish).",
          file=sys.stderr)

def repeatmasker_on():
    return layer_on("repeatmasker")

def _output_layer_db(layer_name):
    # The file of a layer. tappas_annotation asks for the layers of the run (layer_on)
    return os.path.join(path_output, "data", prefix, "output", "{db}", "layers", f"{layer_name}.gtf")

def _optional_param(param_name, param_option):
    config_value = config.get(param_name, None)

    if config_value:
        output_param = f"{param_option} {config_value}"
    else:
        output_param = ""

    return output_param

def _remove_extension(config_value, all=False):
    filename = os.path.basename(config_value)

    if config_value.endswith("gz"):
        output_name = filename[:-7] if all else filename[:-3]
    elif all:
        output_name = filename[:-4]
    else:
        # Plain (not gzipped) URLs keep their name
        output_name = filename

    return output_name

# The downloads, the tools and the NucImport cache are the same for every run, so they are kept in the shared
# folder (shareddir, which isoannot.sh sets from --shareddir). What a script of IsoAnnot computes stays in the
# run folder. Without shareddir (a direct snakemake call) everything stays in the run folder
path_shared = config.get("shareddir") or None
run_config_dir = os.path.join(path_output, "data", prefix, "config")
run_global_dir = os.path.join(path_output, "data", "global")

species_references = os.path.join("references", prefix)
# For each kind of download: its folder in the run folder, and its place in the shared folder
DOWNLOAD_FOLDERS = {
    "ensembl": (os.path.join(run_config_dir, "ensembl"), species_references),
    "refseq": (os.path.join(run_config_dir, "refseq"), species_references),
    "uniprot": (os.path.join(run_config_dir, "uniprot"), species_references),
    "mirwalk": (os.path.join(run_config_dir, "mirna"), species_references),
    "pfam": (os.path.join(run_global_dir, "pfam"), "references"),
    "reactome": (run_global_dir, "references"),
    "dfam": (os.path.join(run_global_dir, "dfam"), "tools"),
    "repeatmasker": (os.path.join(run_global_dir, "repeatmasker"), "tools"),
}

def release_of(url):
    """The release in an address, if it has one: release-115 (Ensembl), GCF_000001405.40 (RefSeq), Dfam_4.0, v4.2.6."""
    for pattern in [r"release[-_]([\w.]+?)(?:/|$)", r"(GC[FA]_\d+\.\d+)", r"Dfam_(\d[\d.]*)", r"/v?(\d+\.\d+\.\d+)(?:\.tar\.gz|/|$)"]:
        match = re.search(pattern, str(url))
        if match:
            return match.group(1).rstrip(".")
    return None

def in_shared_folder(url):
    """A download goes to the shared folder when there is one. Anything that is not an address stays in the run folder."""
    return bool(path_shared and urlparse(str(url)).netloc)

def download_dir(url, source):
    """
    Folder of a download. In the shared folder it is named after its source and its release (ensembl-115), so two
    Ensembl releases, whose files have the same names, stay apart. UniProt, Reactome, Pfam and miRWalk have no
    release in their address: their folder has no release, and check_download_sources keeps two addresses apart.
    """
    run_dir, shared_group = DOWNLOAD_FOLDERS[source]
    if not in_shared_folder(url):
        return run_dir
    release = release_of(url) if source != "mirwalk" else None
    return os.path.join(path_shared, shared_group, f"{source}-{release}" if release else source)

def download_file(config_key, source, decompressed=False):
    url = config.get(config_key)
    if not url:
        # A database the run does not use: its rules stay in the Snakefile, and no job asks for these files
        return os.path.join(DOWNLOAD_FOLDERS[source][0], f"not_used.{config_key}{'.decompressed' if decompressed else ''}")
    return os.path.join(download_dir(url, source), _remove_extension(url) if decompressed else os.path.basename(url))

def mirwalk_dir():
    return download_dir(next(iter(config.get("mirna_mirwalk_sites", {}).values()), ""), "mirwalk")

def mirwalk_reference(config_key, run_name, decompressed=False):
    """The NCBI RNA FASTA and GTF that place the miRWalk sites. In the run folder they keep their fixed names."""
    url = config.get(config_key, "")
    if not in_shared_folder(url):
        return os.path.join(DOWNLOAD_FOLDERS["mirwalk"][0], run_name[:-3] if decompressed else run_name)
    return os.path.join(download_dir(url, "mirwalk"), _remove_extension(url) if decompressed else os.path.basename(url))

dfam_dir = download_dir(f"{config.get('dfam_url', '')}/", "dfam")
repeatmasker_dir = download_dir(config.get("repeatmasker_url", ""), "repeatmasker")
nucimport_cache_dir = os.path.join(path_shared or run_global_dir, "nucimport_cache")
# The BioMart table is named after the BioMart it comes from: e115.ensembl.org is the archive of release 115
biomart_host = config.get("biomart_host") or "www.ensembl.org"
biomart_source = f"BioMart {biomart_host}, dataset {config.get('biomart_dataset')}"
biomart_release = re.match(r"(e\d+)\.", biomart_host)
biomart_dir = (os.path.join(path_shared, species_references, f"biomart-{biomart_release.group(1)}" if biomart_release else "biomart")
               if path_shared else os.path.join(run_config_dir, "biomart"))

def record_source(source, out_file):
    """
    Each folder of the shared folder has a table, downloaded_from.tsv, with the address and the day of download of
    its files. It tells the user what is in the folder, and check_download_sources reads it.
    """
    if not path_shared:
        return "true"
    table = f'"$(dirname {out_file})/downloaded_from.tsv"'
    return f"""printf '%s\\t%s\\t%s\\n' "$(basename {out_file})" '{source}' "$(date +%F)" >> {table}"""

# Servers refuse a connection or answer that they are busy now and then (on 4 Dec 2026 ftp.ebi.ac.uk refused about
# half of them), so a download is tried again before the run stops: up to 20 tries, 1, 2, ... 19 s apart for wget
# and 10 s apart for curl, about 3 min in all. A missing file (404) is not tried again.
WGET = "wget -nv --tries=20 --waitretry=60 --retry-connrefused --retry-on-http-error=429,500,502,503,504"
CURL = "curl -sS --fail --retry 20 --retry-delay 10 --retry-connrefused"

def download_command(url, out_file, log_file):
    """
    A download is written in a temporary folder next to its place and moved when it is complete. A file with its
    final name is then always whole, also when two runs download it at the same time. wget -P keeps the date
    the file has on the server.
    """
    return f"""TMP=$(mktemp -d {out_file}.XXXXXX); trap 'rm -rf "$TMP"' EXIT; {WGET} -P "$TMP" {url} &> {log_file}; mv "$TMP"/* {out_file}; {record_source(url, out_file)}"""

DOWNLOAD = download_command("{params.URL}", "{output}", "{log}")
# The same care for a decompressed copy
DECOMPRESS = "gunzip -c {input} > {output}.$(hostname).$$.tmp 2> {log}; mv {output}.$(hostname).$$.tmp {output}"

def is_address(value):
    """A web address (https://..., ftp://...), and not the path of a file."""
    return bool(urlparse(str(value)).netloc)

def _uniprot_files(config_key):
    # Chosen by config list, not by the .dat.gz/.fasta.gz ending, so plain (not gzipped) URLs are kept too.
    # A value that is not an address is a file of the user, which is read where it is
    return [os.path.join(download_dir(url, "uniprot"), os.path.basename(url)) if is_address(url) else url
            for url in config_list(config_key)]

def _uniprot_downloads():
    """(address, file) of the UniProt files that are downloaded, the .dat ones first."""
    return [(url, uniprot_file) for key in ("uniprot_dat", "uniprot_fasta")
            for url, uniprot_file in zip(config_list(key), _uniprot_files(key)) if is_address(url)]

for uniprot_key in ("uniprot_dat", "uniprot_fasta"):
    for uniprot_file in config_list(uniprot_key):
        if not is_address(uniprot_file) and not os.path.isfile(uniprot_file):
            sys.exit(f"ERROR: The {uniprot_key} file {uniprot_file} does not exist. Give a web address, or the full path "
                     f"of a file on disk.")

def select_dfam_files(wildcards):
    # The root file holds the taxonomy and is always needed. The uncurated files (partitions 0 and 1 in Dfam 4.0)
    # are only read by RepeatMasker -uncurated, so they are downloaded only with repeatmasker_dfam: all
    dfam_parts = {"curated": ["0", "curated.consensus.0"],
                  "all": ["0", "curated.consensus.0", "uncurated.consensus.0", "uncurated.consensus.1"]}
    if repeatmasker_dfam not in dfam_parts:
        raise ValueError(f"repeatmasker_dfam must be curated or all, not '{config['repeatmasker_dfam']}'.")
    return [os.path.join(dfam_dir, f"{config['dfam_prefix']}.{part}.h5") for part in dfam_parts[repeatmasker_dfam]]

def get_sqanti_extra_params(wildcards):
    if isoforms_are == "fasta":
        return "--fasta"
    return ""

rule all:
    input:
        expand("{path_output}/data/{prefix}/{species_name}_tappas_{db}_annotation_file.gff3_mod",
               path_output=path_output,
               prefix=prefix,
               species_name=species_name,
               db=db)

# GET AND PREPARE

# rule get_conversion_file:
#     output:
#         expand("data/{{prefix}}/config/ensembl/{filename}", filename = os.path.basename(config["conversion_file"]))[0]
#     params:
#         URL=config["conversion_file"]

#     shell:
#         """
#         wget -nv -P data/{wildcards.prefix}/config/ensembl/ {params.URL}
#         """

# rule prepare_conversion_file:
#     conda:
#         "../../envs/isoannotpy.yaml"
#     input:
#         rules.get_conversion_file.output
#     output:
#         expand("data/{{prefix}}/config/ensembl/{filename}", filename = _remove_extension(config["conversion_file"]))[0]
#     shell:
#         """
#         gunzip -k {input}
#         """

rule get_refseq_acc: 
    resources:
        n_downloads=1
    output: 
        download_file("refseq_chromosome_names", "refseq") 
    params: 
        URL=config.get("refseq_chromosome_names", "") 
    log: 
        os.path.join(path_output, "logs", prefix, "get_refseq_acc.log")
    shell: 
        DOWNLOAD

rule get_refseq_proteins:
    resources:
        n_downloads=1
    output:
        download_file("refseq_proteins", "refseq")
    params:
        URL=config.get("refseq_proteins", "")
    log:
        os.path.join(path_output, "logs", prefix, "get_refseq_proteins.log")
    shell:
        DOWNLOAD

rule prepare_refseq_proteins:
    input:
        rules.get_refseq_proteins.output
    output:
        download_file("refseq_proteins", "refseq", decompressed=True)
    log:
        os.path.join(path_output, "logs", prefix, "prepare_refseq_proteins.log")
    shell:
        DECOMPRESS

rule get_refseq_gtf:
    resources:
        n_downloads=1
    output:
        download_file("refseq_gtf", "refseq")
    params:
        URL=config.get("refseq_gtf", "")
    log:
        os.path.join(path_output, "logs", prefix, "get_refseq_gtf.log")
    shell:
        DOWNLOAD


rule prepare_refseq_gtf:
    input:
        gtf=rules.get_refseq_gtf.output,
        chr_ref=rules.get_refseq_acc.output
    output:
        os.path.join(path_output, "data", prefix, "config", "refseq", f"{_remove_extension(config.get('refseq_gtf', ''), all=True)}_nopartial_nc.gtf")
    log:
        os.path.join(path_output, "logs", prefix, "prepare_refseq_gtf.log")
    # Keep the chromosomes listed in chr2acc as well as the NC_ ones: the fruit-fly arms 2L/2R/3L/3R are NT_
    # accessions and were dropped. Alt loci, patches and scaffolds (NT_/NW_ not in chr2acc) stay out, as before.
    # zcat -f also reads a plain (not gzipped) GTF
    shell:
        """
        zcat -f {input.gtf} | grep -v -F 'partial=true' | awk -F'\\t' 'NR==FNR {{ if ($1 !~ /^#/) keep[$2]; next }} $1 ~ /^NC_/ || ($1 in keep)' {input.chr_ref} - > {output} 2> {log}
        """


rule get_ensembl_proteins:
    resources:
        n_downloads=1
    output:
        gz=download_file("ensembl_proteins", "ensembl"),
        # A plain (not gzipped) URL would give fa the same name as the download, so it gets a fixed name
        fa=os.path.join(download_dir(config.get("ensembl_proteins", ""), "ensembl"), _remove_extension(config.get("ensembl_proteins", "")) if config.get("ensembl_proteins", "").endswith("gz") else "ensembl_proteins.fa")
    params:
        wget=WGET,
        URL=config.get("ensembl_proteins", ""),
        record=record_source(config.get("ensembl_proteins", ""), download_file("ensembl_proteins", "ensembl"))
    log:
        os.path.join(path_output, "logs", prefix, "get_ensembl_proteins.log")
    shell:
        """
        # Both files are made in a temporary folder and moved when they are complete, as in DOWNLOAD
        TMP=$(mktemp -d {output.gz}.XXXXXX); trap 'rm -rf "$TMP" "$TMP.fa"' EXIT
        ({params.wget} -P "$TMP" {params.URL}
        gunzip -cf "$TMP"/* | sed s/\\*//g > "$TMP.fa"
        mv "$TMP.fa" {output.fa}
        mv "$TMP"/* {output.gz}) 2> {log}
        {params.record}
        """
     

rule get_ensembl_reference:
    resources:
        n_downloads=1
    output:
        download_file("ensembl_genome", "ensembl")
    params:
        URL=config.get("ensembl_genome", "")
    log:
        os.path.join(path_output, "logs", prefix, "get_ensembl_reference.log")
    shell:
        DOWNLOAD

rule prepare_ensembl_reference:
    input:
        rules.get_ensembl_reference.output
    output:
        download_file("ensembl_genome", "ensembl", decompressed=True)
    log:
        os.path.join(path_output, "logs", prefix, "prepare_ensembl_reference.log")
    shell:
        DECOMPRESS

# One table of chromosome names for the run: the genome decides the names, and NCBI's table and the table of the
# user say which other names each sequence has. With the genome of the user every sequence gets a row, so the
# other ways of writing its name (chr1 for 1) are known too
rule chromosome_names:
    conda:
        "../../envs/isoannotpy.yaml"
    input:
        genome=lambda wildcards: select_genome(wildcards),
        ncbi_table=lambda wildcards: rules.get_refseq_acc.output if config.get("refseq_chromosome_names") else [],
        user_table=lambda wildcards: config.get("chromosome_names") or []
    output:
        os.path.join(path_output, "data", prefix, "config", "chromosome_names.tsv")
    params:
        all_sequences="--all_sequences" if config.get("genome") else ""
    log:
        os.path.join(path_output, "logs", prefix, "chromosome_names.log")
    shell:
        """
        {install_dir}/scripts/chromosome_names.py --genome {input.genome} --ncbi_table {input.ncbi_table} --user_table {input.user_table} {params.all_sequences} --output {output} &> {log}
        """

# RefSeq transcript sequences spliced from the genome and the RefSeq GTF. NCBI's rna.fna can differ from the
# genome (poly(A) tails, insertions), which shifted the UtrScan and RepeatMasker positions against the GFF3 exons
rule prepare_refseq_transcripts:
    conda:
        "../../envs/isoannotpy.yaml"
    input:
        gtf=rules.prepare_refseq_gtf.output,
        reference=select_genome,
        chr_ref=select_chromosome_names
    output:
        fa=os.path.join(path_output, "data", prefix, "config", "refseq", "refseq_transcripts.fa")
    log:
        os.path.join(path_output, "logs", prefix, "prepare_refseq_transcripts.log")
    shell:
        """
        {install_dir}/scripts/transcripts_from_genome.py --gtf {input.gtf} --genome {input.reference} --chr_ref {input.chr_ref} --output {output.fa} &> {log}
        """

rule get_ensembl_gtf:
    resources:
        n_downloads=1
    output:
        download_file("ensembl_gtf", "ensembl")
    params:
        URL=config.get("ensembl_gtf", "")
    log:
        os.path.join(path_output, "logs", prefix, "get_ensembl_gtf.log")
    shell:
        DOWNLOAD


rule prepare_ensembl_gtf:
    conda:
        "../../envs/isoannotpy.yaml"
    input:
        rules.get_ensembl_gtf.output
    output:
        download_file("ensembl_gtf", "ensembl", decompressed=True)
    log:
        os.path.join(path_output, "logs", prefix, "prepare_ensembl_gtf.log")
    shell:
        DECOMPRESS

# Ensembl transcript sequences spliced from the genome and the Ensembl GTF, as in refseq mode. Ensembl's
# cdna.all.fa has no lncRNAs or other non-coding RNAs, so UtrScan, RepeatMasker and the miRNA layer skipped them.
# The GTF has the chromosome names of the genome, so no chr2acc
rule prepare_ensembl_transcripts:
    conda:
        "../../envs/isoannotpy.yaml"
    input:
        gtf=rules.prepare_ensembl_gtf.output,
        reference=select_genome
    output:
        fa=os.path.join(path_output, "data", prefix, "config", "ensembl", "ensembl_transcripts.fa")
    log:
        os.path.join(path_output, "logs", prefix, "prepare_ensembl_transcripts.log")
    shell:
        """
        {install_dir}/scripts/transcripts_from_genome.py --gtf {input.gtf} --genome {input.reference} --output {output.fa} &> {log}
        """

# The gene models of the user's custom annotation, as a GTF, and their proteins. The custom annotation is one
# more reference next to Ensembl and RefSeq
rule prepare_custom_annotation:
    conda:
        "../../envs/isoannotpy.yaml"
    input:
        custom_annotation=config_list("annotation"),
        genome=select_genome,
        chr_ref=select_chromosome_names
    output:
        gtf=os.path.join(path_output, "data", prefix, "config", "custom", "custom_gene_models.gtf"),
        proteins=os.path.join(path_output, "data", prefix, "config", "custom", "custom_proteins.faa")
    params:
        # Without a database the custom annotation is the only reference, so it must have gene models
        require="--require_gene_models" if db == "mytranscripts" and not (has_database("ensembl") or has_database("refseq")) else ""
    log:
        os.path.join(path_output, "logs", prefix, "prepare_custom_annotation.log")
    shell:
        """
        {install_dir}/scripts/custom_gene_models.py --custom_annotation {input.custom_annotation} --genome_fasta {input.genome} --chr_ref {input.chr_ref} {params.require} --output_gtf {output.gtf} --output_proteins {output.proteins} &> {log}
        """

# The reference of SQANTI3 in a long-read run that adds the custom annotation to a database, or that uses RefSeq,
# whose chromosome names are not those of the genome. Only asked for by select_reference_gtf of mytranscripts
rule merge_reference_gtfs:
    conda:
        "../../envs/isoannotpy.yaml"
    input:
        gtfs=lambda wildcards: reference_gtf_parts(wildcards),
        chr_ref=select_chromosome_names
    output:
        os.path.join(path_output, "data", prefix, "config", "custom", "reference_annotation.gtf")
    log:
        os.path.join(path_output, "logs", prefix, "merge_reference_gtfs.log")
    shell:
        """
        {install_dir}/scripts/merge_reference_gtfs.py --gtfs {input.gtfs} --chr_ref {input.chr_ref} --output {output} &> {log}
        """

from IsoAnnot import UNIPROT_ANCHOR_DEFAULT, UNIPROT_ANCHORS
uniprot_match = config.get("uniprot_match", UNIPROT_ANCHOR_DEFAULT)
if uniprot_match not in UNIPROT_ANCHORS:
    sys.exit(f"ERROR: uniprot_match is {uniprot_match}, and it has to be {', '.join(UNIPROT_ANCHORS[:-1])} or {UNIPROT_ANCHORS[-1]}. "
             f"The values both and tiered of the development versions were replaced by {UNIPROT_ANCHOR_DEFAULT}.")

def extra_protein_sets():
    """
    (protein FASTA, GTF with its CDS) of the proteins of a long-read run that are not of Ensembl or RefSeq.
    The UniProt entries are associated to them by sequence. The proteins of the custom annotation are always
    used. The ORFs that SQANTI3 predicts are used when a database is missing, or when uniprot_match asks for
    the association by sequence: with both databases and uniprot_match=links, the output is the one of v0.9.3.
    """
    extras = []
    if db != "mytranscripts":
        return extras
    if config.get("annotation"):
        extras.append((rules.prepare_custom_annotation.output.proteins, rules.prepare_custom_annotation.output.gtf))
    if not (has_database("ensembl") and has_database("refseq")) or uniprot_match != "links":
        # The rule that reads them has no db wildcard
        extras.append((expand(rules.run_sqanti.output.fasta_proteins, db=db)[0], expand(rules.run_sqanti.output.cds_gff3, db=db)[0]))
    return extras

# The isoforms of the user given as a GTF go to SQANTI3 with the chromosome names of the genome (chr1 is 1 in the
# Ensembl genome), and without the transcripts on sequences the genome does not have, which are listed in a table.
# A FASTA has no chromosome names: the rule has none of these outputs
def _output_isoforms_on_genome(filename):
    if isoforms_are != "gtf":
        return []
    return os.path.join(path_output, "data", prefix, "config", filename)

rule check_chromosome_consistency:
    input:
        user_input = select_user_cdna,
        ref_gtf = select_reference_gtf,
        ref_fasta = select_genome,
        chr_ref = select_chromosome_names
    output:
        touch(os.path.join(path_output, "data", prefix, "config", "check_chromosomes.done")),
        gtf=_output_isoforms_on_genome("isoforms_genome_names.gtf"),
        left_out=_output_isoforms_on_genome("isoforms_not_in_genome.tsv")
    params:
        outputs=lambda wildcards, output: f"--output_gtf {output.gtf} --output_left_out {output.left_out}" if output.gtf else ""
    log:
        os.path.join(path_output, "logs", prefix, "check_chromosomes.log")
    shell:
        """
        python3 {install_dir}/scripts/check_chromosomes.py \
            --user_input {input.user_input} \
            --ref_gtf {input.ref_gtf} \
            --ref_fasta {input.ref_fasta} \
            --chr_ref {input.chr_ref} {params.outputs} 2> {log}
        """

rule get_pfam_clan:
    resources:
        n_downloads=1
    output:
        download_file("pfam_clan_url", "pfam")
    params:
        URL=config["pfam_clan_url"]
    log:
        os.path.join(path_output, "logs", prefix, "get_pfam_clan.log")
    shell:
        DOWNLOAD

# Pfam's clan file, for the clan descriptions of the InterProScan layer
rule get_pfam_clan_desc:
    resources:
        n_downloads=1
    output:
        download_file("pfam_clan_desc_url", "pfam")
    params:
        URL=config["pfam_clan_desc_url"]
    log:
        os.path.join(path_output, "logs", prefix, "get_pfam_clan_desc.log")
    shell:
        DOWNLOAD

rule prepare_pfam_clan: 
    conda:
        "../../envs/isoannotpy.yaml"
    input:
        rules.get_pfam_clan.output
    output:
        download_file("pfam_clan_url", "pfam", decompressed=True)
    log:
        os.path.join(path_output, "logs", prefix, "prepare_pfam_clan.log")
    shell:
        DECOMPRESS

# One Dfam file per job, checked against the md5 that Dfam publishes next to it
rule get_dfam:
    resources:
        n_downloads=1
    output:
        os.path.join(dfam_dir, "{dfam_file}.h5")
    params:
        wget=WGET,
        URL=config["dfam_url"],
        record=lambda wildcards, output: record_source(f"{config['dfam_url']}/{wildcards.dfam_file}.h5.gz", output[0])
    log:
        os.path.join(path_output, "logs", prefix, "get_dfam", "{dfam_file}.log")
    shell:
        """
        # Downloaded and checked in a temporary folder, and moved when it is complete
        TMP=$(mktemp -d {output}.XXXXXX); trap 'rm -rf "$TMP"' EXIT
        cd "$TMP"
        {params.wget} -O {wildcards.dfam_file}.h5.gz {params.URL}/{wildcards.dfam_file}.h5.gz &> {log}
        {params.wget} -O {wildcards.dfam_file}.h5.gz.md5 {params.URL}/{wildcards.dfam_file}.h5.gz.md5 &>> {log}
        md5sum -c {wildcards.dfam_file}.h5.gz.md5 &>> {log}
        gunzip -f {wildcards.dfam_file}.h5.gz &>> {log}
        mv {wildcards.dfam_file}.h5 {output}
        {params.record}
        """

# RepeatMasker comes from its GitHub release, because bioconda only has 4.2.4 and 4.2.6 adds -famdb_data_dir and
# -cache_dir. configure writes the paths of the repeats env into the install, and not the folder of the install,
# so it is built in a folder of its own and moved to its place when it is complete: a run never sees half an install
rule install_repeatmasker:
    conda:
        "../../envs/repeats.yaml"
    resources:
        n_downloads=1
    output:
        os.path.join(repeatmasker_dir, "RepeatMasker")
    params:
        wget=WGET,
        URL=config["repeatmasker_url"],
        sha256=config["repeatmasker_sha256"],
        outdir=repeatmasker_dir
    log:
        os.path.join(path_output, "logs", prefix, "install_repeatmasker.log")
    shell:
        """
        BUILD={params.outdir}.$(hostname).$$.tmp
        trap 'rm -rf "$BUILD" "$BUILD.old"' EXIT
        mkdir -p "$BUILD"
        cd "$BUILD"
        {params.wget} -O repeatmasker.tar.gz {params.URL} &> {log}
        echo "{params.sha256}  repeatmasker.tar.gz" | sha256sum -c &>> {log}
        tar xzf repeatmasker.tar.gz --strip-components=1 &>> {log}
        rm repeatmasker.tar.gz
        perl ./configure -perlbin "$CONDA_PREFIX/bin/perl" -trf_prgm "$CONDA_PREFIX/bin/trf" -rmblast_dir "$CONDA_PREFIX/bin" \
            -hmmer_dir "$CONDA_PREFIX/bin" -default_search_engine rmblast -famdb_dir "$(ls -d $CONDA_PREFIX/share/famdb-*)" < /dev/null &>> {log}
        cd ..
        # mv -T only takes the place of an empty folder. A folder with files in it is an older install: it is set aside
        if ! mv -T "$BUILD" {params.outdir} 2> /dev/null; then
            mv {params.outdir} "$BUILD.old"
            mv -T "$BUILD" {params.outdir}
        fi
        """


rule get_uniprot_data: 
    resources:
        n_downloads=1
    output:
        [uniprot_file for uniprot_url, uniprot_file in _uniprot_downloads()]
    log:
        [os.path.join(path_output, "logs", prefix, "get_uniprot_data", f"{_remove_extension(uniprot_url)}.log") for uniprot_url, uniprot_file in _uniprot_downloads()]
    run:
        for (uniprot_url, uniprot_file), out_file, log_file in zip(_uniprot_downloads(), output, log):
            shell(download_command(uniprot_url, out_file, log_file))


rule prepare_uniprot_data:
    conda:
        "../../envs/isoannotpy.yaml"
    input:
        _uniprot_files("uniprot_dat")
    output:
        os.path.join(path_output, "data", prefix, "config", "uniprot", "uniprot_parsed.txt")
    log:
        os.path.join(path_output, "logs", prefix, "prepare_uniprot_data.log")
    shell:
        """
        {install_dir}/scripts/uniprot_parse.py --uniprot_files {input} --output {output} &> {log}
        """


rule get_reactome:
    resources:
        n_downloads=1
    conda:
        "../../envs/isoannotpy.yaml" 
    output:
        # str(): YAML reads "reactome: no" as False, which turns the layer off.
        # .get(): a config without the key also has the layer off, instead of a KeyError
        os.path.join(download_dir(config.get("reactome_pathways", ""), "reactome"), os.path.basename(str(config.get("reactome_pathways", ""))))
    params:
        curl=CURL,
        URL=config.get("reactome_pathways", ""),
        record=lambda wildcards, output: record_source(config.get("reactome_pathways", ""), output[0])
    log:
        os.path.join(path_output, "logs", prefix, "get_reactome.log")
    shell:
        """
        {params.curl} -L -k -o {output}.$(hostname).$$.tmp {params.URL} &> {log}
        mv {output}.$(hostname).$$.tmp {output}
        {params.record}
        """

rule get_mirwalk:
    resources:
        n_downloads=1
    output:
        os.path.join(mirwalk_dir(), "{region}.zip")
    log:
        os.path.join(path_output, "logs", prefix, "get_mirwalk_{region}.log")
    run:
        target_url = config["mirna_mirwalk_sites"].get(wildcards.region)

        if not target_url:
            error_msg = (
                f"FATAL ERROR: You are attempting to analyze region '{wildcards.region}', "
                f"but a valid URL is not defined in config['mirna_mirwalk_sites']."
            )
            raise ValueError(error_msg)

        shell(download_command(target_url, output[0], log[0]))


def mirwalk_regions():
    """miRWalk files to download: noncoding is not a miRWalk file, it keeps the sites on non-coding isoforms."""
    return [region for region in config.get("mirna_regions", []) if region != "noncoding"]


rule prepare_mirwalk:
    input:
        files = expand(
            os.path.join(mirwalk_dir(), "{region}.zip"),
            region=mirwalk_regions()
        )
    output:
        # In the shared folder the name says which regions are in the table, because runs can ask for different ones
        merged = os.path.join(mirwalk_dir(), f"mirwalk_merged_{'_'.join(mirwalk_regions())}.txt" if path_shared else "mirwalk_merged.txt")
    log:
        os.path.join(path_output, "logs", prefix, "prepare_mirwalk.log")
    shell:
        """
        # Written under another name and moved when it is complete, as the downloads
        MERGED={output.merged}.$(hostname).$$.tmp
        > $MERGED
        if [ -z "{input.files}" ]; then
            echo "WARNING: No regions defined. Output empty." > {log}
        else
            for file in {input.files}; do
                echo "Processing $file..." >> {log}
                unzip -p "$file" >> $MERGED 2>> {log}
            done
        fi
        mv $MERGED {output.merged}
        """
	

rule get_rna_fasta_mirwalk:
    resources:
        n_downloads=1
    output:
        mirwalk_reference("mirna_refseq_rna", "mirwalk_rna_reference.fna.gz")
    params:
        URL = config.get("mirna_refseq_rna", "")
    log:
        os.path.join(path_output, "logs", prefix, "get_rna_fasta_mirwalk.log")
    shell:
        DOWNLOAD

rule prepare_rna_fasta_mirwalk:
    conda:
        "../../envs/isoannotpy.yaml"
    input:
        rules.get_rna_fasta_mirwalk.output
    output:
         mirwalk_reference("mirna_refseq_rna", "mirwalk_rna_reference.fna.gz", decompressed=True)
    log:
         os.path.join(path_output, "logs", prefix, "prepare_rna_fasta_mirwalk.log")
    shell:
        DECOMPRESS

rule get_gtf_mirwalk:
    resources:
        n_downloads=1
    output:
        mirwalk_reference("mirna_refseq_gtf", "mirwalk_genomic_reference.gtf.gz")
    params:
        URL = config.get("mirna_refseq_gtf", "")
    log:
        os.path.join(path_output, "logs", prefix, "get_gtf_mirwalk.log")
    shell:
        DOWNLOAD

rule prepare_gtf_mirwalk:
    conda:
        "../../envs/isoannotpy.yaml"
    input:
        rules.get_gtf_mirwalk.output
    output:
        mirwalk_reference("mirna_refseq_gtf", "mirwalk_genomic_reference.gtf.gz", decompressed=True)
    log:
        os.path.join(path_output, "logs", prefix, "prepare_gtf_mirwalk.log")
    shell:
        DECOMPRESS

# RUN

rule run_refsqanti:
    conda:
        "../../envs/sqanti3.yaml"
    input:
        gtf=select_reference_gtf,
        reference=select_genome,
        chr_ref=select_chromosome_names  # we use this even in ensembl mode to filter only chromosome sequences (avoid MT)
    output:
        classification=os.path.join(path_output, "data", prefix, "config", "{db}", "sqanti_classification.txt"),
        junctions=os.path.join(path_output, "data", prefix, "config", "{db}", "sqanti_junctions.txt"),
        NMD=os.path.join(path_output, "data", prefix, "config", "{db}", "sqanti_NMD.txt")
    log:
        os.path.join(path_output, "logs", prefix, "{db}", "run_refsqanti.log")
    shell:
        """
        {install_dir}/scripts/referenceSQANTI.py --gtf_file {input.gtf} --reference_file {input.reference} --chr_ref {input.chr_ref} --database {wildcards.db} --output_classification {output.classification} --output_junctions {output.junctions} --output_nmd {output.NMD} &> {log}
        """

# The index is in the folder of the Ensembl files when the genome is the Ensembl one, as it always was
gmap_index_dir = os.path.join(path_output, "data", prefix, "config", "ensembl" if has_database("ensembl") else "genome")

rule run_gmap_index:
    conda:
        "../../envs/sqanti3.yaml"
    input:
        ref_genome=select_genome
    output:
        directory(os.path.join(gmap_index_dir, "gmap_index"))
    params:
        outdir=gmap_index_dir,
        index_name="gmap_index"
    log:
        os.path.join(path_output, "logs", prefix, "run_gmap_index.log")
    shell:
        """
        gmap_build -D {params.outdir} -d {params.index_name} {input.ref_genome} &> {log}
        """
rule run_sqanti:
    conda:
        "../../envs/sqanti3.yaml"
    input:
        user_cdna=select_sqanti_isoforms,
        reference_gtf=select_reference_gtf,
        genome_fasta=select_genome,
        genome_fasta_index=select_gmap_index,
        check = rules.check_chromosome_consistency.output
    output:
        corrected_cdna=os.path.join(path_output, "data", prefix, "output", "{db}", "sqanti_corrected.fasta"),
        fasta_proteins=os.path.join(path_output, "data", prefix, "output", "{db}", "sqanti_corrected.faa"),
        gtf=os.path.join(path_output, "data", prefix, "output", "{db}", "sqanti_corrected.gtf"),
        classification=os.path.join(path_output, "data", prefix, "output", "{db}", "sqanti_classification.txt"),
        junctions=os.path.join(path_output, "data", prefix, "output", "{db}", "sqanti_junctions.txt"),
        # The CDS of the predicted ORFs on the genome, which places the UniProt features through them
        cds_gff3=os.path.join(path_output, "data", prefix, "output", "{db}", "sqanti_corrected.cds.gff3"),
    params:
        outdir=os.path.join(path_output, "data",prefix,"output","{db}"),
        out_name="sqanti",
        extra_flag = get_sqanti_extra_params,
        gmap_option=lambda wildcards: f"-x {os.path.join(gmap_index_dir, 'gmap_index', 'gmap_index')}" if is_fasta_input() else ""
    log:
        os.path.join(path_output, "logs", prefix, "{db}", "run_sqanti.log")
    shell:
        """
        sqanti3_qc.py --isoforms {input.user_cdna} --refGTF {input.reference_gtf} --refFasta {input.genome_fasta} \
            -d {params.outdir} -o {params.out_name} \
            --include_ORF \
            {params.gmap_option} {params.extra_flag} &> {log}
        """

rule clean_sqanti_proteins:
    input:
        rules.run_sqanti.output.fasta_proteins
    output:
        os.path.join(path_output, "data", prefix, "output", "{db}", "final_sqanti_corrected.faa")
    log:
        os.path.join(path_output, "logs", prefix, "{db}", "clean_sqanti_proteins.log")
    shell:
        """
        sed s/\\*//g {input} > {output} 2> {log}
        """

rule split_transcripts_utrscan:
    conda:
        "../../envs/isoannotpy.yaml"
    input:
        select_fasta_cdna
    output:
        expand(os.path.join(path_output, "data", prefix, "output", "{{db}}", "utrscan", "chunk_{n}.fa"), n=range(utrscan_chunks))
    log:
        os.path.join(path_output, "logs", prefix, "{db}", "split_transcripts_utrscan.log")
    shell:
        """
        {install_dir}/scripts/split_fasta.py --fasta {input} --chunks {output} &> {log}
        """

rule run_utrscan_chunk:
    input:
        os.path.join(path_output, "data", prefix, "output", "{db}", "utrscan", "chunk_{n}.fa")
    output:
        os.path.join(path_output, "data", prefix, "output", "{db}", "utrscan", "utrscan_chunk_{n}.txt")
    log:
        os.path.join(path_output, "logs", prefix, "{db}", "run_utrscan", "run_utrscan_chunk_{n}.log")
    params:
        utrscan_bin = os.path.join(install_dir, "software/bin/UtrScan"),
        utrsite_cmd = os.path.join(install_dir, "software/bin/UtrSite.Command")
    shell:
        """
        # UtrScan uses one CPU, and on a whole human transcriptome it took 14.5 of the 14.6 hours of the run.
        # An empty chunk (fewer transcripts than utrscan_chunks) gets an empty output.
        if [ ! -s {input} ]; then
            : > {output}
            echo "Empty chunk: UtrScan not run" > {log}
        else
            {params.utrscan_bin} -SIGNALLIST -COMMAND={params.utrsite_cmd} -INPUT={input} -OUTPUT={output} &> {log}
        fi
        """

rule run_utrscan:
    input:
        expand(os.path.join(path_output, "data", prefix, "output", "{{db}}", "utrscan", "utrscan_chunk_{n}.txt"), n=range(utrscan_chunks))
    output:
        os.path.join(path_output, "data", prefix, "output", "{db}", "utrscan.txt")
    log:
        os.path.join(path_output, "logs", prefix, "{db}", "run_utrscan.log")
    params:
        utrsite_cmd = os.path.join(install_dir, "software/bin/UtrSite.Command")
    shell:
        """
        # The chunks are consecutive, so their outputs joined in order have the motif lines of a single run.
        # Each chunk repeats the list of signals and its own totals, which layer_utrscan.py reads the same way.
        cat {input} > {output} 2> {log}
        """

rule run_repeatmasker:
    conda:
        "../../envs/repeats.yaml"
    input:
        fasta=select_fasta_cdna,
        dfam=select_dfam_files,
        repeatmasker=rules.install_repeatmasker.output
    output:
        os.path.join(path_output, "data", prefix, "output", "{db}", "repeat_masker", f"{os.path.basename(select_fasta_cdna(config))}.out")
    threads: 16
    params:
        species=config.get("scientific_name") or "",
                ids_script=os.path.join(install_dir, "scripts/repeatmasker_ids.py"),
        dfam_dir=dfam_dir,
        # The species libraries RepeatMasker builds from Dfam. Their names say the species and whether uncurated
        # families are in, and runs can share the folder
        cache_dir=os.path.join(dfam_dir, "cache"),
        scratch_dir=config.get("scratch") or "",
        uncurated="-uncurated" if repeatmasker_dfam == "all" else "",
        # Each RepeatMasker job runs RMBlast with 4 threads
        parallel_jobs=lambda wildcards, threads: max(1, threads // 4)
    log:
        os.path.join(path_output, "logs", prefix, "{db}", "run_repeatmasker.log")
    shell:
        r"""
        # RepeatMasker works in a folder of its own on a local disk and only its result is copied to the output
        # folder: its thousands of temporary files blocked the shared filesystem of a cluster for every user.
        # scratch_dir.py stops the run if the folder is on a network filesystem
        WORKDIR=$({install_dir}/scripts/scratch_dir.py --scratch_dir "{params.scratch_dir}" --prefix isoannot_repeatmasker 2> {log}) || {{ cat {log} >&2; exit 1; }}
        trap 'rm -rf "$WORKDIR"' EXIT
        cd "$WORKDIR"
        if [ -d {params.cache_dir} ]; then cp -r {params.cache_dir} cache; fi

        # RepeatMasker stops on FASTA IDs longer than 50 characters: run it on a copy with those IDs hashed,
        # then put the original IDs back in the .out file
        {params.ids_script} shorten --fasta {input.fasta} --output tmp_hashed.fasta --mapping id_mapping.tsv &>> {log}
        {input.repeatmasker} tmp_hashed.fasta -species "{params.species}" {params.uncurated} -famdb_data_dir {params.dfam_dir} \
            -cache_dir cache -pa {params.parallel_jobs} -dir . &>> {log}
        {params.ids_script} restore --repeatmasker_file tmp_hashed.fasta.out --mapping id_mapping.tsv --output {output} &>> {log}
        # Keep the new species libraries for the next run. Other runs may be reading the folder, so a file that is
        # already there is left alone, and a new one is copied under another name and moved when it is complete
        if [ -d cache ]; then
            (cd cache && find . -type f) | while read -r library; do
                kept={params.cache_dir}/$library
                if [ ! -e "$kept" ]; then
                    mkdir -p "$(dirname "$kept")"
                    cp "cache/$library" "$kept.$(hostname).$$.tmp"
                    mv "$kept.$(hostname).$$.tmp" "$kept"
                fi
            done
        fi
        """

MIRBASE_FILES = {"high_confidence": os.path.join(install_dir, "data/global/miRNA/miRNA_high_conf.dat"), "all": os.path.join(install_dir, "data/global/miRNA/miRNA.dat")}
MIRNA_SITE_TYPES = ["canonical", "canonical_6mer", "all"]

def mirbase_file():
    mirbase_set = config.get("mirna_mirbase_set", "high_confidence")
    if mirbase_set not in MIRBASE_FILES:
        raise ValueError(f"mirna_mirbase_set must be one of {', '.join(MIRBASE_FILES)}, not '{mirbase_set}'.")
    return MIRBASE_FILES[mirbase_set]

def mirna_site_types():
    site_types = config.get("mirna_site_types", "canonical")
    if site_types not in MIRNA_SITE_TYPES:
        raise ValueError(f"mirna_site_types must be one of {', '.join(MIRNA_SITE_TYPES)}, not '{site_types}'.")
    return site_types

rule filter_interactions:
    input:
        mirwalk=rules.prepare_mirwalk.output
    params:
        species_name=config.get("scientific_name") or "",
        # miRBase high-confidence miRNAs by default, all miRNAs with experimental evidence on request
        mirbase=mirbase_file(),
        site_types=mirna_site_types(),
        # Left out when the key is missing, so filter_mirna_bs.py uses its default
        score=_optional_param("mirna_min_score", "--score")
    output:
        os.path.join(path_output, "data", prefix, "config", "mirna", "filter_interactions.txt")
    log:
        os.path.join(path_output, "logs", prefix, "filter_interactions.log")
    shell:
        """
        {install_dir}/scripts/filter_mirna_bs.py --mirbase_file {params.mirbase} --mirwalk_file {input.mirwalk} --species {params.species_name:q} {params.score} --site_types {params.site_types} --mirwalk_output {output} &> {log}
        """
 
rule run_mirwalk2gen:
    conda:
        "../../envs/isoannotpy.yaml"
    input:
        mirwalk=rules.filter_interactions.output,
        fasta=rules.prepare_rna_fasta_mirwalk.output,
        gtf=rules.prepare_gtf_mirwalk.output,
        chr_ref=select_chromosome_names
    output:
        os.path.join(path_output, "data", prefix, "output", "{db}", "interactions_gc.txt")
    log:
        os.path.join(path_output, "logs", prefix, "{db}", "run_mirwalk2gen.log")
    shell:
        """
        {install_dir}/scripts/mirna_bs_genomic_coord.py --mirwalk_file {input.mirwalk} --refseq_fasta {input.fasta} --refseq_gtf {input.gtf} --mirna_output {output} --chr_ref {input.chr_ref} &> {log}
        """


checkpoint run_interproscan:
    conda:
        "../../envs/interpro_java.yaml"
    input:
        select_fasta_proteins
    output:
        directory(os.path.join(path_output, "data", prefix, "output", "{db}", "interproscan", "splitProteins"))  
    params:
        # A relative interproscan_path is taken from the install folder; an absolute one is kept
        interproscan_path=os.path.join(install_dir, config["interproscan_path"]),
        # Without -T, InterProScan writes its temporary files inside its own folder, which may be read-only.
        # They go to the scratch folder when there is one, and to the run folder otherwise
        temp_dir=os.path.join(config.get("scratch") or os.path.join(path_output, "data", prefix, "output", "{db}", "interproscan"), "interproscan_temp")
    log:
        os.path.join(path_output, "logs", prefix, "{db}", "run_interproscan.log")
    shell:
        """
        mkdir -p {output} && {params.interproscan_path} -i {input} -d {output} -T {params.temp_dir} --disable-precalc  -appl Coils,Pfam,MobiDBLite,SignalP_EUK,TMHMM  -f XML -iprlookup &> {log}
        # InterProScan removes its own files: the folder is removed only if nothing else is using it
        rmdir {params.temp_dir} 2> /dev/null || true
        """

def gather_interproscan(wildcards):
    checkpoint_output=checkpoints.run_interproscan.get(**wildcards).output[0]
    fname_vals = glob_wildcards(os.path.join(checkpoint_output, "{filename}.xml")).filename
    # Say what went wrong here, instead of an argparse error from parseInterproscanXml.py
    if not fname_vals:
        raise ValueError(f"InterProScan wrote no XML file in {checkpoint_output}. Please check run_interproscan.log in the logs folder.")
    # All XML files, not only the first: parseInterproscanXml.py takes several
    return expand(os.path.join(checkpoint_output, "{filename}.xml"), dir=checkpoint_output, filename=fname_vals)


rule parse_interproscan:
    conda:
        "../../envs/sqanti3.yaml"
    input:
        gather_interproscan
    output:
        os.path.join(path_output, "data", prefix, "output", "{db}", "interproscan", "interproResultsPfam.tsv")
    log:
        os.path.join(path_output, "logs", prefix, "{db}", "parse_interproscan.log")
    shell:
        """
        {install_dir}/scripts/parseInterproscanXml.py --interproscan_files {input} --output {output} &> {log}
        """


rule run_gtftogenepred:
    conda:
        "../../envs/genepred.yaml"
    input:
        select_gtf
    output:
        os.path.join(path_output, "data", prefix, "config", "{db}", "genePrediction.txt")
    log:
        os.path.join(path_output, "logs", prefix, "{db}", "run_gtftogenepred.log")
    shell:
        """
        gtfToGenePred {input} {output} -genePredExt -allErrors -ignoreGroupsWithoutExons &> {log}
        """

rule get_mirna_bs_annotation:
    conda:
        "../../envs/isoannotpy.yaml"
    input:
        fasta=select_fasta_cdna,
        gene_prediction=rules.run_gtftogenepred.output,
        mirna_bs=rules.run_mirwalk2gen.output,
        chr_ref=select_chromosome_names,
        classification=select_sqanti_classification
    params:
        regions=" ".join(config.get("mirna_regions", []))
    output:
        os.path.join(path_output, "data", prefix, "output", "{db}", "mirna_bs_annotation.txt")
    log:
        os.path.join(path_output, "logs", prefix, "{db}", "get_mirna_bs_annotation.log")
    shell:
        """
        {install_dir}/scripts/get_mirna_bs_annotation.py --chr_ref {input.chr_ref} --genepred {input.gene_prediction} --isoform_fasta {input.fasta} --mirwalk_genomic {input.mirna_bs} --classification {input.classification} --regions {params.regions} --output {output} &> {log}
        """

rule get_genomic_coordinates:
    conda:
        "../../envs/isoannotpy.yaml"
    input:
        uniprot_fasta = _uniprot_files("uniprot_fasta"),
        refseq_fasta = lambda x: select_reference_proteins(x).get("refseq", []),
        ensembl_fasta = lambda x: select_reference_proteins(x).get("ensembl", []),
        phosphosite_files = [
            os.path.join(install_dir, "data/global/PSP_data/Acetylation_site_dataset"),
            os.path.join(install_dir, "data/global/PSP_data/Methylation_site_dataset"),
            os.path.join(install_dir, "data/global/PSP_data/O-GalNAc_site_dataset"),
            os.path.join(install_dir, "data/global/PSP_data/O-GlcNAc_site_dataset"),
            os.path.join(install_dir, "data/global/PSP_data/Phosphorylation_site_dataset"),
            os.path.join(install_dir, "data/global/PSP_data/Sumoylation_site_dataset"),
            os.path.join(install_dir, "data/global/PSP_data/Ubiquitination_site_dataset")],
        refseq_gtf = lambda x: select_reference_protein_gtfs(x).get("refseq", []),
        ensembl_gtf = lambda x: select_reference_protein_gtfs(x).get("ensembl", []),
        uniprot_parsed = rules.prepare_uniprot_data.output,
        chr_ref = select_chromosome_names,
        extra_fasta = lambda x: [fasta for fasta, gtf in extra_protein_sets()],
        extra_gtf = lambda x: [gtf for fasta, gtf in extra_protein_sets()]
    output:
        protein=os.path.join(path_output, "data", prefix, "config", "uniprot", "uniprot_gcord_proteinGenomic.txt"),
        domain=os.path.join(path_output, "data", prefix, "config", "uniprot", "uniprot_gcord_domainGenomic.txt"),
        match=os.path.join(path_output, "data", prefix, "config", "uniprot", "uniprot_protein_match.tsv"),
    params:
        biomart_host = config.get("biomart_host", []),
        anchor = uniprot_match,
        # Empty when there are none, so a run without them has no empty options
        extras = lambda wildcards, input: f" --extra_fasta {input.extra_fasta} --extra_gtf {input.extra_gtf}" if input.extra_fasta else ""
    log:
        os.path.join(path_output, "logs", prefix, "get_genomic_coordinates.log")
    shell:
        """
        {install_dir}/scripts/uniprotPhosphosite_genomicCoordinates.py --uniprot_fasta {input.uniprot_fasta} --refseq_fasta {input.refseq_fasta} --ensembl_fasta {input.ensembl_fasta} --uniprot_parsed {input.uniprot_parsed} --phosphosite_files {input.phosphosite_files} --refseq_gtf {input.refseq_gtf} --ensembl_gtf {input.ensembl_gtf}  --output_protein {output.protein} --output_domain {output.domain} --chr_ref {input.chr_ref} --biomart_host {params.biomart_host} --anchor {params.anchor} --output_match {output.match}{params.extras} &> {log}
        """
        

rule get_uniprot_phosphosite_annotation:
    conda:
        "../../envs/isoannotpy.yaml"
    input:
        fasta_orf=select_fasta_proteins,
        classification=select_sqanti_classification,
        gene_prediction=rules.run_gtftogenepred.output,
        motif_info=rules.get_genomic_coordinates.output.domain,
        chr_ref = select_chromosome_names,
        protein_assoc=select_prot_assoc,
        # The proteins without a match to UniProt, and the ones that get nothing through their match, get
        # features by genome position
        protein_match = rules.get_genomic_coordinates.output.match if uniprot_match == UNIPROT_ANCHOR_DEFAULT else []
    params:
        keep_version = transcript_versioned,
        biomart_host = config.get("biomart_host", []),
        # Empty in the other cases, so their command is the one of v0.9.3
        protein_match = lambda wildcards, input: f" --protein_match {input.protein_match}" if input.protein_match else "",
        # A PTM reported by Swiss-Prot and PhosphoSitePlus is written once, as Swiss-Prot, unless uniprot_ptm_both_sources is on
        both_sources = "--keep_both_sources" if is_feature_enabled("uniprot_ptm_both_sources", default=False) else ""
    output:
        os.path.join(path_output, "data", prefix, "output", "{db}", "uniprot_Phosphosite_info.txt"),
        # Transcripts that took no features by position because their protein and their CDS do not fit
        skipped=os.path.join(path_output, "data", prefix, "output", "{db}", "uniprot_position_skipped.tsv")
    log:
        os.path.join(path_output, "logs", prefix, "{db}", "get_uniprot_phosphosite_annotation.log")
    shell:           
        """
        {install_dir}/scripts/uniprotPhosphosite_annotation.py --orf_fasta {input.fasta_orf} --classification_file {input.classification} --genepred_file {input.gene_prediction} --uniprotmotif_file {input.motif_info} --chr_ref {input.chr_ref} --protein_association {input.protein_assoc} --keep_version {params.keep_version} --db {wildcards.db} --biomart_host {params.biomart_host}{params.protein_match} {params.both_sources} --output {output[0]} --output_skipped {output.skipped} &> {log}
        """


rule parse_protein_databases:
    conda:
        "../../envs/isoannotpy.yaml"
    input:
        uniprot_fasta = _uniprot_files("uniprot_fasta"),
        refseq_fasta=lambda x: select_reference_proteins(x).get("refseq", []),
        ensembl_fasta=lambda x: select_reference_proteins(x).get("ensembl", []),
        # The annotations as downloaded: they give the form of the protein IDs of each database
        refseq_gtf=lambda x: select_downloaded_gtfs(x).get("refseq", []),
        ensembl_gtf=lambda x: select_downloaded_gtfs(x).get("ensembl", []),
        # The proteins of the custom annotation name the isoforms with the same ORF
        custom_fasta=rules.prepare_custom_annotation.output.proteins if db == "mytranscripts" and config.get("annotation") else [],
    output:
        os.path.join(path_output, "data", prefix, "config", "parsed_databases.json")
    params:
        custom_fasta=lambda wildcards, input: f" --custom_fasta {input.custom_fasta}" if input.custom_fasta else "",
        ensembl_fasta_regex=_optional_param("ensembl_fasta_regex", "--ensembl_fasta_regex"),
        refseq_fasta_regex=_optional_param("refseq_fasta_regex", "--refseq_fasta_regex"),
    log:
        os.path.join(path_output, "logs", prefix, "parse_protein_databases.log")
    shell:
        """
        {install_dir}/scripts/parse_protein_databases.py --uniprot_fasta {input.uniprot_fasta} {params.ensembl_fasta_regex} {params.refseq_fasta_regex} --ensembl_fasta {input.ensembl_fasta} --refseq_fasta {input.refseq_fasta} --ensembl_gtf {input.ensembl_gtf} --refseq_gtf {input.refseq_gtf}{params.custom_fasta} --output {output} &> {log}
        """


rule transcript_to_reference:
    conda:
        "../../envs/isoannotpy.yaml"
    input:
        classification_file=select_sqanti_classification,
        corrected_gtf=rules.run_sqanti.output.gtf, 
        fasta_proteins=rules.run_sqanti.output.fasta_proteins,
        species_db=rules.parse_protein_databases.output
    output:
        protein_assoc=os.path.join(path_output, "data", prefix, "output", "{db}", "protein_assoc_data.txt"),
        nmd=os.path.join(path_output, "data", prefix, "output", "{db}", "nmd_data.txt")
    log:
        os.path.join(path_output, "logs", prefix, "{db}", "transcript_to_reference.log")
    shell:
        """
        {install_dir}/scripts/transcript2reference.py --classification_file {input.classification_file} --corrected_gtf {input.corrected_gtf} \
        --corrected_fasta_proteins {input.fasta_proteins} --output_assoc {output.protein_assoc} --output_nmd {output.nmd} \
        --database {wildcards.db} --species_db {input.species_db} &> {log}    
        """

# Same-sequence protein IDs of the reference transcripts, for the protein ID of the GFF3 (GitHub #10).
# Only used in ensembl and refseq modes, through select_protein_ids.
rule reference_protein_assoc:
    conda:
        "../../envs/isoannotpy.yaml"
    input:
        classification=select_sqanti_classification,
        species_db=rules.parse_protein_databases.output
    output:
        os.path.join(path_output, "data", prefix, "output", "{db}", "reference_protein_assoc_data.txt")
    log:
        os.path.join(path_output, "logs", prefix, "{db}", "reference_protein_assoc.log")
    shell:
        """
        {install_dir}/scripts/reference_protein_assoc.py --classification_file {input.classification} --species_db {input.species_db} --database {wildcards.db} --output {output} &> {log}
        """

# NucImport always runs with the mouse model and ID=F (no ID lookups). Its result then depends only on the
# protein sequence, so results are kept in a store that every run shares (nls_cache)
nucimport_jar = os.path.join(install_dir, "software/NucImport/NucImportMay2012.jar")
nucimport_organism = "Mouse"
nucimport_id_flag = "ID=F"
nls_cache_option = (f"--cache_dir {nucimport_cache_dir}"
                    if is_feature_enabled("nls_cache", True) else "--no_cache")
nucimport_options = f"--model {nls_model} --organism {nucimport_organism} --id_flag {nucimport_id_flag} --jar {nucimport_jar} {nls_cache_option}"

rule filter_nls:
    conda:
        "../../envs/isoannotpy.yaml"
    input: 
        select_fasta_proteins
    output: 
        os.path.join(path_output,"data",prefix,"output","{db}","nls","nls_filtered_proteins.fa")
    log:
        os.path.join(path_output, "logs", prefix, "{db}", "filter_nls.log")
    shell: 
        """
        {install_dir}/scripts/nls_filter.py --input {input} --output {output} &> {log}
        """

rule nls_deduplicate:
    conda: 
        "../../envs/isoannotpy.yaml"
    input: 
        rules.filter_nls.output
    output:
        fasta = os.path.join(path_output,"data",prefix,"output","{db}","nls","unique_proteins.fa"),
        mapping = os.path.join(path_output,"data",prefix,"output","{db}","nls","protein_mapping.tsv")
    log: 
        os.path.join(path_output, "logs", prefix, "{db}", "nls_deduplicate.log")
    shell:
        """
        {install_dir}/scripts/deduplicate_proteins.py --input {input} \
            --output_fasta {output.fasta} --output_mapping {output.mapping} &> {log}
        """

rule nls_cache_lookup:
    conda:
        "../../envs/isoannotpy.yaml"
    input:
        rules.nls_deduplicate.output.fasta
    output:
        to_predict = os.path.join(path_output,"data",prefix,"output","{db}","nls","to_predict.fa"),
        cached = os.path.join(path_output,"data",prefix,"output","{db}","nls","cached_results.txt")
    log:
        os.path.join(path_output, "logs", prefix, "{db}", "nls_cache_lookup.log")
    shell:
        """
        {install_dir}/scripts/nls_cache.py lookup --fasta {input} {nucimport_options} \
            --to_predict {output.to_predict} --cached {output.cached} &> {log}
        """

rule split_proteins:
    input: 
        rules.nls_cache_lookup.output.to_predict
    output: 
        expand(os.path.join(path_output,"data",prefix,"output","{{db}}","nls", "chunks_temp", "chunk_{n}.fa"), n=range(nls_chunks))
    log:
        os.path.join(path_output, "logs", prefix, "{db}", "split_proteins.log")
    shell:
        """
        mkdir -p $(dirname {output[0]})
        # Create every chunk first: with fewer proteins than nls_chunks, awk leaves some of them unwritten
        for chunk in {output}; do : > $chunk; done
        awk 'BEGIN {{RS=">"; FS="\\n"}} \
             NR>1 {{ \
                out_file = "{path_output}/data/{prefix}/output/{wildcards.db}/nls/chunks_temp/chunk_" (i++ % {nls_chunks}) ".fa"; \
                print ">"$0 > out_file; \
             }}' {input} 2> {log}
        """

rule run_nucimport:
    input: 
        os.path.join(path_output, "data", prefix, "output", "{db}", "nls", "chunks_temp", "chunk_{n}.fa")
    output: 
        os.path.join(path_output,"data",prefix,"output","{db}","nls","tmp", "output_chunk_{n}.txt")
    log:
        os.path.join(path_output, "logs", prefix, "{db}", "run_nucimport", "run_nucimport_chunk_{n}.log")
    params:
        jar_dir = os.path.dirname(nucimport_jar),
        jar_name = os.path.basename(nucimport_jar),
        work_dir = os.path.join(path_output, "data", prefix, "output", "{db}", "nls", "tmp", "nucimport_chunk_{n}")
    shell:
        """
        # NucImport reads its model files from the current folder and also writes its results to aout.txt there.
        # Each chunk runs in its own folder with links to the model files, so parallel runs do not share aout.txt.
        # Link only the files the jar reads: a glob would also link an aout.txt left in software/NucImport by older runs.
        # An empty chunk (fewer proteins than nls_chunks) gets an empty output: starting Java for it takes about 6 s for nothing.
        if [ ! -s {input} ]; then
            : > {output}
            echo "Empty chunk: NucImport not run" > {log}
        else
            rm -rf {params.work_dir}
            mkdir -p {params.work_dir}
            ln -s {params.jar_dir}/{params.jar_name} {params.jar_dir}/*.mod {params.jar_dir}/HomologFinal*.txt {params.jar_dir}/Int*.txt {params.work_dir}/
            (cd {params.work_dir} && java -Xmx{nls_java_memory} -jar {params.jar_name} {input} {nls_model} {nucimport_organism} {nucimport_id_flag} > {output} 2> {log})
            rm -rf {params.work_dir}
        fi
        """

rule merge_nls_chunks:
    input: 
        # The cached results go first: they always start with the header, even when every chunk is empty
        cached = rules.nls_cache_lookup.output.cached,
        chunks = expand(os.path.join(path_output,"data",prefix,"output","{{db}}","nls","tmp", "output_chunk_{n}.txt"), n=range(nls_chunks))
    output: 
        os.path.join(path_output,"data",prefix,"output","{db}","nls","output_merged.txt")
    log:
        os.path.join(path_output,"logs",prefix,"{db}","nls_chunks_merged.log")
    shell:
        """
        # Each chunk starts with a header line and a line of stars. Keep them once and match them by
        # pattern: skipping a fixed number of lines lost the first protein of every chunk but the first.
        awk '/^Protein ID\\t/ {{ if (!header++) print; next }} /^\\*+$/ {{ if (!stars++) print; next }} {{ print }}' {input.cached} {input.chunks} > {output} 2> {log}
        """

rule nls_cache_store:
    conda:
        "../../envs/isoannotpy.yaml"
    input:
        fasta = rules.nls_cache_lookup.output.to_predict,
        results = rules.merge_nls_chunks.input.chunks
    output:
        missing = os.path.join(path_output,"data",prefix,"output","{db}","nls","nucimport_missing.txt")
    log:
        os.path.join(path_output, "logs", prefix, "{db}", "nls_cache_store.log")
    params:
        name = lambda wildcards: f"{prefix}_{wildcards.db}"
    shell:
        """
        {install_dir}/scripts/nls_cache.py store --fasta {input.fasta} {nucimport_options} \
            --results {input.results} --name {params.name} --missing {output.missing} &> {log}
        """

rule parse_nls:
    conda:
        "../../envs/isoannotpy.yaml"
    input:
        rules.merge_nls_chunks.output
    output:
        os.path.join(path_output,"data",prefix,"output","{db}","nls","nls_parsed.tsv")
    log:
        os.path.join(path_output, "logs", prefix, "{db}", "parse_nls.log")
    params:
        t_imp = config.get("nls_threshold_import", 0.7),
        t_cnls = config.get("nls_threshold_cnls", 0.3)
    shell:
        """
        {install_dir}/scripts/parse_nls.py --input {input} \
            --threshold_imp {params.t_imp} --threshold_cnls {params.t_cnls} \
            --output {output} &> {log}
        """

rule expand_nls:
    conda: 
        "../../envs/isoannotpy.yaml"
    input:
        parsed_tsv = rules.parse_nls.output,
        mapping = rules.nls_deduplicate.output.mapping,
        # Not read: makes the run store the new results and stop when most proteins got none
        missing = rules.nls_cache_store.output.missing
    output:
        os.path.join(path_output,"data",prefix,"output","{db}","nls","nls_final_expanded.tsv")
    log:
       os.path.join(path_output, "logs", prefix, "{db}", "expand_nls.log")
    shell:
        """
        {install_dir}/scripts/expand_nls_annotation.py --parsed {input.parsed_tsv} \
            --mapping {input.mapping} --output {output} &> {log}
        """

# LAYERS
# Gene names and GO terms of the Ensembl release of biomart_host, saved once and read by layer_go and
# layer_reactome. BioMart is not asked inside the layers: www.ensembl.org serves the newest release,
# which is not the release of the downloaded files for long.
rule get_biomart_table:
    conda:
        "../../envs/isoannotpy.yaml"
    resources:
        n_downloads=1
    output:
        os.path.join(biomart_dir, f"{config.get('biomart_dataset') or 'biomart'}_biomart.tsv")
    params:
        biomart_host=biomart_host,
        record=lambda wildcards, output: record_source(biomart_source, output[0]),
        biomart_dataset=config.get("biomart_dataset", []),
        ensembl_gtf_url=_optional_param("ensembl_gtf", "--ensembl_gtf_url")
    log:
        os.path.join(path_output, "logs", prefix, "get_biomart_table.log")
    shell:
        """
        {install_dir}/scripts/save_biomart_tables.py --biomart_host {params.biomart_host} --biomart_dataset {params.biomart_dataset} --output {output}.$(hostname).$$.tmp {params.ensembl_gtf_url} &> {log}
        mv {output}.$(hostname).$$.tmp {output}
        {params.record}
        # A BioMart release that is not the release of the files is shown in the run, not only in the log
        grep "WARNING" {log} >&2 || true
        """


def select_biomart_table(wildcards=None):
    # A table given with biomart_table is read as it is, and nothing is downloaded
    return config.get("biomart_table") or rules.get_biomart_table.output


rule layer_go:
    conda:
        "../../envs/isoannotpy.yaml"
    input:
        classification_file=select_sqanti_classification,
        biomart_table=select_biomart_table
    output:
        _output_layer_db("layer_go")
    params:
        db=db,
        gene_column=biomart_gene_column()
    log:
        os.path.join(path_output, "logs", prefix, "{db}", "layer_go.log")
    shell:
        """
        {install_dir}/scripts/layer_go.py --classification_file {input.classification_file} --output {output} --db {params.db}{params.gene_column} --biomart_table {input.biomart_table} &> {log}
        """


rule layer_interproscan:
    conda:
        "../../envs/isoannotpy.yaml"
    input:
        interproscan_file=rules.parse_interproscan.output,
        pfam=rules.prepare_pfam_clan.output,
        clan_desc=rules.get_pfam_clan_desc.output,
        classification_file=select_sqanti_classification,
        t=rules.prepare_pfam_clan.input
    output:
       _output_layer_db("layer_interproscan")
    log:
        os.path.join(path_output, "logs", prefix, "{db}", "layer_interproscan.log")
    shell:
        """
        (echo {input.t}
        echo {input.pfam}
        {install_dir}/scripts/layer_interproscan.py --interproscan_file {input.interproscan_file} --pfam_file {input.pfam} --pfam_clan_desc {input.clan_desc} --classification_file {input.classification_file} --output {output}) &> {log}
        """


rule layer_exons:
    conda:
        "../../envs/isoannotpy.yaml"
    input:
        gtf_file=select_gtf,
        chr_ref=select_gtf_chromosome_names
    output:
        _output_layer_db("layer_exons")
    log:
        os.path.join(path_output, "logs", prefix, "{db}", "layer_exons.log")
    shell:
        """
        {install_dir}/scripts/layer_exons.py --gtf_file {input.gtf_file} --chr_ref {input.chr_ref} --output {output} &> {log}
        """


rule layer_junctions:
    conda:
        "../../envs/isoannotpy.yaml"
    input:
        junctions_file=lambda x: select_sqanti_output(x).junctions, 
        classification_file=select_sqanti_classification 
    output:
        _output_layer_db("layer_junctions")
    log:
        os.path.join(path_output, "logs", prefix, "{db}", "layer_junctions.log")
    shell:
        """
        {install_dir}/scripts/layer_junctions.py --junctions_file {input.junctions_file} --classification_file {input.classification_file} --output {output} &> {log}
        """

rule layer_nmd:
    conda:
        "../../envs/isoannotpy.yaml"
    input:
        nmd_file=select_nmd_file,
        classification_file=select_sqanti_classification
    output:
        _output_layer_db("layer_nmd")
    log:
        os.path.join(path_output, "logs", prefix, "{db}", "layer_nmd.log")
    shell:
        """
        {install_dir}/scripts/layer_nmd.py --nmd_file {input.nmd_file} --classification_file {input.classification_file} --output {output} &> {log}
        """


rule layer_reactome:
    conda:
        "../../envs/isoannotpy.yaml"
    input:
        classification_file=select_sqanti_classification,
        reactome_file=rules.get_reactome.output,
        biomart_table=select_biomart_table
    params:
        species=config.get("scientific_name") or "",
        db=db,
        gene_column=biomart_gene_column()
    output:
        _output_layer_db("layer_reactome")
    log:
        os.path.join(path_output, "logs", prefix, "{db}", "layer_reactome.log")
    shell:
        """
        {install_dir}/scripts/layer_reactome.py --reactome_file {input.reactome_file} --classification_file {input.classification_file} --species {params.species:q} --db {params.db}{params.gene_column} --biomart_table {input.biomart_table} --output {output} &> {log}
        """


rule layer_repeatmasker:
    conda:
        "../../envs/repeats.yaml"
    input:
        repeatmasker_file=rules.run_repeatmasker.output,
        classification_file=select_sqanti_classification
    output:
        _output_layer_db("layer_repeatmasker")
    log:
        os.path.join(path_output, "logs", prefix, "{db}", "layer_repeatmasker.log")
    shell:
        """
        {install_dir}/scripts/layer_repeatmasker.py --repeatmasker_file {input.repeatmasker_file} --classification_file {input.classification_file} --output {output} &> {log}
        """

rule layer_mirna_bs:
    input:
        mirna_bs_file=rules.get_mirna_bs_annotation.output
    output:
        _output_layer_db("layer_mirna_bs")
    log:
        os.path.join(path_output, "logs", prefix, "{db}", "layer_mirna_bs.log")
    # sort -u compares only the -k keys, so different miRNAs or features at the same coordinates were merged;
    # uniq drops whole-line duplicates only. LC_ALL=C makes sort break key ties bytewise, so equal lines are adjacent.
    shell:
        """
        LC_ALL=C sort -V -k1,1 -k4,4n -k5,5n {input.mirna_bs_file} 2> {log} | uniq > {output}
        """

rule layer_uniprot:
    input:
        uniprot_file=rules.get_uniprot_phosphosite_annotation.output[0],
    output:
        _output_layer_db("layer_uniprot")
    log:
        os.path.join(path_output, "logs", prefix, "{db}", "layer_uniprot.log")
    # Whole-line dedup, as in layer_mirna_bs. A PTM reported by both Swiss-Prot and PhosphoSitePlus has
    # two rows here only with uniprot_ptm_both_sources: uniprotPhosphosite_annotation.py leaves out the second one.
    shell:
        """
        LC_ALL=C sort -V -k1,1 -k3,3 -k4,4n -k5,5n {input.uniprot_file} 2> {log} | uniq > {output}
        """


rule layer_utrscan:
    conda:
        "../../envs/isoannotpy.yaml"
    input:
        utrscan_file=rules.run_utrscan.output,
        classification_file=select_sqanti_classification
    output:
        _output_layer_db("layer_utrscan")
    log:
        os.path.join(path_output, "logs", prefix, "{db}", "layer_utrscan.log")
    params:
        utrsite_cmd = rules.run_utrscan.params.utrsite_cmd,
        skip_noncoding = "" if is_feature_enabled("utrscan_noncoding", default=True) else "--skip_noncoding",
        lineage = "--lineage " + " ".join(species_lineage()) if species_lineage() else ""
    shell:
        """
        {install_dir}/scripts/layer_utrscan.py --utrscan_file {input.utrscan_file} --classification_file {input.classification_file} --utrsite_file {params.utrsite_cmd} {params.skip_noncoding} {params.lineage} --output {output} &> {log}
        """

rule layer_nls:
    input:
        nls = rules.expand_nls.output,
        classification=select_sqanti_classification
    output: 
       _output_layer_db("layer_nls")
    log:
        os.path.join(path_output, "logs", prefix, "{db}", "layer_nls.log")
    shell:
        """
        {install_dir}/scripts/layer_nls.py \
            --nls_file {input.nls} \
            --classification_file {input.classification} \
            --output {output}.tmp &> {log}
        sort -V -k1,1 -k4,4n {output}.tmp > {output}
        rm {output}.tmp
        """

# The user's own features (annotation: a GFF3 on the genome, on the transcripts of an annotation or on
# the isoforms). Without the key the rule has no outputs, so it is skipped. It is also skipped when the custom
# annotation only has gene models: the layers would be empty files, which look like layers that failed.
# The files are read here, while the Snakefile is loaded, because Snakemake needs the outputs of a rule then
def custom_annotation_has_features():
    annotation_files = config_list("annotation")
    missing = [annotation_file for annotation_file in annotation_files if not os.path.isfile(annotation_file)]
    if missing:
        sys.exit(f"ERROR: The custom annotation {', '.join(missing)} does not exist. Give the full path of each file "
                 f"of annotation.")
    return bool(annotation_files) and has_feature_lines(annotation_files)

custom_features_on = custom_annotation_has_features()

def _output_custom_features(filename):
    if not custom_features_on:
        return []
    return os.path.join(path_output, "data", prefix, "output", "{db}", "layers", filename)

rule layer_custom_features:
    conda:
        "../../envs/isoannotpy.yaml"
    input:
        custom_annotation=config_list("annotation"),
        gene_models=rules.prepare_custom_annotation.output.gtf,
        gene_prediction=rules.run_gtftogenepred.output,
        classification=select_sqanti_classification,
        chr_ref=select_chromosome_names,
        genome=select_genome,
        # The annotations of the databases of the run, for the features given on their transcripts
        database_gtfs=lambda wildcards: [gtf for gtfs in select_reference_protein_gtfs(wildcards).values() for gtf in gtfs]
    output:
        transcript=_output_custom_features("layer_custom_transcript.gtf"),
        protein=_output_custom_features("layer_custom_protein.gtf"),
        left_out=_output_custom_features("layer_custom_left_out.tsv")
    log:
        os.path.join(path_output, "logs", prefix, "{db}", "layer_custom_features.log")
    shell:
        """
        {install_dir}/scripts/layer_custom_features.py --custom_annotation {input.custom_annotation} --genepred_file {input.gene_prediction} --classification_file {input.classification} --chr_ref {input.chr_ref} --genome_fasta {input.genome} --gene_models {input.gene_models} --output_transcript {output.transcript} --output_protein {output.protein} --output_left_out {output.left_out} --database_gtfs {input.database_gtfs} &> {log}
        """

# GET EVERYTHING TOGETHER
rule tappas_annotation:
    conda:
        "../../envs/isoannotpy.yaml"
    input:
        transcript_block = [
            rules.layer_utrscan.output if layer_on("utrscan") else [],
            rules.layer_repeatmasker.output if layer_on("repeatmasker") else [],
            rules.layer_nmd.output,
            rules.layer_mirna_bs.output if layer_on("mirna") else [],
            rules.layer_custom_features.output.transcript
        ] + config.get("extra_transcript_layers", []),
        genomic_block = [
            rules.layer_exons.output,
            rules.layer_junctions.output,
        ] + config.get("extra_genomic_layers", []),
        protein_block = [
            rules.layer_go.output if layer_on("go") else [],
            rules.layer_reactome.output if layer_on("reactome") else [],
            rules.layer_interproscan.output if layer_on("interproscan") else [],
            rules.layer_uniprot.output if layer_on("uniprot") else [],
            rules.layer_nls.output if layer_on("nls") else [],
            rules.layer_custom_features.output.protein
        ] + config.get("extra_protein_layers", []),
        classification_file=select_sqanti_classification,
        gene_desc=[],
        protein_assoc=select_protein_ids
    output:
        os.path.join(path_output, "data", prefix, f"{species_name}_tappas_{{db}}_annotation_file.gff3")
    log:
        os.path.join(path_output, "logs", prefix, "{db}", "tappas_annotation.log")
    # No re-sort: t2goAnnotationFile.py already writes each transcript's lines in the order of the legacy
    # tappAS files, starting with the transcript line. Sorting on the start column moved GO, gene and
    # protein lines before it. tappAS needs the transcript line first in each block.
    shell:
        """
        {install_dir}/scripts/t2goAnnotationFile.py --classification_file {input.classification_file}  \
         --gene_desc_file {input.gene_desc} --input_transcripts {input.transcript_block} --input_genomic {input.genomic_block} \
         --input_protein  {input.protein_block} --output {output}.tmp --gene_desc_file {input.gene_desc} --protein_association {input.protein_assoc} &> {log}
        mv {output}.tmp {output}
        """


rule renameFeatures:
    conda:
        "../../envs/isoannotpy.yaml"
    input:
        rules.tappas_annotation.output
    output:
        os.path.join(path_output, "data", prefix, f"{species_name}_tappas_{{db}}_annotation_file.gff3_mod") 
    log:
        os.path.join(path_output, "logs", prefix, "{db}", "renameFeatures.log")
    shell:
        """
        {install_dir}/scripts/renameFeatures.py {input} &> {log}
        """

def reference_files():
    """The downloads of a run and the files given by the user, as (name, source, file). The name is the config key."""
    references = []
    for source_db, keys in [("ensembl", ["ensembl_genome", "ensembl_gtf", "ensembl_proteins"]),
                            ("refseq", ["refseq_chromosome_names", "refseq_gtf", "refseq_proteins"])]:
        for key in keys:
            if config.get(key):
                references.append((key, config[key], download_file(key, source_db)))
    for key in ["uniprot_dat", "uniprot_fasta"]:
        references += [(key, url if is_address(url) else "given by the user", uniprot_file)
                       for url, uniprot_file in zip(config_list(key), _uniprot_files(key))]
    for key in ["pfam_clan_url", "pfam_clan_desc_url"]:
        if config.get(key):
            references.append((key, config[key], download_file(key, "pfam")))
    if layer_on("reactome"):
        references.append(("reactome", config["reactome_pathways"], rules.get_reactome.output[0]))
    for region in mirwalk_regions():
        references.append((f"mirwalk_{region}", config.get("mirna_mirwalk_sites", {}).get(region, ""), os.path.join(mirwalk_dir(), f"{region}.zip")))
    for key, rule_output in [("mirna_refseq_rna", rules.get_rna_fasta_mirwalk.output), ("mirna_refseq_gtf", rules.get_gtf_mirwalk.output)]:
        if config.get(key):
            references.append((key, config[key], rule_output[0]))
    if config.get("biomart_table"):
        references.append(("biomart_table", "given by the user", config["biomart_table"]))
    else:
        references.append(("biomart_table", biomart_source, rules.get_biomart_table.output[0]))
    for dfam_file in sorted(glob.glob(os.path.join(dfam_dir, "*.h5"))):
        references.append(("dfam", f"{config.get('dfam_url')}/{os.path.basename(dfam_file)}.gz", dfam_file))
    references.append(("repeatmasker", config.get("repeatmasker_url", ""), repeatmasker_dir))
    for key in ["isoforms", "annotation", "genome", "chromosome_names"]:
        # The custom annotation can be several files
        for user_file in config_list(key) if key == "annotation" else [config.get(key)]:
            if user_file:
                references.append((key, "given by the user", user_file))
    return references


def check_download_sources():
    """
    A file that is already in the shared folder is not downloaded again. If it came from another address than
    the one this run asks for, the run stops instead of using it: it would be the wrong file with the right name.
    """
    if not path_shared:
        return
    for name, source, path in reference_files():
        table = os.path.join(os.path.dirname(path), "downloaded_from.tsv")
        if not os.path.isfile(path) or not os.path.isfile(table):
            continue
        with open(table) as handle:
            recorded = {fields[0]: fields[1] for fields in (line.rstrip("\n").split("\t") for line in handle) if len(fields) >= 2}
        earlier_source = recorded.get(os.path.basename(path))
        # A file the user gives by its path is used as it is, also when it is one of the shared folder
        if earlier_source and earlier_source != str(source) and source != "given by the user":
            raise ValueError(f"{path} is in the shared folder, but it was downloaded from {earlier_source} and this run "
                             f"asks for {source}. To download it again, delete the folder {os.path.dirname(path)}. "
                             f"To keep both, give this run another shared folder with --shareddir.")

check_download_sources()


# The record of the run (isoannot_run.yaml) is written when the run starts, so a run that fails or is killed still
# says how it was made. It is written again when the run ends, with its state and the references that were downloaded
def record_run(status):
    write_run_record(os.path.join(path_output, "isoannot_run.yaml"), install_dir, config, reference_files(),
                     status, os.environ.get("ISOANNOT_COMMAND"))

onstart:
    record_run("running")

onsuccess:
    record_run("finished")

onerror:
    record_run("failed")


# TODO ASK the user the directory where they want to store the final annotation. Connect with isoannot.sh script
# rule copyToOutDIR:
#     input:
#         rules.renameFeatures.output
#     output:

#     shell:
#         """
#             cp {input} {output}
#         """
