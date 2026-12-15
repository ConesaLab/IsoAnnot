"""
Checks the configuration of a run before any job starts, and reports every problem together.

A wrong value that is only read by a late rule (a threshold of the NLS layer, the miRWalk file of a region) used
to stop the run hours after it started. It is imported by the Snakefiles of config/generic, so it only needs the
standard library and the modules of this folder.
"""
import os
import re
import sys
from urllib.parse import urlparse

from run_settings import DATABASE_KEYS

# Keys that take one value of a list
CHOICES = {
    "uniprot_match": ("id_first", "links", "sequence"),
    "repeatmasker_dfam": ("curated", "all"),
    "mirna_mirbase_set": ("high_confidence", "all"),
    "mirna_site_types": ("canonical", "canonical_6mer", "all"),
}
# The values that turned the Reactome layer off up to v0.9.3
REACTOME_OFF = ("no", "false", "off", "0", "none")
# Keys that turn something on or off
SWITCHES = ("nls_cache", "uniprot_ptm_both_sources", "utrscan_noncoding", "utrscan_taxon_filter", "ensembl_transcript_versioned")
SWITCH_VALUES = ("true", "false", "yes", "no", "on", "off", "1", "0")
# Keys that take a whole number from 1, and keys that take a number from 0 to 1
WHOLE_NUMBERS = ("nls_chunks", "utrscan_chunks")
FRACTIONS = ("nls_threshold_import", "nls_threshold_cnls", "mirna_min_score")
MIRNA_REGIONS = ("3UTR", "5UTR", "CDS", "noncoding")
# Files of the user, which have to be on disk. The isoforms are not here: isoforms_format reads them
USER_FILES = ("genome", "annotation", "chromosome_names", "biomart_table",
              "extra_transcript_layers", "extra_genomic_layers", "extra_protein_layers")
# Addresses that a layer downloads from. They are checked when the run makes the layer
LAYER_ADDRESSES = {
    "reactome": ("reactome_pathways",),
    "interproscan": ("pfam_clan_url", "pfam_clan_desc_url"),
    "repeatmasker": ("dfam_url", "repeatmasker_url"),
    "mirna": ("mirna_refseq_rna", "mirna_refseq_gtf", "refseq_chromosome_names"),
}


def is_address(value):
    """A web address (https://..., ftp://...), and not the path of a file."""
    parsed = urlparse(str(value))
    return parsed.scheme in ("http", "https", "ftp") and bool(parsed.netloc)


def as_list(value):
    """A value that can be one item or several: a YAML list, or the items separated by commas after --config."""
    if value is None or value == "":
        return []
    if isinstance(value, str):
        value = value.split(",")
    elif not isinstance(value, (list, tuple)):
        value = [value]
    return [str(item).strip() for item in value if str(item).strip()]


def is_set(config, key):
    return config.get(key) is not None and config.get(key) != ""


def value_problems(config):
    """The keys whose value is not one of the values they take."""
    problems = []
    for key, choices in CHOICES.items():
        if is_set(config, key):
            # Dfam is the only one of them that is read without its capitals
            value = str(config[key]).lower() if key == "repeatmasker_dfam" else str(config[key])
            if value not in choices:
                problems.append(f"{key} is {config[key]}, and it has to be {', '.join(choices[:-1])} or {choices[-1]}.")
    for key in SWITCHES:
        if is_set(config, key) and str(config[key]).lower() not in SWITCH_VALUES:
            problems.append(f"{key} is {config[key]}, and it has to be True or False.")
    for key in WHOLE_NUMBERS:
        if is_set(config, key) and not (re.fullmatch(r"\d+", str(config[key])) and int(config[key]) >= 1):
            problems.append(f"{key} is {config[key]}, and it has to be a whole number from 1.")
    for key in FRACTIONS:
        if is_set(config, key):
            try:
                in_range = not isinstance(config[key], bool) and 0 <= float(config[key]) <= 1
            except (TypeError, ValueError):
                in_range = False
            if not in_range:
                problems.append(f"{key} is {config[key]}, and it has to be a number from 0 to 1.")
    if is_set(config, "nls_java_memory") and not re.fullmatch(r"\d+[kKmMgG]", str(config["nls_java_memory"])):
        problems.append(f"nls_java_memory is {config['nls_java_memory']}, and it has to be a number and a unit, as "
                        f"Java takes it after -Xmx: 2g, 512m.")
    wrong_taxa = [taxon for taxon in as_list(config.get("taxonomy_lineage")) if not re.fullmatch(r"\d+", taxon)]
    if wrong_taxa:
        problems.append(f"taxonomy_lineage has values that are not NCBI taxonomy IDs, which are numbers: {', '.join(wrong_taxa)}.")
    if str(config.get("reactome_pathways", "")).strip().lower() in REACTOME_OFF:
        problems.append(f"reactome_pathways is {config['reactome_pathways']}, and it has to be the address of the Reactome "
                        f"file of pathways. To leave the Reactome layer out, use --skip reactome.")
    return problems


def file_problems(config):
    """The files of the user that are not on disk."""
    problems = []
    for key in USER_FILES:
        for user_file in as_list(config.get(key)):
            if not os.path.isfile(user_file):
                problems.append(f"The {key} file does not exist: {user_file}")
    for key in ("uniprot_fasta", "uniprot_dat"):
        for user_file in as_list(config.get(key)):
            if not is_address(user_file) and not os.path.isfile(user_file):
                problems.append(f"The {key} file {user_file} does not exist. Give a web address, or the full path of a "
                                f"file on disk.")
    return problems


def reference_problems(config, mode, databases):
    """
    The genome is the one of Ensembl, or the one of the user in a run without the Ensembl database. The isoforms
    of a run with no database are compared with the annotation of the user.
    """
    problems = []
    if mode == "mytranscripts" and not databases and not config.get("annotation"):
        problems.append("The run uses no database (the configuration has no Ensembl or RefSeq addresses, or the run "
                        "asked for --databases none), so it needs your annotation of the species as the reference: "
                        "--annotation annotation.gff3 (a GFF3 or a GTF), or --config annotation=/abs/annotation.gff3")
    return problems + genome_problems(config, databases)


def genome_problems(config, databases):
    """The genome of the user, in a run without the Ensembl database only, and not gzipped."""
    genome = config.get("genome")
    if "ensembl" in databases:
        if genome:
            return ["genome is for runs without the Ensembl database. This run uses the Ensembl genome of the species "
                    "config (ensembl_genome), so leave genome out, or leave Ensembl out of --databases."]
        return []
    if not genome:
        return ["The run does not use the Ensembl database, so it needs the genome of the species: --genome genome.fa, "
                "or --config genome=/abs/genome.fa"]
    if str(genome).endswith(".gz"):
        return [f"genome has to be a plain FASTA, because SQANTI3 does not read a gzipped genome. Decompress it first: "
                f"gunzip -k {genome}"]
    return []


def address_problems(config, databases, skip_layers):
    """The addresses of the databases of the run and of the layers it makes that are not web addresses."""
    problems = []
    keys = [key for database in databases for key in DATABASE_KEYS[database]]
    if "refseq" in databases:
        if is_set(config, "refseq_chromosome_names"):
            keys.append("refseq_chromosome_names")
        else:
            problems.append("The configuration has the RefSeq addresses but no refseq_chromosome_names: the address of "
                            "NCBI's table of the chromosomes of the assembly (chr2acc), which the RefSeq annotation is "
                            "read with.")
    for layer, layer_keys in LAYER_ADDRESSES.items():
        if layer not in skip_layers:
            keys += [key for key in layer_keys if is_set(config, key)]
    for key in dict.fromkeys(keys):
        # value_problems says what to do with a Reactome address that is a switch
        if key == "reactome_pathways" and str(config[key]).strip().lower() in REACTOME_OFF:
            continue
        if not is_address(config.get(key)):
            problems.append(f"{key} is {config.get(key)}, and it has to be a web address (https://..., ftp://...).")
    return problems


def mirna_problems(config, skip_layers):
    """The regions of the miRNA layer, and the miRWalk file of each one."""
    if "mirna" in skip_layers or not is_set(config, "mirna_regions"):
        return []
    problems = []
    regions = as_list(config["mirna_regions"])
    unknown = [region for region in regions if region not in MIRNA_REGIONS]
    if unknown:
        problems.append(f"mirna_regions takes {', '.join(MIRNA_REGIONS[:-1])} and {MIRNA_REGIONS[-1]}, and this is not "
                        f"one of them: {', '.join(unknown)}.")
    sites = config.get("mirna_mirwalk_sites") or {}
    if not isinstance(sites, dict):
        return problems + ["mirna_mirwalk_sites has to be a table with one address for each region (3UTR: https://...), "
                           "which can only be written in a configuration file."]
    # noncoding is not a miRWalk file: it keeps the sites on the isoforms without a CDS
    for region in regions:
        if region in MIRNA_REGIONS[:-1] and sites and not is_address(sites.get(region)):
            problems.append(f"mirna_regions has {region}, and mirna_mirwalk_sites has no address of the miRWalk file of "
                            f"that region.")
    return problems


def install_problems(config, skip_layers, install_dir):
    """The tools that IsoAnnot does not install by itself. Only a run that executes jobs needs them (check_install)."""
    if str(config.get("check_install", False)).lower() != "true" or "interproscan" in skip_layers:
        return []
    interproscan = os.path.join(install_dir, str(config.get("interproscan_path", "")))
    if os.path.isfile(interproscan) and os.access(interproscan, os.X_OK):
        return []
    return [f"InterProScan is not installed: {interproscan} does not exist or cannot be run. Install it with "
            f"InterproScan_install.sh, give its place with interproscan_path, or leave the layer out with --skip interproscan."]


def config_problems(config, mode, databases, skip_layers, install_dir):
    """Every problem of the configuration of the run, as a list of sentences. Empty when the run can start."""
    return (value_problems(config) + file_problems(config) + reference_problems(config, mode, databases)
            + address_problems(config, databases, skip_layers) + mirna_problems(config, skip_layers)
            + install_problems(config, skip_layers, install_dir))


def stop_on_problems(problems):
    """Stops the run with every problem in one message."""
    if not problems:
        return
    if len(problems) == 1:
        sys.exit(f"ERROR: {problems[0]}")
    lines = [f"ERROR: The configuration of the run has {len(problems)} problems, so the run is not started:"]
    lines += [f"  {number}. {problem}" for number, problem in enumerate(problems, 1)]
    sys.exit("\n".join(lines))
