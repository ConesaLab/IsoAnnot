"""
The configuration keys IsoAnnot knows, and the check that stops a run with a key that is not one of them.

It is imported by config/generic/Snakefile.smk, so it only needs the standard library.
A key with a typo (layer_g0=no) used to be accepted and ignored, and the run went on with the default.
"""
import difflib
import sys

# A new key that the rules read has to be added here: tests/test_config_keys.py fails when one is missing
KNOWN_KEYS = {
    # Set by isoannot.sh from its own options
    "databases", "path_output", "shared_dir", "scratch_dir",
    # The files of the user (--isoforms, --annotation, --genome, --chromosome_names)
    "gtf_cdna", "fasta_cdna", "custom_annotation", "genome_fasta", "chromosome_names",
    # The species
    "species", "species_name", "prefix", "taxonomy_lineage", "ensembl_transcript_versioned",
    # Addresses of the databases
    "ensembl_reference", "ensembl_gtf", "ensembl_proteins", "ensembl_cdna", "ensembl_fasta_regex",
    "refseq_gtf", "refseq_proteins", "refseq_cdna", "refseq_chr_accessions", "refseq_fasta_regex",
    "uniprot_fasta", "uniprot_dat",
    # GO and Reactome
    "layer_go", "reactome", "biomart_host", "biomart_dataset", "biomart_schema", "biomart_table",
    # UniProt and PhosphoSitePlus
    "uniprot_anchor", "ptm_both_sources",
    # InterProScan and Pfam
    "interproscan_path", "pfam_clan_url", "pfam_clan_desc_url",
    # NucImport
    "nls_model", "nls_chunks", "nls_java_memory", "nls_cache", "nls_threshold_import", "nls_threshold_cnls",
    # UTRscan
    "utrscan_chunks", "utrscan_noncoding", "utrscan_taxon_filter",
    # RepeatMasker. repeatmasker is the old name of repeat_masker
    "repeat_masker", "repeatmasker", "repeatmasker_dfam", "dfam_url", "dfam_prefix", "repeatmasker_url",
    "repeatmasker_sha256",
    # miRNA binding sites
    "mirwalk_urls", "rna_fasta_mirwalk", "gtf_mirwalk", "mirna_regions_to_use", "mirna_mirbase_set",
    "mirna_site_types", "mirna_db_evidence_score_threshold",
    # Layers made outside IsoAnnot, added to the blocks of the GFF3
    "transcript_gtf", "genomic_gtf", "protein_gtf",
}


def unknown_keys(config):
    """
    The keys of the configuration that IsoAnnot does not know, each with the known key that is closest to it
    (None when no key is close).

    :param config: the configuration of the run, after the defaults, the species config and --config
    :return: list of (key, closest known key or None), sorted by key
    """
    unknown = []
    for key in sorted(str(key) for key in config if key not in KNOWN_KEYS):
        close = difflib.get_close_matches(key, sorted(KNOWN_KEYS), n=1, cutoff=0.7)
        unknown.append((key, close[0] if close else None))
    return unknown


def check_config_keys(config, config_files=()):
    """
    Stops the run when the configuration has a key that IsoAnnot does not know.

    :param config: the configuration of the run, after the defaults, the species config and --config
    :param config_files: the configuration files of the run, named in the message
    """
    unknown = unknown_keys(config)
    if not unknown:
        return
    lines = ["ERROR: The configuration has keys that IsoAnnot does not know, so the run is not started:"]
    for key, close in unknown:
        lines.append(f"  {key}" + (f" (did you mean {close}?)" if close else ""))
    # Snakemake lists a file once for each time it is loaded
    config_files = list(dict.fromkeys(str(config_file) for config_file in config_files))
    lines.append("They come from --config or from a configuration file"
                 + (f" ({', '.join(config_files)})" if config_files else "")
                 + ". The keys are explained in docs/Configuration-files.md.")
    sys.exit("\n".join(lines))
