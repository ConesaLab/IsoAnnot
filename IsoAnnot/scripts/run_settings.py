"""
What a run annotates and which databases it uses, read from its configuration.

It is imported by the Snakefiles of config/generic, so it only needs the standard library.
"""
import sys

# The addresses that make a database complete. NCBI's table of chromosome names (refseq_chr_accessions) is not
# one of the RefSeq addresses: the miRNA layer of a run without RefSeq reads it too
DATABASE_KEYS = {"ensembl": ["ensembl_reference", "ensembl_gtf", "ensembl_proteins"],
                 "refseq": ["refseq_gtf", "refseq_proteins"]}
DATABASES = tuple(DATABASE_KEYS)
ISOFORM_KEYS = ("gtf_cdna", "fasta_cdna")
# Every layer is made by default. These are the ones a run can leave out (--skip)
SKIPPABLE_LAYERS = ("go", "reactome", "interproscan", "uniprot", "nls", "utrscan", "repeatmasker", "mirna")
# The structure of the isoforms, which comes from SQANTI3 and is always written
STRUCTURAL_LAYERS = ("exons", "junctions", "nmd")


def has_isoforms(config):
    """Whether the run has isoforms of the user (--isoforms), which are then what is annotated."""
    return any(config.get(key) for key in ISOFORM_KEYS)


def missing_addresses(config, name):
    """The addresses of a database that the configuration does not have."""
    return [key for key in DATABASE_KEYS[name] if not config.get(key)]


def databases_in_config(config):
    """
    The databases whose addresses are in the configuration, Ensembl first. Stops when a database has some of its
    addresses and not the others.
    """
    found = []
    for name in DATABASES:
        missing = missing_addresses(config, name)
        if missing and len(missing) < len(DATABASE_KEYS[name]):
            given = [key for key in DATABASE_KEYS[name] if key not in missing]
            sys.exit(f"ERROR: The configuration has {', '.join(given)} but not {', '.join(missing)}. "
                     f"Give all the {name} addresses of the species, or none of them.")
        if not missing:
            found.append(name)
    return found


def asked_databases(config):
    """
    The databases named with --databases (the key databases), in the order given: a list, or the names separated
    by commas. None when the run did not name them, and an empty list for --databases none.
    """
    value = config.get("databases")
    if value is None or value == "":
        return None
    names = [str(name).strip().lower() for name in (value if isinstance(value, (list, tuple)) else str(value).split(","))]
    names = [name for name in names if name]
    if names == ["none"]:
        return []
    unknown = [name for name in names if name not in DATABASES]
    if unknown:
        hint = " none cannot be given with a database." if "none" in unknown else ""
        sys.exit(f"ERROR: --databases takes {', '.join(DATABASES)} or none, and this is not one of them: "
                 f"{', '.join(unknown)}.{hint}")
    repeated = sorted({name for name in names if names.count(name) > 1})
    if repeated:
        sys.exit(f"ERROR: --databases names a database twice: {', '.join(repeated)}.")
    return names


def run_databases(config, mode=None):
    """
    The databases of the run, the main one first. The main database is the one that is annotated (a run without
    isoforms), or the one SQANTI3 compares the isoforms of the user with.

    Without --databases, a run uses the databases the configuration of the species has: the one of the mode first
    (ensembl, refseq), then Ensembl before RefSeq.

    :param config: the configuration of the run
    :param mode: ensembl, refseq or mytranscripts
    """
    names = asked_databases(config)
    if names is None:
        names = databases_in_config(config)
        if mode in names:
            names = [mode] + [name for name in names if name != mode]
    for name in names:
        missing = missing_addresses(config, name)
        if missing:
            sys.exit(f"ERROR: The run asks for the {name} database (--databases), and the configuration of the species "
                     f"does not have its addresses: {', '.join(missing)}.")
    if mode in DATABASES and mode not in names:
        sys.exit(f"ERROR: This run annotates the transcripts of {mode}, and the configuration of the species has no "
                 f"{', '.join(DATABASE_KEYS[mode])}. Only a run with isoforms (--isoforms) runs without a database.")
    if mode in DATABASES and names[0] != mode:
        sys.exit(f"ERROR: This run annotates the transcripts of {mode}, so {mode} has to be the first database "
                 f"of --databases.")
    return names


def run_mode(config):
    """
    What the run annotates: mytranscripts (the isoforms of the user, when the run has them), or the main database
    (ensembl or refseq), whose own transcripts are annotated.
    """
    if has_isoforms(config):
        return "mytranscripts"
    names = asked_databases(config)
    if not names:
        sys.exit("ERROR: The run has no isoforms, so it annotates the transcripts of a database, and it has to say "
                 "which one: --databases ensembl, or --databases ensembl,refseq to also use the RefSeq files of the "
                 "species (the first one is annotated). To annotate your own isoforms, give them with --isoforms.")
    return names[0]


def skipped_layers(config):
    """
    The layers the run leaves out (--skip, the key skip_layers): a list, or the names separated by commas.
    Stops on a name that is not a layer, and on a layer that cannot be left out.
    """
    value = config.get("skip_layers")
    if value is None or value == "":
        return []
    names = [str(name).strip().lower() for name in (value if isinstance(value, (list, tuple)) else str(value).split(","))]
    names = list(dict.fromkeys(name for name in names if name))
    structural = [name for name in names if name in STRUCTURAL_LAYERS]
    if structural:
        sys.exit(f"ERROR: --skip cannot leave out {', '.join(structural)}: the {', '.join(STRUCTURAL_LAYERS)} layers "
                 f"describe the structure of the isoforms and are always written. The layers it can leave out are: "
                 f"{', '.join(SKIPPABLE_LAYERS)}.")
    unknown = [name for name in names if name not in SKIPPABLE_LAYERS]
    if unknown:
        sys.exit(f"ERROR: --skip takes the layers {', '.join(SKIPPABLE_LAYERS)}, and this is not one of them: "
                 f"{', '.join(unknown)}.")
    return names
