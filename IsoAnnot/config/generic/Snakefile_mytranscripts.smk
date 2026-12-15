import sys

# The mode of the run: it annotates the isoforms of the user. Snakefile.smk reads it as db
MODE = "mytranscripts"

def select_fasta_proteins(wildcards):
    return rules.clean_sqanti_proteins.output

def select_user_cdna(wildcards):
    user_gtf = config.get("gtf_cdna", None)
    user_fasta = config.get("fasta_cdna", None)
    if not user_fasta and not user_gtf:
        sys.exit("FOR 'mytranscripts' DATABASE YOU NEED TO PROVIDE YOUR ISOFORMS WITH --isoforms myisoforms.gtf (A GTF OR A FASTA), OR WITH --config fasta_cdna=myfasta.fasta OR --config gtf_cdna=mygtf.gtf")
    target = user_gtf if user_gtf else user_fasta
    try:
        import gzip
        opener = gzip.open if target.endswith(".gz") else open
        with opener(target, "rt") as f:
            first_line = ""
            for line in f:
                if line.strip():
                    first_line = line
                    break
            # Checked here, while the job graph is built, so nothing runs before the error
            if first_line.startswith("@"):
                sys.exit(f"ERROR: File '{target}' looks like a FASTQ (starts with '@'). IsoAnnot needs the transcripts as FASTA or GTF.\n Please convert it to FASTA first, for example with: seqtk seq -a {target} > transcripts.fasta")
            if user_fasta and not first_line.startswith(">"):
                sys.exit(f"ERROR: File '{target}' was provided as FASTA but doesn't start with '>'.\n FOR 'mytranscripts' DATABASE YOU NEED TO PROVIDE A CUSTOM FASTA WITH --config fasta_cdna=myfasta.fasta OR A CUSTOM GTF WITH --config gtf_cdna=mygtf.gtf")
            if user_gtf and first_line.startswith(">"):
                sys.exit(f"ERROR: File '{target}' was provided as GTF but looks like a FASTA (starts with '>').\n FOR 'mytranscripts' DATABASE YOU NEED TO PROVIDE A CUSTOM FASTA WITH --config fasta_cdna=myfasta.fasta OR A CUSTOM GTF WITH --config gtf_cdna=mygtf.gtf")
    except Exception as e:
        sys.exit(f"ERROR: Could not read file '{target}': {e}")
    return target

def select_sqanti_isoforms(wildcards):
    # A GTF goes to SQANTI3 with the chromosome names of the genome, as check_chromosome_consistency writes it.
    # A FASTA goes as the user gave it
    if config.get("gtf_cdna"):
        return rules.check_chromosome_consistency.output.gtf
    return select_user_cdna(wildcards)

def select_fasta_cdna(wildcards):
    return rules.run_sqanti.output.corrected_cdna

def select_gtf(wildcards):
    return rules.run_sqanti.output.gtf

# A long-read run uses the databases of --databases (has_database): both, one or none. The user's custom
# annotation (custom_annotation) is one more reference, and the only one without them.
def reference_gtf_parts(wildcards):
    # The annotations SQANTI3 compares the isoforms with: the main database, which is the first one of
    # --databases, and the gene models of the custom annotation
    parts = []
    if main_database == "ensembl":
        parts.extend(rules.prepare_ensembl_gtf.output)
    elif main_database == "refseq":
        parts.extend(rules.prepare_refseq_gtf.output)
    if config.get("custom_annotation"):
        parts.append(rules.prepare_custom_annotation.output.gtf)
    return parts

def select_reference_gtf(wildcards):
    custom = config.get("custom_annotation")
    if main_database == "ensembl" and not custom:
        return rules.prepare_ensembl_gtf.output
    if main_database is None:
        if not custom:
            sys.exit("ERROR: The run uses no database (the configuration has no Ensembl or RefSeq addresses, or the run "
                     "asked for --databases none), so it needs your annotation of the species as the reference: "
                     "--annotation annotation.gff3 (a GFF3 or a GTF), or --config custom_annotation=/abs/annotation.gff3")
        return rules.prepare_custom_annotation.output.gtf
    # Two annotations in one GTF, or the RefSeq GTF with the chromosome names of the genome
    return rules.merge_reference_gtfs.output

def select_genome(wildcards):
    # The Ensembl genome, or the genome of the user (genome_fasta) in a run without Ensembl
    return user_genome() or rules.prepare_ensembl_reference.output

def select_chromosome_names(wildcards):
    # The table that translates chromosome names to those of the genome: NCBI's chr2acc, the table of the user
    # and, with the genome of the user, the names of the genome. Without them the names are used as they come.
    return chromosome_names_table()

def select_gtf_chromosome_names(wildcards):
    # The same table, only when the chromosomes of select_gtf are not named as in the genome
    return []

# The next three answer with one entry per reference database, so a run can later have one, both or more.
# A database that is left out gives the rule an empty input.
def select_reference_proteins(wildcards):
    return _of_the_databases({"ensembl": rules.get_ensembl_proteins.output.fa,
                              "refseq": rules.prepare_refseq_proteins.output})

def select_reference_protein_gtfs(wildcards):
    # The annotations that place the reference proteins on the genome
    return _of_the_databases({"ensembl": rules.prepare_ensembl_gtf.output,
                              "refseq": rules.prepare_refseq_gtf.output})

def select_downloaded_gtfs(wildcards):
    # The annotations as downloaded: they give the form of the protein IDs of each database
    return _of_the_databases({"ensembl": rules.get_ensembl_gtf.output,
                              "refseq": rules.get_refseq_gtf.output})

def select_sqanti_classification(wildcards):
    return rules.run_sqanti.output.classification

def select_sqanti_output(wildcards):
    return rules.run_sqanti.output

def select_nmd_file(wildcards):
    return rules.transcript_to_reference.output.nmd

def select_prot_assoc(wildcards):
    return rules.transcript_to_reference.output.protein_assoc

def select_protein_ids(wildcards):
    return rules.transcript_to_reference.output.protein_assoc

include: "Snakefile.smk"
