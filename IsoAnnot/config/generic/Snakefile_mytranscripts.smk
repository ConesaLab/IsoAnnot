import sys

def select_fasta_proteins(wildcards):
    return rules.clean_sqanti_proteins.output

def select_user_cdna(wildcards):
    user_gtf = config.get("gtf_cdna", None)
    user_fasta = config.get("fasta_cdna", None)
    if not user_fasta and not user_gtf:
        sys.exit("FOR 'mytranscripts' DATABASE YOU NEED TO PROVIDE A CUSTOM FASTA WITH --config fasta_cdna=myfasta.fasta OR A CUSTOM GTF WITH --config gtf_cdna=mygtf.gtf")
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

def select_fasta_cdna(wildcards):
    return rules.run_sqanti.output.corrected_cdna

def select_gtf(wildcards):
    return rules.run_sqanti.output.gtf

def select_reference_gtf(wildcards):
    return rules.prepare_ensembl_gtf.output

def select_genome(wildcards):
    # Always the Ensembl genome today, also in refseq mode
    return rules.prepare_ensembl_reference.output

def select_chromosome_names(wildcards):
    # The table that translates chromosome names to those of the genome: NCBI's chr2acc today.
    # A source whose names already match the genome will return [].
    return rules.get_refseq_acc.output

def select_gtf_chromosome_names(wildcards):
    # The same table, only when the chromosomes of select_gtf are not named as in the genome
    return []

# The next three answer with one entry per reference database, so a run can later have one, both or more.
# A database that is left out gives the rule an empty input.
def select_reference_proteins(wildcards):
    return {"ensembl": rules.get_ensembl_proteins.output.fa,
            "refseq": rules.prepare_refseq_proteins.output}

def select_reference_protein_gtfs(wildcards):
    # The annotations that place the reference proteins on the genome
    return {"ensembl": rules.prepare_ensembl_gtf.output,
            "refseq": rules.prepare_refseq_gtf.output if config.get("refseq_gtf") else []}

def select_downloaded_gtfs(wildcards):
    # The annotations as downloaded: they give the form of the protein IDs of each database
    return {"ensembl": rules.get_ensembl_gtf.output,
            "refseq": rules.get_refseq_gtf.output}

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
