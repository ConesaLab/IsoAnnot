# The mode of the run: it annotates the transcripts of Ensembl. Snakefile.smk reads it as db
MODE = "ensembl"

def select_fasta_proteins(wildcards): 
    return rules.get_ensembl_proteins.output.fa

def select_user_cdna(wildcards):
    return []

def select_sqanti_isoforms(wildcards):
    # SQANTI3 only runs on the isoforms of the user (mytranscripts)
    return []

def select_fasta_cdna(wildcards):
    # Spliced from the genome, not Ensembl's cdna.all.fa, which has no lncRNAs or other non-coding RNAs
    return rules.prepare_ensembl_transcripts.output.fa

def select_gtf(wildcards):
    return rules.prepare_ensembl_gtf.output

def select_reference_gtf(wildcards):
    return rules.prepare_ensembl_gtf.output

# def select_extra_files(wildcards):
#     return expand(rules.prepare_ensembl_support.output.transcripts, prefix=wildcards['prefix'])

def select_genome(wildcards):
    # The Ensembl genome, or the genome of the user (genome_fasta) in a run without Ensembl
    return user_genome() or rules.prepare_ensembl_reference.output

def select_chromosome_names(wildcards):
    # The table that translates chromosome names to those of the genome: NCBI's chr2acc and the table of the user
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
    return expand(rules.run_refsqanti.output.classification, db=wildcards['db'])

def select_sqanti_output(wildcards):
    return rules.run_refsqanti.output

def select_nmd_file(wildcards):
    return expand(rules.run_refsqanti.output.NMD, db=wildcards['db'])

def select_prot_assoc(wildcards):
    return []

def select_protein_ids(wildcards):
    return rules.reference_protein_assoc.output

include: "Snakefile.smk"
