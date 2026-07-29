import sys
import os

user_gff = config.get("gff_cdna", None)
user_gtf = config.get("gtf_cdna", None)
user_fasta = config.get("fasta_cdna", None)
database_mode = str(config.get("database", "custom")).lower()

# Enforce mandatory GFF/GTF reference annotation in custom database mode
if database_mode == "custom" and not user_gff and not user_gtf:
    sys.exit(
        "FATAL CONFIGURATION ERROR: In '--database custom' mode, a custom reference annotation "
        "file is MANDATORY. Please provide --gff <my_annotation.gff3> or --gtf <my_annotation.gtf>."
    )

def select_user_cdna(wildcards):
    target = user_gff or user_gtf or user_fasta
    if not target:
        sys.exit("FOR 'mytranscripts' DATABASE YOU NEED TO PROVIDE A CUSTOM GFF (--gff), GTF (--gtf), OR FASTA (--fasta)")
    
    # If GFF3 file was supplied, return the converted GTF output
    if user_gff or (target and (target.endswith(".gff") or target.endswith(".gff3"))):
        return rules.convert_custom_gff_to_gtf.output.gtf
        
    return target


rule convert_custom_gff_to_gtf:
    input:
        gff = lambda wildcards: user_gff or user_gtf or ""
    output:
        gtf = os.path.join(path_output, "data", prefix, "config", "custom_converted.gtf")
    log:
        os.path.join(path_output, "logs", prefix, "convert_custom_gff_to_gtf.log")
    shell:
        "python3 scripts/gff3_to_gtf.py --input_gff {input.gff} --output_gtf {output.gtf} &> {log}"


def select_fasta_proteins(wildcards):
    return rules.clean_sqanti_proteins.output

def select_fasta_cdna(wildcards):
    return rules.run_sqanti.output.corrected_cdna

def select_gtf(wildcards):
    return rules.run_sqanti.output.gtf

def select_reference_gtf(wildcards):
    if database_mode == "custom" or user_gff:
        return rules.convert_custom_gff_to_gtf.output.gtf
    elif database_mode == "refseq_only":
        return rules.prepare_refseq_gtf.output
    # Ensembl is the PRIMARY reference GTF for both 'ensembl_only' and 'both' modes
    return rules.prepare_ensembl_gtf.output

def select_reference_fasta(wildcards):
    user_fasta = config.get("fasta_ref", None) or config.get("fasta_cdna", None)
    if database_mode == "custom" or user_fasta:
        return user_fasta
    elif database_mode == "refseq_only":
        return rules.prepare_refseq_reference.output
    # Ensembl is the PRIMARY reference FASTA for both 'ensembl_only' and 'both' modes
    return rules.prepare_ensembl_reference.output

def select_sqanti_classification(wildcards):
    return rules.run_sqanti.output.classification

def select_sqanti_output(wildcards):
    return rules.run_sqanti.output

def select_nmd_file(wildcards):
    return rules.transcript_to_reference.output.nmd

def select_prot_assoc(wildcards):
    return rules.transcript_to_reference.output.protein_assoc

include: "Snakefile.smk"
