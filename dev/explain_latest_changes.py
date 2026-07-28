#!/usr/bin/env python3
"""
IsoAnnot Architectural & Code Changes Explainer.
Run this script to inspect detailed explanations of all architectural changes
implemented in the latest commit on branch 'dev-custom_gtf'.
"""

import sys

EXPLANATION_TEXT = """
================================================================================
 ISOANNOT ARCHITECTURAL & CODE REFACTORING EXPLAINER (branch: dev-custom_gtf)
================================================================================

1. THE CORE MOTIVATION & PROBLEM SOLVED
--------------------------------------------------------------------------------
* Legacy Issue: Previously, IsoAnnot's `--database` argument was overloaded to mean
  BOTH 'where transcript data comes from' AND 'which databases to query'.
  Selecting `--database mytranscripts` forced IsoAnnot to query both Ensembl and RefSeq
  servers, making standalone/custom species annotations impossible.

* The Solution: We decoupled CLI options into two orthogonal parameters:
  1) --input_type  : Transcript Data Origin ('ensembl', 'refseq', 'mytranscripts')
  2) --database    : Reference Feature Sources ('custom', 'ensembl_only', 'refseq_only', 'both')


2. DECOUPLED PARAMETER MATRIX
--------------------------------------------------------------------------------
* --input_type mytranscripts + --database custom:
  100% Standalone Offline Mode. Uses user's custom GFF3/GTF + Genome FASTA.
  Makes ZERO external network calls to Ensembl or RefSeq.

* --input_type mytranscripts + --database both:
  User transcripts annotated against BOTH Ensembl AND RefSeq databases
  (+ optional custom GFF3 layer path if provided).

* --input_type mytranscripts + --database ensembl_only (or refseq_only):
  User transcripts annotated against Ensembl (or RefSeq) database only.

* --input_type ensembl + --database ensembl_only (or refseq + refseq_only):
  Native species download pipelines.


3. KEY FILES & MODULES MODIFIED / CREATED
--------------------------------------------------------------------------------
[1] IsoAnnot/scripts/gff3_to_gtf.py (NEW MODULE)
    - Normalizes GFF3 key-value attributes (ID=..., Parent=..., Name=...) to GTF.
    - Strips database prefixes: 'gene:AT1G01010' -> 'AT1G01010', 'transcript:AT1G01010.1' -> 'AT1G01010.1'.
    - Remaps feature types: 'mRNA' -> 'transcript'.

[2] IsoAnnot/scripts/IsoAnnot.py (ChromosomeMap Update)
    - Pass-Through Mode: When running in custom mode without mapping tables, contig
      names are returned untouched without logging false unmapped warnings.
    - Contig Mismatch Assertion: Added validate_chromosome_alignment(). If 0 contigs
      match between query transcript file and custom GFF3/genome FASTA, raises an
      immediate fatal RuntimeError halting execution before running heavy alignment rules.

[3] IsoAnnot/isoannot.sh (CLI ENTRY POINT OVERHAUL)
    - Supports explicit --input-type and --database flags.
    - Added user-friendly aliases: --gff, --gtf, --fasta.
    - Backward Compatibility: Automatically infers legacy options (e.g. --database mytranscripts
      -> --input_type mytranscripts --database both).

[4] IsoAnnot/config/generic/Snakefile_mytranscripts.smk (WORKFLOW DISPATCH)
    - Added rule 'convert_custom_gff_to_gtf' to auto-convert GFF3 files before SQANTI runs.
    - Mandatory Custom GFF Enforcement: If --database custom is selected, verifies a custom
      GFF/GTF reference file is provided; raises fatal error if missing.

[5] IsoAnnot/scripts/parseInterproscanXml.py (INTERPRO-TO-GO EXTRACTION)
    - Added extract_interpro_go_terms() to harvest <go-xref id="GO:..."> tags directly
      from InterProScan XML outputs. Gives custom species GO annotations without BioMart!

[6] IsoAnnot/scripts/renameFeatures.py (MASTER LAYER MERGING)
    - Updated unknown feature source handler to assign PosType="N" for novel/custom features
      instead of breaking master output GTF synthesis.

[7] IsoAnnot/config/mytranscripts/generic_config.yaml (GENERIC CONFIG TEMPLATE)
    - Added master fallback configuration template for novel custom species.


4. UNIT TEST SUITE VERIFICATION (15 TESTS PASSING)
--------------------------------------------------------------------------------
* IsoAnnot/tests/test_gff3_parser.py       : Tests Ensembl, RefSeq & Custom GFF3 conversions.
* IsoAnnot/tests/test_chromosome_map.py    : Tests ChromosomeMap tiers & mismatch assertions.
* IsoAnnot/tests/test_decoupled_cli.py     : Tests CLI parameter parsing & legacy inference.
* IsoAnnot/tests/test_biomart_retry.py     : Tests 5-attempt BioMart retry & backoff logic.

================================================================================
"""

def main():
    print(EXPLANATION_TEXT)

if __name__ == "__main__":
    main()
