#!/usr/bin/env python3
"""
Author: Raúl López

Script to verify chromosome naming consistency between a query transcriptome (GTF),
a reference GTF, and a reference FASTA file.

The chromosomes of the query GTF are written with the names of the genome (chr1 -> 1, chrM -> MT,
NC_000001.11 -> 1), and the transcripts on sequences that the genome does not have (spike-ins, scaffolds
of another build) are left out and listed, so SQANTI3 and the layers get isoforms they can place.
"""

import os
import re
import sys
import argparse
import gzip
from IsoAnnot import argparse_nullable, read_chr_ref_acc

TRANSCRIPT_ID_REGEX = re.compile(r'transcript_id "([^"]+)"')

def open_file(path):
    """
    Opens a file handles both gzipped and plain text files.

    Args:
        path (str): Path to the input file.

    Returns:
        file_object: A file handle in text read mode.
    """
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "r")

def is_fasta(path):
    """
    A FASTA starts with '>'. Checked on the content, as select_user_cdna does: names like .fna or .fas
    were read as a GTF and stopped the run with a chromosome naming error.
    """
    with open_file(path) as f:
        for line in f:
            if line.strip():
                return line.startswith(">")
    return False

def get_ids_gtf(path):
    """
    Extracts unique chromosome IDs from the first column of a GTF file.

    Args:
        path (str): Path to the GTF file.

    Returns:
        set: A set containing all unique chromosome/scaffold names.
    """
    ids = set()
    with open_file(path) as f:
        for line in f:
            # Skip comments and empty lines
            if line.startswith("#") or not line.strip(): 
                continue
            # Chromosome ID is always the first column
            ids.add(line.split("\t")[0])
    return ids

def get_ids_fasta(path):
    """
    Extracts unique sequence IDs from a FASTA file header.

    Args:
        path (str): Path to the FASTA file.

    Returns:
        set: A set containing all sequence names (stripped of '>' and descriptions).
    """
    ids = set()
    with open_file(path) as f:
        for line in f:
            if line.startswith(">"):
                # Extract only the ID before the first whitespace
                ids.add(line[1:].split()[0])
    return ids

def write_with_genome_names(user_gtf, chrom_map, output_gtf, output_left_out):
    """
    Writes the query GTF with the chromosome names of the genome. The lines on a sequence that the genome
    does not have are not written, and their transcripts are listed in output_left_out.

    :param chrom_map: ChromosomeMap whose target names are those of the genome FASTA
    :return: the chromosomes written (names of the genome), the number of transcripts written and
             {transcript left out: its sequence}
    """
    names, kept, left_out = {}, set(), {}
    with open_file(user_gtf) as read_handler, open(f"{output_gtf}.tmp", "w") as output_file:
        for line in read_handler:
            if line.startswith("#") or "\t" not in line:
                output_file.write(line)
                continue
            chrom, rest = line.split("\t", 1)
            if chrom not in names:
                # A name of the genome is kept as it is; __contains__ counts the lookup, __getitem__ does not
                in_genome = chrom in chrom_map.target_names
                names[chrom] = chrom if in_genome else chrom_map[chrom] if chrom in chrom_map else None
            match = TRANSCRIPT_ID_REGEX.search(rest)
            if names[chrom] is None:
                if match:
                    left_out[match.group(1)] = chrom
                continue
            if match:
                kept.add(match.group(1))
            output_file.write(f"{names[chrom]}\t{rest}")

    with open(f"{output_left_out}.tmp", "w") as output_file:
        output_file.write("transcript_id\tsequence\n")
        for transcript_id, chrom in left_out.items():
            output_file.write(f"{transcript_id}\t{chrom}\n")
    os.replace(f"{output_left_out}.tmp", output_left_out)
    os.replace(f"{output_gtf}.tmp", output_gtf)
    return {name for name in names.values() if name is not None}, len(kept), left_out


def main():
    """
    Main logic to compare chromosome ID sets and report inconsistencies or warnings.
    """
    try:
        parser = argparse.ArgumentParser(description='Chromosome Consistency Checker')
        parser.add_argument("--user_input", required=True, help="Query transcriptome (GTF or FASTA)")
        parser.add_argument("--ref_gtf", required=True, help="Reference GTF file")
        parser.add_argument("--ref_fasta", required=True, help="Reference FASTA genome")
        parser.add_argument("--chr_ref", required=False, nargs="?", const=None, type=argparse_nullable,
                            help="Table of Ensembl and RefSeq chromosome names (chr2acc)")
        parser.add_argument("--output_gtf", required=False,
                            help="Query GTF with the chromosome names of the genome, without the transcripts on "
                                 "sequences the genome does not have. Without it the names are compared as they are.")
        parser.add_argument("--output_left_out", required=False, help="Table of the transcripts left out of --output_gtf")
        args = parser.parse_args()

        # Step 1: Handle input type. If user input is FASTA, bypass consistency check 
        # as coordinates are not relevant for naming match in the same way as GTF.
        if is_fasta(args.user_input):
            sys.exit(0)
        else:
            user_ids = get_ids_gtf(args.user_input)

        # Step 2: Load reference IDs
        ref_gtf_ids = get_ids_gtf(args.ref_gtf)
        ref_fasta_ids = get_ids_fasta(args.ref_fasta)

        # Step 3: Write the query with the names of the genome, without the transcripts it cannot hold
        if args.output_gtf:
            # The genome of a run with a database has Ensembl names
            chrom_map = read_chr_ref_acc(args.chr_ref, target_db="ensembl", target_names=ref_fasta_ids)
            chrom_map.add_target_names()
            user_ids, n_kept, left_out = write_with_genome_names(args.user_input, chrom_map, args.output_gtf, args.output_left_out)
            # Same limit as ChromosomeMap.check_unmapped: with most of the isoforms gone, the names of the query and
            # of the genome do not match, and the output would be nearly empty
            if len(left_out) > (n_kept + len(left_out)) / 2:
                os.remove(args.output_gtf)
                os.remove(args.output_left_out)
                sequences = sorted(set(left_out.values()))
                sys.stderr.write("CHROMOSOME CONSISTENCY ERROR: ")
                sys.stderr.write(f"{len(left_out)} of the {n_kept + len(left_out)} transcripts of {args.user_input} are on "
                                 f"sequences that are not in the genome {args.ref_fasta}: {', '.join(sequences[:5])} ... "
                                 f"The genome has: {', '.join(sorted(ref_fasta_ids)[:5])} ...\n")
                sys.stderr.write("ADVICE: The isoforms have to be built on the genome of the run. Other names of the same "
                                 "chromosomes (chr1, NC_000001.11) are translated, but these are not known.\n")
                sys.exit(1)
            if left_out:
                sys.stderr.write(f"[!] WARNING: {len(left_out)} of the {n_kept + len(left_out)} transcripts of {args.user_input} "
                                 f"were left out, because they are on {len(set(left_out.values()))} sequences that the genome "
                                 f"does not have (spike-ins, scaffolds). They are listed in {args.output_left_out}\n")

        # All chromosomes in the user GTF MUST exist in the Reference FASTA
        missing_fasta = user_ids - ref_fasta_ids

        if missing_fasta:
            example_user = sorted(list(missing_fasta))
            example_ref = sorted(list(ref_fasta_ids))
            sys.stderr.write("CHROMOSOME CONSISTENCY ERROR: ")
            sys.stderr.write(f"[-] Transcriptome IDs: {example_user[:5]} ... NOT found in Reference FASTA: {example_ref[:5]} ...\n")
            sys.stderr.write("ADVICE: Ensure Transcriptome file and FASTA reference use the same convention (e.g., '1' vs 'chr1').\n")
            sys.exit(1)

        # Step 4: Verify GTF consistency (Annotation overlap)
        matches_gtf = user_ids & ref_gtf_ids
        missing_gtf = user_ids - ref_gtf_ids
        match_percentage = (len(matches_gtf) / len(user_ids)) * 100 if user_ids else 0

        # Fatal error if no chromosomes match the reference GTF
        if match_percentage == 0:
            example_missing = sorted(list(missing_gtf))
            example_ref_gtf = sorted(list(ref_gtf_ids))
            sys.stderr.write("CHROMOSOME CONSISTENCY ERROR: ")
            sys.stderr.write(f"Your IDs do not match the reference GTF.\n")
            sys.stderr.write(f"[-] Transcriptome IDs: {example_missing[:5]} NOT found in GTF: {example_ref_gtf[:5]}\n")
            sys.exit(1)

        # Warning if match is partial (typical when using primary assemblies with many scaffolds)
        elif match_percentage < 99:
            example_missing = sorted(list(missing_gtf))
            sys.stderr.write(f"\n[!] WARNING: Only {match_percentage:.2f}% of your transcriptome IDs are in the reference GTF.\n")
            sys.stderr.write(f"    Transcripts on unannotated scaffolds will be labeled as 'Novel' by SQANTI3.\n")
            sys.stderr.write(f"    Example of unannotated ID: {example_missing[0]}\n\n")
        
        sys.exit(0)

    except Exception as e:
        sys.stderr.write(f"FATAL ERROR: {str(e)}\n")
        sys.exit(1)

if __name__ == "__main__":
    main()
