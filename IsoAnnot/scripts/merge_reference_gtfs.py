#!/usr/bin/env python3
"""
Joins the annotations that are the reference of SQANTI3 in mytranscripts mode into one GTF: the GTF of a
database (Ensembl or RefSeq) and the gene models of the user's custom annotation. The chromosomes are
written with the names of the genome.
"""

import argparse, logging, os, re, sys
from IsoAnnot import openfile, argparse_nullable, read_chr_ref_acc

TRANSCRIPT_ID_REGEX = re.compile(r'transcript_id "([^"]+)"')


def merge_gtfs(gtf_files, chrom_map, output_filename):
    """
    Writes the lines of the GTFs one file after the other. A transcript ID that is in two files would be
    one transcript with the exons of both for SQANTI3, so it stops the run.

    :return: number of transcripts of each file
    """
    seen, n_transcripts, clashes = {}, [], {}
    with open(f"{output_filename}.tmp", "w") as output_file:
        for gtf_file in gtf_files:
            file_transcripts = set()
            with openfile(gtf_file, "rt") as read_handler:
                for line in read_handler:
                    if line.startswith("#") or not line.strip():
                        continue
                    chrom, rest = line.split("\t", 1)
                    match = TRANSCRIPT_ID_REGEX.search(rest)
                    if match:
                        file_transcripts.add(match.group(1))
                    output_file.write(f"{chrom_map.get(chrom, chrom) if chrom_map else chrom}\t{rest}")
            for transcript_id in file_transcripts:
                if transcript_id in seen:
                    clashes[transcript_id] = seen[transcript_id]
                seen[transcript_id] = gtf_file
            n_transcripts.append(len(file_transcripts))

    if clashes:
        os.remove(f"{output_filename}.tmp")
        examples = ", ".join(sorted(clashes)[:5])
        raise ValueError(f"{len(clashes)} transcript IDs are in more than one of the reference annotations "
                         f"({', '.join(gtf_files)}), for example {examples}. A transcript of the custom annotation "
                         f"needs an ID that the database does not use: rename it, or leave out of the custom "
                         f"annotation the transcripts that the database already has.")
    os.replace(f"{output_filename}.tmp", output_filename)
    return n_transcripts


def main():
    parser = argparse.ArgumentParser(description="Join the reference annotations of a mytranscripts run into one GTF")
    parser.add_argument("--gtfs", required=True, nargs="+", help="GTFs to join")
    parser.add_argument("--chr_ref", required=False, nargs="?", const=None, type=argparse_nullable,
                        help="Table of Ensembl and RefSeq chromosome names (chr2acc). With it, the chromosomes are "
                             "written with their Ensembl names, which are the ones of the genome")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    try:
        chrom_map = read_chr_ref_acc(args.chr_ref, target_db="ensembl")
        n_transcripts = merge_gtfs(args.gtfs, chrom_map, args.output)
        for gtf_file, count in zip(args.gtfs, n_transcripts):
            logging.info(f"{count} transcripts from {gtf_file}")
    except Exception as ex:
        logging.error(str(ex))
        sys.exit(os.EX_SOFTWARE)

    sys.exit(os.EX_OK)


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
