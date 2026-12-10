#!/usr/bin/env python3
"""
Writes the gene models of the user's custom annotation (config key custom_annotation: a GFF3 or a GTF) as a
GTF that SQANTI3 and the rest of IsoAnnot can read, and the proteins of the transcripts that have a CDS.

The custom annotation is one more reference, next to Ensembl and RefSeq. Its other lines are the user's
features, which layer_custom_features.py reads.
"""

import argparse, logging, os, re, sys
from collections import Counter
from Bio.Seq import Seq
from IsoAnnot import (openfile, argparse_nullable, read_chr_ref_acc, parse_annotation_attributes, clean_gff3_id,
                      annotation_files, normalize_id, GENE_MODEL_PART_TYPES)
from transcripts_from_genome import read_genome, COMPLEMENT, LINE_WIDTH

UTR_TYPES = {"utr", "five_prime_utr", "three_prime_utr", "5utr", "3utr"}
TRANSCRIPT_ID_REGEX = re.compile(r'transcript_id "([^"]+)"')


def read_transcripts(annotation_filenames, wanted=None):
    """
    Transcripts of a GFF3 or a GTF, from its exon, CDS and UTR lines. In a GFF3 the transcript of a line
    is its Parent and the gene is the Parent of the transcript; in a GTF they are transcript_id and gene_id.
    The IDs lose the prefix of an Ensembl GFF3 (transcript:, gene:).

    Several files are read as one. A transcript with lines in two files stops the run: it would be one
    transcript with the exons of both.

    :param wanted: transcript IDs without version. With it, only those transcripts of a GTF are read: the
                   GTF of a database has millions of lines, and its other lines are not parsed
    :return: {transcript ID: {"chrom", "strand", "source", "gene", "gene_name", "protein", "version",
              "exons": [(start, end)], "cds": [(start, end, phase)], "utr": [(start, end)],
              "start_codon": it has a start_codon line}}, in the order of the files
    """
    transcripts, parents, names, files, with_start_codon = {}, {}, {}, {}, set()
    for annotation_filename in annotation_files(annotation_filenames):
        with openfile(annotation_filename, "rt") as read_handler:
            for line in read_handler:
                if line.startswith("##FASTA"):
                    break
                if wanted is not None:
                    match = TRANSCRIPT_ID_REGEX.search(line)
                    if not match or normalize_id(match.group(1)) not in wanted:
                        continue
                fields = line.rstrip("\r\n").split("\t")
                if line.startswith("#") or len(fields) != 9:
                    continue
                feature_type = fields[2].strip().lower()
                attributes, is_gtf = parse_annotation_attributes(fields[8])

                if feature_type not in GENE_MODEL_PART_TYPES:
                    # A gene or a transcript of a GFF3: kept for the gene and the name of its transcripts
                    if not is_gtf and "ID" in attributes:
                        parents[attributes["ID"]] = attributes.get("Parent", "").split(",")[0].strip()
                        names[attributes["ID"]] = attributes.get("Name")
                    continue
                if feature_type not in ("exon", "cds", "start_codon") and feature_type not in UTR_TYPES:
                    continue

                if is_gtf:
                    line_transcripts = [attributes["transcript_id"]] if attributes.get("transcript_id") else []
                else:
                    line_transcripts = [parent.strip() for parent in attributes.get("Parent", "").split(",") if parent.strip()]
                if feature_type == "start_codon":
                    with_start_codon.update(line_transcripts)
                    continue
                for transcript_id in line_transcripts:
                    transcript = transcripts.setdefault(transcript_id, {
                        "chrom": fields[0], "strand": fields[6], "source": fields[1], "gene": attributes.get("gene_id"),
                        "gene_name": attributes.get("gene_name"), "protein": None,
                        "version": attributes.get("transcript_version"), "exons": [], "cds": [], "utr": []})
                    files.setdefault(clean_gff3_id(transcript_id), set()).add(annotation_filename)
                    block = (int(fields[3]), int(fields[4]))
                    if feature_type == "exon":
                        transcript["exons"].append(block)
                    elif feature_type == "cds":
                        transcript["cds"].append(block + (fields[7],))
                        transcript["protein"] = transcript["protein"] or attributes.get("protein_id")
                    else:
                        transcript["utr"].append(block)

    clashes = sorted(transcript_id for transcript_id, in_files in files.items() if len(in_files) > 1)
    if clashes:
        raise ValueError(f"{len(clashes)} transcript IDs are in more than one file of the custom annotation, for example "
                         f"{', '.join(clashes[:5])} (in {' and '.join(sorted(files[clashes[0]]))}). A transcript has to be "
                         f"in one file only: remove it from the other files, or rename it when they are different transcripts.")

    cleaned = {}
    for transcript_id, transcript in transcripts.items():
        if transcript["gene"] is None:
            # GFF3: the parent of the transcript, or the transcript itself when it has no gene line
            gene_id = parents.get(transcript_id) or transcript_id
            transcript["gene"] = clean_gff3_id(gene_id)
            transcript["gene_name"] = names.get(gene_id)
        if not transcript["exons"]:
            transcript["exons"] = merge_blocks([block[:2] for block in transcript["cds"]] + transcript["utr"])
            transcript["exons_from_cds"] = True
        transcript["exons"].sort()
        transcript["cds"].sort()
        transcript["start_codon"] = transcript_id in with_start_codon
        cleaned[clean_gff3_id(transcript_id)] = transcript
    return cleaned


def merge_blocks(blocks):
    """Exons of a transcript that only has CDS and UTR lines: its blocks, joined when they touch."""
    merged = []
    for start, end in sorted(blocks):
        if merged and start <= merged[-1][1] + 1:
            merged[-1] = (merged[-1][0], max(end, merged[-1][1]))
        else:
            merged.append((start, end))
    return merged


def genome_names(transcripts, genome_chromosomes, chrom_map):
    """
    Gives each transcript the name its chromosome has in the genome FASTA, through the chromosome table
    when the name is not in the genome as it is (chr22 or NC_000022.11 for 22).

    :return: the transcripts on a chromosome of the genome with a strand, and the number left out for
             each of the two reasons
    """
    kept, n_left_out = {}, Counter()
    for transcript_id, transcript in transcripts.items():
        chrom = transcript["chrom"]
        if chrom not in genome_chromosomes and chrom_map:
            chrom = chrom_map.get(chrom, chrom)
        if chrom not in genome_chromosomes:
            n_left_out[f"chromosome {transcript['chrom']}"] += 1
        elif transcript["strand"] not in ("+", "-"):
            n_left_out["strand"] += 1
        else:
            kept[transcript_id] = dict(transcript, chrom=chrom)
    return kept, n_left_out


def write_gtf(transcripts, output_filename):
    """Exon and CDS lines of every transcript, with gene_id and transcript_id. The CDS lines carry the protein ID."""
    with open(f"{output_filename}.tmp", "w") as output_file:
        for transcript_id, transcript in transcripts.items():
            attributes = f'gene_id "{transcript["gene"]}"; transcript_id "{transcript_id}";'
            if transcript["gene_name"]:
                attributes += f' gene_name "{transcript["gene_name"]}";'
            start = "\t".join([transcript["chrom"], transcript["source"]])
            for exon_start, exon_end in transcript["exons"]:
                output_file.write(f"{start}\texon\t{exon_start}\t{exon_end}\t.\t{transcript['strand']}\t.\t{attributes}\n")
            for cds_start, cds_end, phase in transcript["cds"]:
                output_file.write(f"{start}\tCDS\t{cds_start}\t{cds_end}\t.\t{transcript['strand']}\t{phase}\t{attributes} "
                                  f'protein_id "{transcript["protein"] or transcript_id}";\n')
    os.replace(f"{output_filename}.tmp", output_filename)


def has_complete_start(transcript):
    """
    Whether the CDS is known to begin at the start codon of the protein: the annotation has a start_codon
    line for the transcript (GTF), or the transcript goes on upstream of the CDS (it has a 5' UTR). A CDS
    that begins at the first base of its transcript can be the rest of a longer one (cds_start_NF in
    Ensembl), and an Ensembl GFF3 has nothing else that says so. On chr22 of Ensembl 115, 9 of the 10
    such CDS that start with another codon than ATG are published with M.
    """
    if transcript["start_codon"]:
        return True
    if transcript["strand"] == "-":
        return transcript["exons"][-1][1] > transcript["cds"][-1][1]
    return transcript["exons"][0][0] < transcript["cds"][0][0]


def translate_cds(transcript, chrom_seq):
    """
    Protein of a transcript, translated from its CDS on the genome with the standard code. The CDS can
    include the stop codon (GFF3) or not (GTF). None when the protein has a stop codon inside.
    The first residue is written as the databases publish it, so the protein has their sequence:
    M for a start codon other than ATG, and X for a CDS that starts inside a codon.
    """
    cds = "".join(chrom_seq[start - 1:end] for start, end, phase in transcript["cds"])
    first_block = transcript["cds"][0]
    if transcript["strand"] == "-":
        cds = cds.translate(COMPLEMENT)[::-1]
        first_block = transcript["cds"][-1]
    # A CDS that starts inside a codon says so in the phase of its first block
    starts_inside_codon = first_block[2] in ("1", "2")
    if starts_inside_codon:
        cds = cds[int(first_block[2]):]
    protein = str(Seq(cds[:len(cds) - len(cds) % 3]).translate())
    if starts_inside_codon:
        # Ensembl and UniProt write the residue of the incomplete codon as X
        protein = "X" + protein
    elif protein and has_complete_start(transcript):
        # The cell reads a start codon other than ATG (CTG, GTG...) as methionine
        protein = "M" + protein[1:]
    protein = protein.rstrip("*")
    return None if "*" in protein or not protein.strip("X") else protein


def write_proteins(transcripts, genome_filename, output_filename):
    """
    :return: number of proteins written and number of transcripts whose CDS has a stop codon inside
    """
    coding = {}
    for transcript_id, transcript in transcripts.items():
        if transcript["cds"]:
            coding.setdefault(transcript["chrom"], []).append((transcript["protein"] or transcript_id, transcript))
    written, n_broken = set(), 0
    with open(f"{output_filename}.tmp", "w") as output_file:
        for chrom, chrom_seq in read_genome(genome_filename):
            for protein_id, transcript in coding.get(chrom, []):
                protein = translate_cds(transcript, chrom_seq)
                if protein is None:
                    n_broken += 1
                elif protein_id not in written:
                    written.add(protein_id)
                    output_file.write(f">{protein_id}\n")
                    for i in range(0, len(protein), LINE_WIDTH):
                        output_file.write(f"{protein[i:i + LINE_WIDTH]}\n")
    os.replace(f"{output_filename}.tmp", output_filename)
    return len(written), n_broken


def read_genome_names(genome_filename):
    """Names of the sequences of the genome FASTA."""
    names = set()
    with openfile(genome_filename, "rt") as read_handler:
        for line in read_handler:
            if line.startswith(">"):
                names.add(line[1:].split()[0])
    return names


def main():
    parser = argparse.ArgumentParser(description="Gene models and proteins of the user's custom annotation")
    parser.add_argument("--custom_annotation", required=True, nargs="+",
                        help="GFF3 or GTF with gene models, one file or several. Their other lines are not read.")
    parser.add_argument("--genome_fasta", required=True, help="Genome FASTA of the run")
    parser.add_argument("--chr_ref", required=False, nargs="?", const=None, type=argparse_nullable,
                        help="Table of Ensembl and RefSeq chromosome names (chr2acc)")
    parser.add_argument("--require_gene_models", action="store_true",
                        help="Stop when the file has no gene model: the run has no other reference annotation")
    parser.add_argument("--output_gtf", required=True, help="GTF with the exon and CDS lines of the gene models")
    parser.add_argument("--output_proteins", required=True, help="FASTA with the proteins of the transcripts with a CDS")
    args = parser.parse_args()

    annotation_names = ", ".join(args.custom_annotation)

    try:
        transcripts = read_transcripts(args.custom_annotation)
        genome_chromosomes = read_genome_names(args.genome_fasta)
        # The genome of a run with a database has Ensembl names
        chrom_map = read_chr_ref_acc(args.chr_ref, target_db="ensembl")
        kept, n_left_out = genome_names(transcripts, genome_chromosomes, chrom_map)

        n_other_chromosome = sum(count for reason, count in n_left_out.items() if reason != "strand")
        if n_other_chromosome > len(transcripts) / 2:
            names = sorted(reason.split(" ", 1)[1] for reason in n_left_out if reason != "strand")
            raise ValueError(f"{n_other_chromosome} of the {len(transcripts)} transcripts of {annotation_names} are on "
                             f"chromosomes that are not in the genome {args.genome_fasta} ({', '.join(names[:10])}). "
                             f"If the annotation names the chromosomes of the genome in its own way, give a table with the "
                             f"names of the genome and the other names of each chromosome: --chromosome_names table.tsv")
        if args.require_gene_models and not kept:
            raise ValueError(f"{annotation_names} has no gene models (exon or CDS lines with their transcript). A run "
                             f"without Ensembl and RefSeq needs them as the reference annotation.")

        write_gtf(kept, args.output_gtf)
        n_proteins, n_broken = write_proteins(kept, args.genome_fasta, args.output_proteins)

        n_from_cds = sum(1 for transcript in kept.values() if transcript.get("exons_from_cds"))
        logging.info(f"{len(kept)} transcripts of {len({transcript['gene'] for transcript in kept.values()})} genes written "
                     f"to {args.output_gtf}, and {n_proteins} proteins to {args.output_proteins}")
        if n_from_cds:
            logging.info(f"{n_from_cds} transcripts have no exon lines: their exons are their CDS and UTR lines")
        if n_other_chromosome:
            logging.warning(f"{n_other_chromosome} transcripts were left out because their chromosome is not in the genome")
        if n_left_out["strand"]:
            logging.warning(f"{n_left_out['strand']} transcripts were left out because they have no strand")
        if n_broken:
            logging.warning(f"{n_broken} transcripts have a CDS with a stop codon inside, so they get no protein")

    except Exception as ex:
        logging.error(str(ex))
        for output in (args.output_gtf, args.output_proteins):
            if os.path.exists(f"{output}.tmp"):
                os.remove(f"{output}.tmp")
        sys.exit(os.EX_SOFTWARE)

    sys.exit(os.EX_OK)


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
