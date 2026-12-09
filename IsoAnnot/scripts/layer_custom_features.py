#!/usr/bin/env python3
"""
Layer with the user's own features (config key custom_annotation: one GFF3 or several).

Column 1 of each feature says where it is:
  1. a chromosome of the genome: the feature is written on every isoform that contains it;
  2. a transcript of the custom annotation, or of the Ensembl or RefSeq annotation of the run: its
     positions (on the transcript, or on its protein with PosType=P) are taken to the genome through
     the exons of that transcript, and then as in 1;
  3. an isoform of the run: the line is copied.

The level of a feature is its PosType attribute (T or P; T when missing). It is never guessed from the
feature name. Transcript features go to one layer and protein features to another, because
t2goAnnotationFile.py merges them in different blocks. The lines keep their PosType, which
renameFeatures.py leaves as it is.
"""

import argparse, bisect, csv, logging, os, sys
from collections import Counter, defaultdict
from IsoAnnot import (openfile, argparse_nullable, read_chr_ref_acc, normalize_id, clean_gff3_id,
                      classify_annotation_lines, ORF_TYPES_WITH_STOP)
from custom_gene_models import read_transcripts

# Size of the genomic bins used to find the isoforms with an exon near a feature
EXON_BIN_SIZE = 10000

# Problems of the input file that stop the run
PROBLEMS = {
    "columns": "do not have 9 columns separated by tabs",
    "positions": "have a start or an end that is not a whole number, or a start after the end",
    "no_id": "have no ID in the attributes",
    "id_spaces": "have an ID with spaces, which tappAS does not accept",
    "postype": "have a PosType that is not T (transcript) or P (protein)",
    "source": "have tappAS as source, which is kept for the lines IsoAnnot writes",
    "seqid": "have a column 1 that is not a chromosome of the genome, a transcript of the custom annotation, "
             "a transcript of the Ensembl or RefSeq annotation of the run or an isoform of the run",
}

# Why a feature was not written for any isoform. A feature that fails for different reasons in different
# isoforms gets the first one of this list, the one closest to being written.
REASONS = {
    "other_frame": "protein feature of a transcript of an annotation that the isoforms read in another frame",
    "outside_cds": "protein feature inside the exons of an isoform but not inside its CDS",
    "not_whole": "no isoform contains the whole feature in one piece",
    "other_strand": "only isoforms of the other strand have exons there",
    "outside_exons": "outside every exon",
    "no_cds": "protein feature on a transcript of an annotation that has no CDS",
    "outside_transcript": "positions outside the transcript of the annotation, or outside its protein",
    "outside_isoform": "positions outside the isoform, or outside its protein",
}


### Structure of the isoforms and of the transcripts of the custom annotation ###

def make_structure(chrom, strand, exons, cds=None):
    """
    Structure of a transcript.

    :param exons: (start, end) of each exon on the genome, counted from 1, both included
    :param cds: (first, last) position of the CDS on the transcript, or None
    """
    exons = sorted(exons)
    offsets, length = [], 0
    for start, end in exons:
        # Bases of the transcript before this exon, in the order of the genome
        offsets.append(length)
        length += end - start + 1
    return {"chrom": chrom, "strand": strand, "exons": exons, "starts": [start for start, end in exons],
            "offsets": offsets, "length": length, "cds": cds}


def transcript_span(transcript, blocks):
    """
    Positions on the transcript of a feature given as genome blocks. None unless every block is inside an
    exon and the blocks are one piece on the transcript: no exon base between them that is not theirs.
    This is the rule of the UniProt layer (uniprotPhosphosite_annotation.py).

    :param blocks: (start, end) on the genome, sorted, not overlapping
    :return: (first, last) position on the transcript, in its sense
    """
    positions = []
    for start, end in blocks:
        exon = bisect.bisect_right(transcript["starts"], start) - 1
        if exon < 0 or end > transcript["exons"][exon][1]:
            return None
        before = transcript["offsets"][exon] - transcript["exons"][exon][0] + 1
        positions += [before + start, before + end]
    first, last = min(positions), max(positions)
    if last - first + 1 != sum(end - start + 1 for start, end in blocks):
        return None
    if transcript["strand"] == "-":
        first, last = transcript["length"] - last + 1, transcript["length"] - first + 1
    return first, last


def protein_span(transcript, span):
    """
    Amino acids of a feature at the transcript positions span: every amino acid whose codon it touches,
    so the user does not have to align the feature to the reading frame. None when the transcript has no
    CDS or the feature is not inside it.
    """
    if transcript["cds"] is None:
        return None
    cds_first, cds_last = transcript["cds"]
    if span[0] < cds_first or span[1] > cds_last:
        return None
    return (span[0] - cds_first) // 3 + 1, (span[1] - cds_first) // 3 + 1


def genome_blocks(transcript, first, last):
    """
    Genome blocks of the transcript positions first to last, one block for each exon they touch.
    None when the positions are not inside the transcript.
    """
    if first < 1 or last > transcript["length"]:
        return None
    if transcript["strand"] == "-":
        first, last = transcript["length"] - last + 1, transcript["length"] - first + 1
    blocks = []
    for (start, end), offset in zip(transcript["exons"], transcript["offsets"]):
        exon_first, exon_last = offset + 1, offset + end - start + 1
        if exon_last >= first and exon_first <= last:
            blocks.append((start + max(first, exon_first) - exon_first, start + min(last, exon_last) - exon_first))
    return blocks


def overlaps_exons(transcript, blocks):
    for start, end in blocks:
        exon = bisect.bisect_right(transcript["starts"], end) - 1
        if exon >= 0 and transcript["exons"][exon][1] >= start:
            return True
    return False


### Input functions ###

def read_genome_names(genome_fasta):
    """Names of the sequences of the genome FASTA."""
    names = set()
    with openfile(genome_fasta, "rt") as read_handler:
        for line in read_handler:
            if line.startswith(">"):
                names.add(line[1:].split()[0])
    return names


def read_classification(classification_filename):
    """
    Isoforms of the run and the CDS of the coding ones.

    :return: {isoform: (first, last) position of the CDS on the transcript, without the stop codon, or None}
    """
    isoform_cds = {}
    with openfile(classification_filename, "rt") as read_handler:
        for line in csv.DictReader(read_handler, delimiter="\t"):
            cds = None
            if line.get("coding") == "coding":
                cds = (int(float(line["CDS_start"])), int(float(line["CDS_end"])))
                # The CDS of a SQANTI3 ORF ends with its stop codon, which is not an amino acid of the protein.
                # referenceSQANTI.py (ensembl and refseq modes) has no CDS_type and leaves the stop codon out
                if line.get("CDS_type") in ORF_TYPES_WITH_STOP:
                    cds = (cds[0], cds[1] - 3)
            isoform_cds[line["isoform"].strip()] = cds
    return isoform_cds


def read_isoforms(genepred_filename, isoform_cds, chrom_map):
    """
    Structure of the isoforms of the run, from the genePred file of their GTF. The chromosomes are
    translated to the names of the genome, as in the UniProt layer.
    """
    structures = {}
    with openfile(genepred_filename, "rt") as read_handler:
        for line in csv.reader((row for row in read_handler if row.strip() and row[0] != "#"), delimiter="\t"):
            transcript_id, chrom, strand = line[0:3]
            if strand not in ("+", "-"):
                continue
            # genePred starts are counted from 0
            exons = [(int(start) + 1, int(end)) for start, end in zip(line[8].split(",")[:-1], line[9].split(",")[:-1])]
            structures[transcript_id] = make_structure(chrom_map.get(chrom, chrom), strand, exons)
    if chrom_map:
        chrom_map.check_unmapped("layer_custom_features.py")

    # The GTF and the classification can differ in the version of an ID
    without_version = {normalize_id(transcript_id): structure for transcript_id, structure in structures.items()}
    isoforms = {}
    for isoform_id, cds in isoform_cds.items():
        structure = structures.get(isoform_id) or without_version.get(normalize_id(isoform_id))
        if structure:
            isoforms[isoform_id] = dict(structure, cds=cds)
    return isoforms


def parse_attributes(attributes):
    """GFF3 attributes (key=value, separated by semicolons) as a dictionary."""
    parsed = {}
    for part in attributes.strip().split(";"):
        if "=" in part:
            key, value = part.split("=", 1)
            parsed[key.strip()] = value.strip()
    return parsed


def read_gene_models(annotation_filenames, chrom_map, wanted=None):
    """
    Structure of the transcripts of the custom annotation, from the gene model lines of a GTF or a GFF3
    (custom_gene_models.py reads them, so both scripts see the same transcripts).

    :param wanted: transcript IDs without version, to read only those (see read_transcripts)
    """
    models = {}
    for transcript_id, transcript in read_transcripts(annotation_filenames, wanted).items():
        if transcript["strand"] not in ("+", "-"):
            continue
        model = make_structure(chrom_map.get(transcript["chrom"], transcript["chrom"]), transcript["strand"], transcript["exons"])
        if transcript["cds"]:
            # First and last base of the CDS on the transcript
            ends = [transcript_span(model, [(position, position)])
                    for position in (transcript["cds"][0][0], max(end for start, end, phase in transcript["cds"]))]
            if None not in ends:
                model["cds"] = (min(ends)[0], max(ends)[0])
        # Ensembl writes the version of a transcript apart from its ID
        model["id"] = f"{transcript_id}.{transcript['version']}" if transcript["version"] else transcript_id
        models[transcript_id] = model
    return models


def read_database_models(database_gtfs, features, known, chrom_map):
    """
    Structure of the transcripts of the Ensembl and RefSeq annotations of the run that the features have in
    column 1. Only those transcripts are read, so a whole annotation takes seconds and little memory.

    :param known: what column 1 can be without the databases: the chromosomes, the transcripts of the
                  custom annotation and the isoforms
    :return: {transcript ID without version: structure}
    """
    wanted = {normalize_id(clean_gff3_id(feature["seqid"])) for feature in features
              if feature["seqid"] not in known and clean_gff3_id(feature["seqid"]) not in known}
    if not wanted or not database_gtfs:
        return {}
    return {normalize_id(transcript_id): model
            for transcript_id, model in read_gene_models(database_gtfs, chrom_map, wanted).items()}


def read_features(annotation_filenames):
    """
    Features of the custom annotation: every line that is not a comment or part of a gene model.

    :return: list of features, {file: {problem: [line numbers]}} for the lines that cannot be used, the
             number of gene model lines and the number of lines that describe a chromosome or a region
    """
    features, problems, n_gene_model, n_landmark = [], defaultdict(lambda: defaultdict(list)), 0, 0
    for annotation_filename, line_number, fields, kind in classify_annotation_lines(annotation_filenames):
        if len(fields) != 9:
            problems[annotation_filename]["columns"].append(line_number)
            continue
        if kind == "gene_model":
            n_gene_model += 1
            continue
        if kind == "landmark":
            n_landmark += 1
            continue

        attributes = parse_attributes(fields[8])
        feature = {"file": annotation_filename, "line": line_number, "fields": fields, "seqid": fields[0],
                   "id": attributes.get("ID", ""), "name": attributes.get("Name"), "desc": attributes.get("Desc"),
                   "level": attributes.get("PosType", "T")}
        problem = None
        try:
            feature["start"], feature["end"] = int(fields[3]), int(fields[4])
            if feature["start"] < 1 or feature["start"] > feature["end"]:
                problem = "positions"
        except ValueError:
            problem = "positions"
        if problem is None:
            if not feature["id"]:
                problem = "no_id"
            elif len(feature["id"].split()) > 1:
                problem = "id_spaces"
            elif feature["level"] not in ("T", "P"):
                problem = "postype"
            elif fields[1] == "tappAS":
                problem = "source"

        if problem:
            problems[annotation_filename][problem].append(line_number)
        else:
            features.append(feature)
    return features, problems, n_gene_model, n_landmark


### Placing the features on the isoforms ###

def index_exons(isoforms):
    """chromosome -> bin of EXON_BIN_SIZE bases -> isoforms with an exon in it."""
    exon_index = defaultdict(lambda: defaultdict(set))
    for isoform_id, isoform in isoforms.items():
        for start, end in isoform["exons"]:
            for bin_id in range(start // EXON_BIN_SIZE, end // EXON_BIN_SIZE + 1):
                exon_index[isoform["chrom"]][bin_id].add(isoform_id)
    return exon_index


def place_on_isoforms(chrom, blocks, strand, level, isoforms, exon_index, whole_codons=False):
    """
    Places a feature of the genome on every isoform that contains it: same strand (a feature without
    strand goes to both), the whole feature in one piece inside the exons and, for a protein feature,
    inside the CDS.

    :param whole_codons: the blocks are the codons of amino acids of a transcript of the custom annotation,
                         so an isoform only gets the feature when it reads those bases in the same frame
    :return: list of (isoform, start, end) and, when the list is empty, the reason (a key of REASONS)
    """
    nearby = set()
    for start, end in blocks:
        for bin_id in range(start // EXON_BIN_SIZE, end // EXON_BIN_SIZE + 1):
            nearby.update(exon_index[chrom].get(bin_id, ()))

    placed, reasons = [], {"outside_exons"}
    for isoform_id in nearby:
        isoform = isoforms[isoform_id]
        if not overlaps_exons(isoform, blocks):
            continue
        if strand in ("+", "-") and strand != isoform["strand"]:
            reasons.add("other_strand")
            continue
        span = transcript_span(isoform, blocks)
        if span is None:
            reasons.add("not_whole")
            continue
        if level == "P":
            first_base = span[0]
            span = protein_span(isoform, span)
            if span is None:
                reasons.add("outside_cds")
                continue
            if whole_codons and (first_base - isoform["cds"][0]) % 3:
                reasons.add("other_frame")
                continue
        placed.append((isoform_id, span[0], span[1]))

    if placed:
        return placed, None
    return [], next(reason for reason in REASONS if reason in reasons)


def blocks_of_model_feature(feature, model):
    """
    Genome blocks of a feature given on a transcript of the custom annotation (PosType=T) or on its
    protein (PosType=P).

    :return: blocks and, when they are None, the reason (a key of REASONS)
    """
    first, last = feature["start"], feature["end"]
    if feature["level"] == "P":
        if model["cds"] is None:
            return None, "no_cds"
        cds_first, cds_last = model["cds"]
        first, last = cds_first + 3 * (first - 1), cds_first + 3 * last - 1
        if last > cds_last:
            return None, "outside_transcript"
    blocks = genome_blocks(model, first, last)
    return blocks, None if blocks else "outside_transcript"


def check_isoform_feature(feature, isoform, cds):
    """
    A feature given on an isoform of the run is copied as it is. It is only left out when its positions
    cannot be on that isoform or on its protein.
    """
    if feature["level"] == "P":
        if cds is None or feature["end"] > (cds[1] - cds[0] + 1) // 3:
            return "outside_isoform"
    elif isoform is not None and feature["end"] > isoform["length"]:
        return "outside_isoform"
    return None


def output_attributes(feature):
    attributes = [f"ID={feature['id']}"]
    if feature["name"]:
        attributes.append(f"Name={feature['name']}")
    if feature["desc"]:
        attributes.append(f"Desc={feature['desc']}")
    attributes.append(f"PosType={feature['level']}")
    return "; ".join(attributes)


def place_features(features, isoforms, isoform_cds, models, chromosomes, chrom_map, database_models=None):
    """
    :param database_models: the transcripts of read_database_models
    :return: output lines (list of 9 columns) of each level, the features left out as (feature, reason),
             the number of features of each kind of column 1, and the features with an unknown column 1
    """
    exon_index = index_exons(isoforms)
    rows = {"T": set(), "P": set()}
    left_out, n_where, unknown = [], Counter(), []

    for feature in features:
        seqid, fields = feature["seqid"], feature["fields"]
        chrom = chrom_map.get(seqid, seqid)
        if chrom not in chromosomes and seqid in chromosomes:
            chrom = seqid
        placed, reason = [], None
        # Column 1 can have the prefix of an Ensembl GFF3 (transcript:ENST00000456328), as the gene models do
        model = models.get(seqid) or models.get(clean_gff3_id(seqid))
        database_model = (database_models or {}).get(normalize_id(clean_gff3_id(seqid)))

        if chrom in chromosomes:
            n_where["genome"] += 1
            placed, reason = place_on_isoforms(chrom, [(feature["start"], feature["end"])], fields[6],
                                               feature["level"], isoforms, exon_index)
        elif model is not None:
            n_where["annotation"] += 1
            blocks, reason = blocks_of_model_feature(feature, model)
            if blocks:
                placed, reason = place_on_isoforms(model["chrom"], blocks, model["strand"], feature["level"],
                                                   isoforms, exon_index, whole_codons=feature["level"] == "P")
        elif seqid in isoform_cds:
            n_where["isoform"] += 1
            reason = check_isoform_feature(feature, isoforms.get(seqid), isoform_cds[seqid])
            if reason is None:
                rows[feature["level"]].add((seqid, fields[1], fields[2], feature["start"], feature["end"],
                                            fields[5], fields[6], fields[7], output_attributes(feature)))
        elif database_model is not None:
            n_where["database"] += 1
            # Kept to tell the user when the annotation has another version of the transcript
            feature["database_id"] = database_model["id"]
            blocks, reason = blocks_of_model_feature(feature, database_model)
            if blocks:
                placed, reason = place_on_isoforms(database_model["chrom"], blocks, database_model["strand"],
                                                   feature["level"], isoforms, exon_index,
                                                   whole_codons=feature["level"] == "P")
        else:
            unknown.append(feature)
            continue

        for isoform_id, start, end in placed:
            rows[feature["level"]].add((isoform_id, fields[1], fields[2], start, end, ".", ".", ".",
                                        output_attributes(feature)))
        if reason:
            left_out.append((feature, reason))

    return rows, left_out, n_where, unknown


### Output functions ###

def write_layer(rows, output_filename):
    with open(f"{output_filename}.tmp", "w") as output_file:
        for row in sorted(rows):
            output_file.write("\t".join(str(value) for value in row) + "\n")
    os.replace(f"{output_filename}.tmp", output_filename)


def write_left_out(left_out, output_filename, several_files=False):
    """
    :param several_files: the custom annotation is more than one file, so the line of a feature is
                          written with the name of its file (my_features.gff3:12)
    """
    with open(f"{output_filename}.tmp", "w") as output_file:
        output_file.write("line\tID\tcolumn_1\tstart\tend\tPosType\treason\n")
        for feature, reason in left_out:
            line = f"{os.path.basename(feature['file'])}:{feature['line']}" if several_files else feature["line"]
            output_file.write(f"{line}\t{feature['id']}\t{feature['seqid']}\t{feature['start']}\t"
                              f"{feature['end']}\t{feature['level']}\t{REASONS[reason]}\n")
    os.replace(f"{output_filename}.tmp", output_filename)


def describe_problems(problems):
    """One message for all the lines that cannot be used, with the first line numbers of each problem in each file."""
    message = []
    for annotation_filename, file_problems in problems.items():
        message.append(f"{sum(len(lines) for lines in file_problems.values())} lines of {annotation_filename} cannot be "
                       f"used. Correct them and run IsoAnnot again:")
        for problem, description in PROBLEMS.items():
            lines = file_problems.get(problem)
            if lines:
                shown = ", ".join(str(line) for line in lines[:10]) + (", ..." if len(lines) > 10 else "")
                message.append(f"- {len(lines)} lines {description} (lines {shown})")
    return "\n".join(message)


def main():
    parser = argparse.ArgumentParser(description="Layer with the features of the user's custom annotation")
    parser.add_argument("--custom_annotation", required=True, nargs="+",
                        help="GFF3 with the features, one file or several. Gene model lines (gene, mRNA, exon, CDS...) "
                             "are not features.")
    parser.add_argument("--genepred_file", required=True, help="genePred file of the isoforms of the run")
    parser.add_argument("--classification_file", required=True, help="SQANTI classification file of the isoforms")
    parser.add_argument("--chr_ref", required=False, nargs="?", const=None, type=argparse_nullable,
                        help="Table of Ensembl and RefSeq chromosome names (chr2acc)")
    parser.add_argument("--genome_fasta", required=False, nargs="?", const=None, type=argparse_nullable,
                        help="Genome FASTA of the run, for the names of its chromosomes. Without it, the "
                             "chromosomes are those of the isoforms, of the custom annotation and of --chr_ref.")
    parser.add_argument("--gene_models", required=False, nargs="?", const=None, type=argparse_nullable,
                        help="GTF or GFF3 with the gene models of the custom annotation, for the features given "
                             "on its transcripts (default: the gene model lines of --custom_annotation)")
    parser.add_argument("--database_gtfs", required=False, nargs="*", default=[],
                        help="GTFs of the Ensembl and RefSeq annotations of the run, for the features given on "
                             "their transcripts")
    parser.add_argument("--output_transcript", required=True, help="Layer with the transcript features")
    parser.add_argument("--output_protein", required=True, help="Layer with the protein features")
    parser.add_argument("--output_left_out", required=True, help="Table of the features that were not written")
    args = parser.parse_args()
    outputs = (args.output_transcript, args.output_protein, args.output_left_out)

    try:
        # The genome of the run has Ensembl names in every mode
        chrom_map = read_chr_ref_acc(args.chr_ref, target_db="ensembl")
        isoform_cds = read_classification(args.classification_file)
        isoforms = read_isoforms(args.genepred_file, isoform_cds, chrom_map)
        models = read_gene_models(args.gene_models or args.custom_annotation, chrom_map)
        logging.info(f"{len(isoforms)} isoforms of the run and {len(models)} transcripts of the custom annotation")

        if args.genome_fasta:
            chromosomes = read_genome_names(args.genome_fasta)
        else:
            chromosomes = {transcript["chrom"] for transcript in list(isoforms.values()) + list(models.values())}
            # Only the names of the genome: values() also has the RefSeq ones
            chromosomes.update(genome_name for name, genome_name in chrom_map.items())

        features, problems, n_gene_model, n_landmark = read_features(args.custom_annotation)
        database_models = read_database_models(args.database_gtfs, features, chromosomes | set(models) | set(isoform_cds),
                                               chrom_map)
        rows, left_out, n_where, unknown = place_features(features, isoforms, isoform_cds, models, chromosomes, chrom_map,
                                                          database_models)
        for feature in unknown:
            problems[feature["file"]]["seqid"].append(feature["line"])
        if problems:
            raise ValueError(describe_problems(problems))

        write_layer(rows["T"], args.output_transcript)
        write_layer(rows["P"], args.output_protein)
        write_left_out(left_out, args.output_left_out, several_files=len(args.custom_annotation) > 1)

        logging.info(f"{len(features)} features read from {', '.join(args.custom_annotation)}: {n_where['genome']} on the genome, "
                     f"{n_where['annotation']} on transcripts of the custom annotation and {n_where['isoform']} on "
                     f"isoforms of the run."
                     + (f" {n_where['database']} on transcripts of the Ensembl or RefSeq annotation." if n_where["database"] else "")
                     + f" {n_gene_model} gene model lines are not features."
                     + (f" {n_landmark} lines that describe a chromosome or a region were not read." if n_landmark else ""))
        logging.info(f"{len(features) - len(left_out)} features were written, as {len(rows['T'])} transcript lines "
                     f"and {len(rows['P'])} protein lines.")
        # A version in column 1 that is not the one of the annotation: the positions may be those of another transcript
        other_version = [feature for feature in features
                         if normalize_id(feature.get("database_id", "")) != feature.get("database_id", "")
                         and normalize_id(clean_gff3_id(feature["seqid"])) != clean_gff3_id(feature["seqid"])
                         and clean_gff3_id(feature["seqid"]) != feature["database_id"]]
        if other_version:
            logging.warning(f"{len(other_version)} features are on a version of a transcript that is not the one of the "
                            f"annotation of the run, for example {other_version[0]['seqid']} (line {other_version[0]['line']}), "
                            f"which is {other_version[0]['database_id']} there. Their positions were read on the transcript "
                            f"of the annotation: check that they are the same in both versions.")
        if left_out:
            reasons = Counter(reason for feature, reason in left_out)
            counts = "; ".join(f"{reasons[reason]}: {REASONS[reason]}" for reason in REASONS if reasons[reason])
            logging.warning(f"{len(left_out)} features were left out ({counts}). They are listed in {args.output_left_out}")

    except Exception as ex:
        logging.error(str(ex))
        # A failed run leaves no partial layer behind
        for output in outputs:
            if os.path.exists(f"{output}.tmp"):
                os.remove(f"{output}.tmp")
        sys.exit(os.EX_SOFTWARE)

    sys.exit(os.EX_OK)


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
