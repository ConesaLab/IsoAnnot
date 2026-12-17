#!/usr/bin/env python3
"""
Author: Lorena de la Fuente Lorente
Refactored: Carlos Martínez 
Modified by: Alessandra Martinez
Modified by: Raúl López

Script that projects protein features genomic coordinates into query isoforms and returns their protein coordinates.
""" 

#TODO avoid repeating identical annotations when the only difference is 
# the source Uniprot or Phosphosite

import argparse, sys, os, re, logging, csv, traceback
import pandas as pd
from collections import Counter, defaultdict
from IsoAnnot import openfile, strand_table, get_consecutive_parts, argparse_nullable, read_chr_ref_acc, normalize_id
from Bio.SeqFeature import SeqFeature, FeatureLocation
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from uniprotPhosphosite_genomicCoordinates import get_fasta_sequences, feature_in_alternative_cds
from CoordinateMapper.CoordinateMapper import CoordinateMapper

# Size of the genomic bins used to find the motifs that overlap a transcript
MOTIF_BIN_SIZE = 100000

# Notes at the end of the Desc of the features that do not come from a protein matched to UniProt by its ID or
# by its whole sequence. They are in Desc, which tappAS shows, and not in ID, which it reads as an identifier
FRAGMENT_NOTE = " (piece of {uniprot_id})"
POSITION_NOTE = " (by position)"
TRANSFER_NOTE_REGEX = re.compile(r" \((piece of \S+|by position)\)$")
# Matches of the protein match table that leave a protein without features
NO_MATCH = ("none", "several_fragments")
# Matches that give a protein its own features: by ID, by identical sequence or as a piece of a UniProt protein.
# id_isoform is the match by ID to an alternative isoform of an entry whose canonical sequence has no protein
# matched by ID, which gives no features
OWN_MATCHES = ("id", "id_isoform", "sequence", "fragment")


def get_coding_transcripts(classification_filename, protein_sequences):
    """
    Gets transcripts location for transcripts for which we have a protein sequence.

    Args:
        -classification_filename (str)
        -protein_sequences (dict)

    Returns:
        -transcript_dict (dict)

    """
    logging.info(f"Reading SQANTI classification file {classification_filename}")

    transcript_dict = {}
    # The protein FASTA and the classification can differ in the version of an ID (ENSP00000000233.5 and
    # ENSP00000000233), whatever transcript_versioned says. Without this second lookup no transcript
    # found its protein and the layer was empty, with no error.
    sequences_without_version = {normalize_id(protein_id): seq for protein_id, seq in protein_sequences.items()}
    n_coding = 0

    with openfile(classification_filename, "rt") as read_handler:
        tsv_reader = csv.DictReader(read_handler, delimiter="\t")
        for line in tsv_reader:
            if line.get('coding') == "coding":
                n_coding += 1
                transcript_id = line.get('isoform') # or associatedTranscript?
                # In mytranscripts there is no refProt, use the transcript id
                protein_id = line.get('refProt', transcript_id)

                # SQANTI classification file is 1-based, change to 0-based
                cds_pos = [int(line.get('CDS_start'))-1, (int(line.get('CDS_end')))]
                protein_seq = protein_sequences.get(protein_id) or sequences_without_version.get(normalize_id(protein_id))

                # Create  SeqFeature object for the transcript with CDS position, transcript ID,
                # protein ID and protein sequence.
                if protein_seq:
                    seq_transcript = SeqFeature(FeatureLocation(min(cds_pos), max(cds_pos)),
                                                type="transcript")
                    record_transcript = SeqRecord(Seq(protein_seq),
                                id=transcript_id,
                                name=protein_id,
                                features=[seq_transcript])
                    
                    # TODO: should this be a list instead?
                    transcript_dict[transcript_id] = record_transcript

    if n_coding and not transcript_dict:
        logging.warning(f"None of the {n_coding} coding transcripts of {classification_filename} has its protein in the "
                        f"protein FASTA, so the UniProt layer will be empty. Check that both come from the same annotation.")

    return(transcript_dict)


def get_genepred_exons(genepred_filename, match_file=None):
    # The motif file has Ensembl genome names (uniprotPhosphosite_genomicCoordinates.py), so the
    # transcripts are translated to Ensembl names in every mode.
    chr_conversion = read_chr_ref_acc(match_file, target_db="ensembl") if match_file else {}


    logging.info(f"Reading GenePred file {genepred_filename}")
    output_dict = {}

    with openfile(genepred_filename, "rt") as read_handler:
        tsv_reader =  csv.reader(filter(lambda row: row[0] != "#", read_handler), delimiter="\t")

        for line in tsv_reader:
            transcript_id, chrom, strand = line[0:3]

            chrom = chr_conversion.get(chrom, chrom) 

            exons_start = line[8].split(",")[:-1] 
            exons_end = line[9].split(",")[:-1]
            exon_frames = line[14].split(",")[:-1] if len(line) > 14 else []

            # Exclude transcript without strand information
            if len(strand):
                strand = strand_table.get(strand, None)
                # Create a FeatureLocation object for each exon of the transcript
                # Change to 1-based coordinates and end+1 to include the last position 
                transcript_locations = [FeatureLocation(int(e_start)+1, int(e_end)+1, strand) for e_start, e_end in zip(exons_start, exons_end)]
                location_object = sum(transcript_locations)
                output_dict[transcript_id] = {"chr": chrom, "location": location_object,
                                              "phase": get_first_codon_phase(exon_frames, strand)}

    # A table that does not know the chromosomes of the transcripts leaves them without motifs
    if match_file:
        chr_conversion.check_unmapped("uniprotPhosphosite_annotation.py")

    return(output_dict)


def get_first_codon_phase(exon_frames, strand):
    """
    Bases of the CDS before its first complete codon: 1 or 2 when the CDS starts inside a codon (an incomplete
    5' end, cds_start_NF in Ensembl), 0 otherwise. It is the phase of the first CDS line of the GTF, which
    gtfToGenePred -genePredExt keeps as the frame of each exon: the position in the codon of the first CDS
    base of the exon (frame 2 is phase 1, frame 1 is phase 2), or -1 for an exon without CDS.

    Args:
        -exon_frames (list): frames of the exons, in the order of the genome (empty without -genePredExt)
        -strand (int): 1 or -1
    """
    coding_frames = [int(frame) for frame in exon_frames if frame not in ("-1", "")]
    if not coding_frames:
        return 0
    first_frame = coding_frames[-1] if strand == -1 else coding_frames[0]

    return (3 - first_frame) % 3


def get_codon_numbering(cds_length, phase, protein_sequence):
    """
    Says which residue of the protein of the file the first complete codon of the CDS is, so that the features
    taken by position get the residue numbers of that protein. A CDS that starts inside a codon has the residue
    of the incomplete codon as an X in Ensembl, UniProt and the proteins of custom_gene_models.py, so its first
    complete codon is residue 2.

    The protein has to have one residue per codon. A residue more is accepted for an incomplete last codon, and
    a residue less for a CDS that includes the stop codon (SQANTI3, GFF3).

    Returns:
        the residue of the first complete codon (0-based: 0, or 1 after the X), or None when the protein and the
        CDS do not fit, and the numbering cannot be trusted
    """
    protein_length = len(protein_sequence.rstrip("*"))
    first_residue = 1 if phase and protein_sequence.startswith("X") else 0
    codons, bases_left = divmod(cds_length - phase, 3)
    difference = protein_length - first_residue - codons
    if difference == 0 or difference == -1 or (difference == 1 and bases_left):
        return first_residue

    return None


def get_uniprot_domains(domaingenomic_filename):
    """
    Get uniprot domain/feature info (1-based file)
    
    Args:
        -domaingenomic_filename (str)
    
    Output:
        -sorted_dict (dict)

    """
    logging.info(f"Reading uniprot data file {domaingenomic_filename}")
    output_dict = defaultdict(list)

    motif_regex = re.compile(r"^([^;\.{]+)") 
    # The description ends at the first full stop, semicolon or "{". Three dots in a row are part of it, as in
    # "N-linked (GlcNAc...) asparagine", which was cut to "N-linked (GlcNAc"
    desc_regex = re.compile(r"^((?:\.\.\.|[^;\.{])+)")
    leading_note_regex = re.compile(r"^(\([^)]*\)\s*)+")
    # IDs that had spaces, which tappAS does not accept
    ids_with_spaces = Counter()

    allowed_features = ["ACT_SITE", "BINDING", "CA_BIND", "DNA_BIND", "MOD_RES", "CARBOHYD", "LIPID",
                        "DISULFID", "METAL", "NONT_STD", "COILED", "INTRAMEM", "MOTIF", "REGION", "SITE",
                        "COMPBIAS", "CROSSLNK", "TRANSMEM", "ZN_FING"]

    motif_feature_assign = {
        "DNA_BIND": "BINDING",
        "ZN_FING": "BINDING",
        "MOD_RES": "PTM",
        "CARBOHYD": "PTM",
        "LIPID": "PTM",
        "DISULFID": "PTM",
        "METAL": "BINDING",
        "CROSSLNK": "BINDING",
        "REGION": "MOTIF",
        "SITE": "MOTIF"
    }


    def _check_mod_res(line_contents):
        """
        Determine Post Transcriptional Modification type
        """
        search_col = line_contents[1].lower()
        output = "PTM_other"

        if any(mod in search_col for mod in ["phosphoserine", "phosphothreonine", "phosphotyrosine"]):
            # A note in brackets before the residue, as in "(Microbial infection) Phosphoserine", stays in Desc only
            output = motif_regex.match(leading_note_regex.sub("", search_col)).group(1)
        elif "phospho" in search_col:
            output = "Phosphorilation_nonT_nonS_nonY"
        elif "acetyl" in search_col:
            output = "Acetylation"
        elif "methyl" in search_col:
            output = "Methylation"

        return(output)


    def _check_mod_comp(line_contents):
        """
        Determine comp bias residue
        
        """
        search_col = line_contents[1].lower()
        output = "Comp_bias_Other"

        if any(mod in search_col for mod in ["ser-rich", "Poly-ser"]):
            output = "Ser-comp_bias"
        elif any(mod in search_col for mod in ["pro-rich", "Poly-pro"]):
            output = "Pro-comp_bias"
        elif any(mod in search_col for mod in ["glu-rich", "Poly-glu"]):
            output = "Glu-comp_bias"

        return(output)


    def _check_mod_motif(line_contents):
        """
        Determine motif type
        
        """
        search_col = line_contents[1].lower()
        output = "Motif"

        if "nuclear_export" in search_col:
            output = "NES"
        elif any(mod in search_col for mod in ["nuclear localization", "nuclear import"]):
            output = "NLS"

        return(output)


    motif_id_assign = {
        "MOD_RES": _check_mod_res,
        "COMPBIAS": _check_mod_comp,
        "MOTIF": _check_mod_motif
    }

    motif_name_assign = {
        "COILED": "Coiled_coil",
        "INTRAMEM": "Intramembrane region",
        "NLS": "Nuclear Localization Signal",
        "NES": "Nuclear Export Signal"
    }

    motif_desc_assign = {
        "COILED": "Regions of coiled coil within the protein"
    }

    # UniProt gives many features no text, only the code of the evidence (ECO:...) or nothing at all. Their
    # description is the name of the feature type in UniProt
    feature_type_names = {
        "ACT_SITE": "Active site",
        "BINDING": "Binding site",
        "CA_BIND": "Calcium binding",
        "CARBOHYD": "Glycosylation",
        "COMPBIAS": "Compositional bias",
        "CROSSLNK": "Cross-link",
        "DISULFID": "Disulfide bond",
        "DNA_BIND": "DNA binding",
        "INTRAMEM": "Intramembrane",
        "LIPID": "Lipidation",
        "METAL": "Metal binding",
        "MOD_RES": "Modified residue",
        "MOTIF": "Motif",
        "NONT_STD": "Non-standard residue",
        "REGION": "Region",
        "SITE": "Site",
        "TRANSMEM": "Transmembrane",
        "ZN_FING": "Zinc finger"
    }

    # Get motif info
    with openfile(domaingenomic_filename, "rt") as read_handler:
        tsv_reader =  csv.reader(filter(lambda row: row[0] != "#", read_handler), delimiter="\t")

        for line in (line for line in tsv_reader if line[0] in allowed_features):
            motif_type = line[0]
            database = line[11] 
            protein_uniprot = line[12]
            protein_id = line[13]

            # Motif ID is a requirement of other parameters, resolve it first.
            motif_id = motif_id_assign.get(motif_type, motif_type)

            if callable(motif_id):
                motif_id = motif_id(line)

            if len(motif_id.split()) > 1:
                ids_with_spaces[motif_id.title()] += 1
                motif_id = "_".join(motif_id.split())

            motif_annotations = {
                'id': motif_id.title(),
                'feature': motif_feature_assign.get(motif_type, motif_type),
                'desc': None,
                'name': motif_name_assign.get(motif_id, motif_id).title(),
                'database': database,
                # "fragment:<UniProt ID>" in the rows placed through a protein that is a piece of the UniProt one
                'fragment_of': line[15].split(":", 1)[1] if len(line) > 15 and line[15].startswith("fragment:") else None
            }

            description = None if line[1].startswith("ECO:") else desc_regex.match(line[1])
            if motif_id in motif_desc_assign:
                motif_annotations['desc'] = motif_desc_assign[motif_id]
            elif description:
                motif_annotations['desc'] = description.group(1).title()
            else:
                motif_annotations['desc'] = feature_type_names[motif_type]

            # Call the function if required
            motif_annotations = {key: (value(line) if callable(value) else value) for key, value in motif_annotations.items()}

            # Construct location object
            chrom_id = line[2]

            # TODO: keep compatibility with old format, multiple start/end positions, or remove it?
            # motif_start = int(int_extract_re.match(line[6]).group(1))
            # motif_end = int(int_extract_re.match(line[7]).group(1))

            motif_info = {
                "chrom_id": line[2],
                "seq_strand": strand_table.get(line[3], None), 
                "aa_sequence": line[10],
                "start_pos": line[6].split(","),
                "end_pos": line[7].split(","),
                "annotations": motif_annotations 
            }

            # Motif file is 1-based, keep it and add end +1 to include the last position
            try:

                motif_locs = [FeatureLocation(int(start_pos), int(end_pos) +1, \
                    motif_info.get("seq_strand")) for start_pos, end_pos in \
                    zip(motif_info.get("start_pos"), motif_info.get("end_pos"))]

                motif_seqfeature = SeqFeature(sum(motif_locs), type="motif")
                motif_record = SeqRecord(Seq(motif_info.get("aa_sequence")),
                                    id=protein_uniprot,
                                    name=protein_id,
                                    features=[motif_seqfeature],
                                    annotations=motif_info.get("annotations"))
            except ValueError as e:
                logging.error(e)
                continue

            # Group motifs by chromosome
            # TODO check if it's better to use protein_id as KEY to make the search faster
            output_dict[chrom_id].append(motif_record)

    if ids_with_spaces:
        logging.warning(f"{sum(ids_with_spaces.values())} UniProt features had an ID with spaces, which tappAS does not accept. "
                        f"The spaces were replaced by underscores in {len(ids_with_spaces)} different IDs "
                        f"(e.g. {', '.join(repr(motif_id) for motif_id, count in ids_with_spaces.most_common(5))})")

    sorted_dict = {k: sorted(v, key=lambda x: x.features[0].location.start) for k, v in output_dict.items()}

    return(sorted_dict)


def index_motifs(chrom_domains):
    """
    Indexes the motifs of each chromosome by protein ID and by genomic position, so that a transcript
    only looks at the motifs of its protein, or at the ones it overlaps, instead of at every motif of
    the chromosome (34 h in a human Ensembl run). Both indexes store the position of the motif in the
    sorted list of its chromosome, so the motifs are still visited in the same order.

    Returns:
        -protein_index (dict): chromosome -> protein ID -> positions of its motifs
        -bin_index (dict): chromosome -> bin of MOTIF_BIN_SIZE bases -> positions of the motifs in it
    """
    protein_index, bin_index = {}, {}

    for chrom_id, motif_records in chrom_domains.items():
        chrom_proteins, chrom_bins = defaultdict(list), defaultdict(list)

        for position, motif_record in enumerate(motif_records):
            chrom_proteins[motif_record.name].append(position)
            motif_location = motif_record.features[0].location
            for bin_id in range(int(motif_location.start) // MOTIF_BIN_SIZE, int(motif_location.end) // MOTIF_BIN_SIZE + 1):
                chrom_bins[bin_id].append(position)

        protein_index[chrom_id], bin_index[chrom_id] = chrom_proteins, chrom_bins

    return(protein_index, bin_index)


def index_motifs_by_first_codon(chrom_domains):
    """
    Indexes the motifs of each chromosome by the genomic position of their first base, in the direction of
    their strand. A transcript finds the motifs that start at one of its codons with one lookup per codon.

    Returns:
        -first_base_index (dict): chromosome -> (strand, position) -> positions of the motifs in the sorted list
    """
    first_base_index = {}
    for chrom_id, motif_records in chrom_domains.items():
        chrom_index = defaultdict(list)
        for position, motif_record in enumerate(motif_records):
            motif_location = motif_record.features[0].location
            first_base = int(motif_location.end) - 1 if motif_location.strand == -1 else int(motif_location.start)
            chrom_index[(motif_location.strand, first_base)].append(position)
        first_base_index[chrom_id] = chrom_index

    return(first_base_index)


def read_protein_matches(filename, matches):
    """
    {protein: match} of the proteins with one of these matches in the table of
    uniprotPhosphosite_genomicCoordinates.py (--output_match): NO_MATCH for the ones it could not match by ID, by
    identical sequence or as a piece of one UniProt protein, OWN_MATCHES for the others.
    """
    with openfile(filename, "rt") as read_handler:
        return {row["protein"]: row["match"] for row in csv.DictReader(read_handler, delimiter="\t") if row["match"] in matches}


def get_rows_by_position(transcript_id, transcript_record, cds_in_order, cds_index, strand, chrom_motifs, chrom_first_bases,
                         phase=0, first_residue=0):
    """
    Features that other proteins place inside the coding region of a transcript. The codons of the feature have
    to be codons of the transcript, one after the other and in the same reading frame (the check of the
    alternative UniProt isoforms), and the residues have to be the same. The rows say that they were placed by
    genome position.

    Args:
        -cds_in_order (list): genomic positions of the CDS, in the order of the protein
        -cds_index (dict): {genomic position: position in the CDS}
        -chrom_motifs (list): motifs of the chromosome of the transcript
        -chrom_first_bases (dict): their index by first base (index_motifs_by_first_codon)
        -phase (int): bases of the CDS before its first complete codon (get_first_codon_phase)
        -first_residue (int): residue of the protein, 0-based, of the first complete codon (get_codon_numbering)

    Returns:
        -rows (list): (motif annotations, output row)
    """
    motif_positions = set()
    for codon_start in cds_in_order[phase::3]:
        motif_positions.update(chrom_first_bases.get((strand, codon_start), []))

    rows = []
    for motif_record in (chrom_motifs[position] for position in sorted(motif_positions)):
        motif_bases = sorted(motif_record.features[0].location, reverse=strand < 0)
        if not feature_in_alternative_cds(motif_bases, cds_index, phase):
            continue
        first_aa_position = (cds_index[motif_bases[0]] - phase) // 3 + first_residue
        last_aa_position = first_aa_position + len(motif_record.seq)
        if motif_record.seq == transcript_record.seq[first_aa_position:last_aa_position]:
            rows.append((motif_record.annotations, [
                transcript_id, #seqname
                "UniProtKB/Swiss-Prot_Phosphosite", # source
                motif_record.annotations.get('feature'), # feature
                first_aa_position + 1, # start (1-based)
                last_aa_position, # end
                ".", # score
                ".", # strand
                ".", # frame
                get_motif_attributes(motif_record.annotations, by_position=True) # attribute
            ]))

    return(rows)


def get_motif_attributes(annotations, by_position=False):
    """
    Attributes of a feature in the layer. A feature placed by genome position, or through a protein that is a
    piece of the UniProt one, says so at the end of its Desc.
    """
    note = ""
    if by_position:
        note = POSITION_NOTE
    elif annotations.get("fragment_of"):
        note = FRAGMENT_NOTE.format(uniprot_id=annotations["fragment_of"])

    return f'ID={annotations["id"]}; Name={annotations["name"]}; Desc={annotations["desc"]}_{annotations["database"]}{note}'


def drop_transferred_duplicates(transcript_rows):
    """
    Leaves out the rows with a note of transfer that are repeated, or that the transcript also has without the
    note: a long-read ORF takes the features at its position from every protein, and the ones placed through
    a piece of a UniProt protein are a repetition of the ones placed through the whole protein. The rows
    without a note are not touched.

    Args:
        -transcript_rows (list): (motif annotations, output row) of the features of one transcript
    """
    plain_rows = set(tuple(row) for annotations, row in transcript_rows if not TRANSFER_NOTE_REGEX.search(row[8]))
    kept_rows, seen_rows = [], set()
    for annotations, row in transcript_rows:
        without_note = tuple(row[:8] + [TRANSFER_NOTE_REGEX.sub("", row[8])])
        if without_note != tuple(row):
            if tuple(row) in seen_rows or without_note in plain_rows:
                continue
            seen_rows.add(tuple(row))
        kept_rows.append((annotations, row))

    return(kept_rows)


def drop_phosphosite_duplicates(transcript_rows):
    """
    Leaves out the PhosphoSitePlus rows of a transcript that Swiss-Prot also reports: same feature,
    position and ID, and the same modification. PhosphoSitePlus names the modification in a shorter way
    ("acetyllysine" for "N6-acetyllysine"), so its name has to be a whole word of the Swiss-Prot one:
    "methyllysine" is not the same modification as "N6,N6-dimethyllysine". Different modifications of
    one residue stay as separate rows.

    Args:
        -transcript_rows (list): (motif annotations, output row) of the features of one transcript
    """
    swissprot_descs = defaultdict(list)
    for annotations, row in transcript_rows:
        if annotations["database"] == "SwissProt":
            swissprot_descs[(row[2], row[3], row[4], annotations["id"])].append(str(annotations["desc"]).lower())

    kept_rows = []
    for annotations, row in transcript_rows:
        if annotations["database"] == "PhosphositePlus":
            same_modification = re.compile(r"(?<![a-z])" + re.escape(str(annotations["desc"]).lower()))
            if any(same_modification.search(desc) for desc in swissprot_descs.get((row[2], row[3], row[4], annotations["id"]), [])):
                continue
        kept_rows.append((annotations, row))

    return(kept_rows)


# TODO check if this works for EnsemblPlants mytranscripts
def read_protein_association(filename):
    protein_assoc_dict = defaultdict(lambda : {"uniprot": [], "ensembl": [], "refseq": [], "custom": []})

    with open(filename, "r") as infile:
        reader = csv.reader(infile, delimiter="\t")
        for row in reader:
            if row[3] == "sequence":
                if row[2] == "trembl" or row[2] == "swissprot":
                    protein_assoc_dict[row[0]]["uniprot"].append(row[1])
                elif row[2] == "ensembl":
                    protein_assoc_dict[row[0]]["ensembl"].append(row[1])
                elif row[2] == "refseq":
                    if "." not in row[1]:                      
                        protein_assoc_dict[row[0]]["refseq"].append(row[1])
                    else: 
                        protein_assoc_dict[row[0]]["refseq"].append(row[1].split(".")[0])
                elif row[2] == "custom":
                    # Proteins of the user's custom annotation: the motifs have their IDs whole
                    protein_assoc_dict[row[0]]["custom"].append(row[1])
    return protein_assoc_dict


def main():
    try:
        parser = argparse.ArgumentParser(description='UniprotPhosphosite')
        parser.add_argument('--orf_fasta', nargs=1, required=True) 
        parser.add_argument('--classification_file', nargs=None, required=True)
        parser.add_argument('--genepred_file', nargs=None, required=True)
        parser.add_argument('--uniprotmotif_file', nargs=None, required=True)
        parser.add_argument("--chr_ref", required=False, nargs='?', const=None, type=argparse_nullable)
        parser.add_argument('--output', nargs=None, required=True)
        parser.add_argument('--keep_version', nargs=None, default="False")
        parser.add_argument('--db', nargs=None, required=True)
        parser.add_argument('--protein_association', nargs='?', default=False, required=False, type=argparse_nullable)
        parser.add_argument('--biomart_host', nargs="?", const="https://www.ensembl.org")
        parser.add_argument('--protein_match', nargs='?', default=None, required=False, type=argparse_nullable,
                            help="Table of uniprotPhosphosite_genomicCoordinates.py (--output_match). The proteins it leaves "
                                 "without a match (ensembl and refseq modes), and the ones that get no features through "
                                 "their match (every mode), get the features that lie in their coding region in the "
                                 "same reading frame")
        parser.add_argument('--output_skipped', nargs='?', default=None, required=False, type=argparse_nullable,
                            help="Table with the transcripts that took no features by position because their protein does "
                                 "not have one residue per codon of the CDS")
        parser.add_argument('--keep_both_sources', action="store_true",
                            help="Write a modification reported by both Swiss-Prot and PhosphoSitePlus once for each source, instead of only the Swiss-Prot row")


        args = parser.parse_args()

        # Get info from files 
        protein_sequences = get_fasta_sequences(fasta_files=args.orf_fasta,
                                                matching_regex="(.*?)\\.?\\s",
                                                keep_version=args.keep_version)
                
        coding_transcripts = get_coding_transcripts(classification_filename=args.classification_file,
                                                    protein_sequences=protein_sequences)

        transcript_pred_exons = get_genepred_exons(genepred_filename=args.genepred_file, match_file=args.chr_ref)
        chrom_domains = get_uniprot_domains(domaingenomic_filename=args.uniprotmotif_file)
        protein_index, bin_index = index_motifs(chrom_domains)

        protein_assoc = None
        if args.protein_association:
            protein_assoc = read_protein_association(args.protein_association)

        # Proteins that get the features at their position: the ones without a match to UniProt (reference modes;
        # the novel ORFs of the long-read mode always did) and the matched ones, when their match gives them no
        # feature (an unreviewed entry without features, an alternative isoform without a canonical protein, a
        # piece without features inside it)
        unmatched_proteins, matched_proteins = {}, {}
        if args.protein_match:
            if args.db.upper() != "MYTRANSCRIPTS":
                unmatched_proteins = read_protein_matches(args.protein_match, NO_MATCH)
            matched_proteins = read_protein_matches(args.protein_match, OWN_MATCHES)
            first_base_index = index_motifs_by_first_codon(chrom_domains)
        transcripts_by_position, empty_matches_by_position = set(), set()
        count_by_position = count_other_frame = 0
        # Transcripts that take nothing by position, because their protein and their CDS do not fit
        skipped_transcripts = []
        # Per kind of match: transcripts without features through the match, the ones that got them by position, and the features
        count_empty_matches, count_rescued, count_rescued_features = Counter(), Counter(), Counter()

        # Start 
        with open(args.output, "w") as output_file:
            logging.info(f"Starting coordinate transference process in {args.output}")
            output_file_tsv = csv.writer(output_file, delimiter="\t")
            count_both_sources = 0

            # For each transcript, get exons and CDS genomic location
            for transcript_id, transcript_record in coding_transcripts.items():
                transcript_exons = transcript_pred_exons.get(transcript_id, None)
                # Avoid entering the loop if there is no info about the CHR  
                if transcript_exons and transcript_exons.get('chr', None) in chrom_domains:
                    # Get CDS location related to the transcript positions
                    transcript_location = transcript_record.features[0].location 
                    transcript_exons_loc = transcript_exons.get('location')
                    # Transform the transcript coordinates to CDS to use CoordinateMapper
                    cds_start_offset, cds_end_offset = ((int(transcript_location.start)), (int(transcript_location.end)))
                    all_transcript_positions = sorted(list(transcript_exons_loc), reverse=transcript_exons_loc.strand < 0)
                    # Select the CDS section (stop codon not included)
                    cds_positions = sorted(all_transcript_positions[(cds_start_offset):(cds_end_offset)])
                    # Create the new location objects by grouping them in continuous ranges
                    cds_locations = []
                    # Feature Locations modified to correctly create the coordinate mapper
                    # when sorting cds_loc_position, it  keeps the first position but removes the last one  
                    # therefore cds_locations have to be 1-based start, and end+1
                    for loc_range in get_consecutive_parts(cds_positions):
                        cds_locations.append(FeatureLocation(loc_range[0], loc_range[-1] +1,  
                                                             strand=transcript_exons_loc.strand))

                    cds_loc_position = sum(cds_locations)
                    cds_cm = CoordinateMapper(SeqFeature(cds_loc_position, type="CDS"))              

                    # The CDS in the order of the protein, to check the reading frame of the features taken by position
                    cds_in_order = all_transcript_positions[cds_start_offset:cds_end_offset]
                    cds_index = {gpos: cpos for cpos, gpos in enumerate(cds_in_order)}
                    # The phase is the one of the CDS of the reference GTF. In the long-read mode the CDS is the ORF
                    # of SQANTI3, which starts at a complete codon whatever the GTF of the isoforms says
                    cds_phase = 0 if args.db.upper() == "MYTRANSCRIPTS" else transcript_exons.get("phase", 0)
                    first_residue = get_codon_numbering(len(cds_in_order), cds_phase, str(transcript_record.seq))
                    position_skipped = False

                    # Select the motifs of the chromosome that this transcript can get
                    transcript_chr = transcript_exons.get('chr')
                    if args.db.upper() == "MYTRANSCRIPTS":
                        cds_set = set(cds_loc_position)
                        if transcript_id in protein_assoc and len(protein_assoc[transcript_id]["uniprot"]) > 0:
                            # Motifs of the reference proteins with the same sequence as the ORF, and of the ORF
                            # itself: without Ensembl and RefSeq, the UniProt entry was placed on the genome
                            # through the ORF or through a protein of the custom annotation
                            same_sequence_proteins = set(protein_assoc[transcript_id]["ensembl"] + protein_assoc[transcript_id]["refseq"]
                                                         + protein_assoc[transcript_id]["custom"] + [transcript_id])
                            motif_positions = set()
                            for assoc_protein_id in same_sequence_proteins:
                                motif_positions.update(protein_index[transcript_chr].get(assoc_protein_id, []))
                        else:
                            # Novel ORF: motifs in the genomic bins of the transcript
                            motif_positions = set()
                            position_skipped = first_residue is None
                            for bin_id in [] if position_skipped else range(int(transcript_exons_loc.start) // MOTIF_BIN_SIZE, int(transcript_exons_loc.end) // MOTIF_BIN_SIZE + 1):
                                motif_positions.update(bin_index[transcript_chr].get(bin_id, []))
                    else:
                        # Keep version for EnsemblPlants
                        if "plants" in args.biomart_host and args.db.upper() == "ENSEMBL":
                            transcript_protein_id = transcript_record.name
                        else:
                            # Remove protein versions so they can match
                            transcript_protein_id = transcript_record.name.split(".")[0]
                        motif_positions = protein_index[transcript_chr].get(transcript_protein_id, [])

                    transcript_rows = []
                    # A protein without a match to UniProt takes the features that other proteins place inside its
                    # coding region, as the novel ORFs of the long-read mode do
                    if args.db.upper() != "MYTRANSCRIPTS" and transcript_protein_id in unmatched_proteins:
                        position_skipped = first_residue is None
                        if not position_skipped:
                            transcript_rows = get_rows_by_position(transcript_id, transcript_record, cds_in_order, cds_index, transcript_exons_loc.strand,
                                                                   chrom_domains[transcript_chr], first_base_index[transcript_chr],
                                                                   cds_phase, first_residue)
                        if transcript_rows:
                            transcripts_by_position.add(transcript_id)
                        motif_positions = []

                    # The motifs are visited in the order of the chromosome (sorted by start)
                    for motif_record in (chrom_domains[transcript_chr][position] for position in sorted(motif_positions)):
                        motif = motif_record.features[0]

                        if args.db.upper() == "MYTRANSCRIPTS":
                            motif_set = set(motif.location)
                            # For those transcripts whose products match known uniprot proteins
                            if transcript_id in protein_assoc and len(protein_assoc[transcript_id]["uniprot"]) > 0:
                                motif_protein_id = motif_record.name
                                if motif_protein_id in same_sequence_proteins:
                                    if motif.location.start > cds_loc_position.end:
                                            break

                                    # TODO check if conditional could be restricted to issubset() only, since it should include all the other conditions
                                    # if motif.strand == transcript_exons_loc.strand and cds_positions[0] < motif.location.end and cds_positions[-1] > motif.location.start and motif_set.issubset(cds_positions):
                                    if motif.location.strand == transcript_exons_loc.strand and transcript_exons_loc.start < motif.location.end and transcript_exons_loc.end > motif.location.start and motif_set.issubset(cds_set): # linea antigua
                                        # Until now all motif positions could be included inside the CDS, but the later could
                                        # contain a in-between fragment between them, so we perform a reverse search.
                                        filtered_cds = set(filter(lambda x: motif.location.start <= x < motif.location.end, sorted(cds_loc_position)))
                                        # Check that the motif is inside the transcript and has only one part (consecutive sequences)
                                        if filtered_cds.issubset(motif_set):
                                            try:    
                                                if motif.location.strand == 1:
                                                    first_aa_position = int(cds_cm.g2p(motif.location.start))
                                                else:
                                                # For reverse strand,  take into account stop codon
                                                    first_aa_position = int(cds_cm.g2p(motif.location.end-3))
                            
                                                last_aa_position = first_aa_position + len(motif_record.seq)
                                            except:
                                                continue

                                            # Extract the motif sequence and, if it matches the one in the input file, annotate it
                                            transcript_sequence = transcript_record.seq[first_aa_position:last_aa_position]
                                            if motif_record.seq == transcript_sequence:
                                                annotations = motif_record.annotations
                                                gtf_attributes = get_motif_attributes(annotations)

                                                transcript_rows.append((annotations, [
                                                    transcript_id, #seqname
                                                    "UniProtKB/Swiss-Prot_Phosphosite", # source
                                                    motif_record.annotations.get('feature'), # feature
                                                    first_aa_position + 1, # start (1-based)
                                                    last_aa_position, # end
                                                    ".", # score
                                                    ".", # strand
                                                    ".", # frame
                                                    gtf_attributes # attribute
                                            ]))

                                    continue
                            
                            # For novel transcripts
                            else:                         
                                if motif.location.start > cds_loc_position.end:
                                    break

                                # TODO check if conditional could be restricted to issubset() only, since it should include all the other conditions
                                # if motif.strand == transcript_exons_loc.strand and cds_positions[0] < motif.location.end and cds_positions[-1] > motif.location.start and motif_set.issubset(cds_positions):
                                if motif.location.strand == transcript_exons_loc.strand and transcript_exons_loc.start < motif.location.end and transcript_exons_loc.end > motif.location.start and motif_set.issubset(cds_set): # linea antigua
                                    # Until now all motif positions could be included inside the CDS, but the later could
                                    # contain a in-between fragment between them, so we perform a reverse search.
                                    filtered_cds = set(filter(lambda x: motif.location.start <= x < motif.location.end, sorted(cds_loc_position)))
                                    # Check that the motif is inside the transcript and has only one part (consecutive sequences)
                                    if filtered_cds.issubset(motif_set):
                                        try:    
                                            if motif.location.strand == 1:
                                                first_aa_position = int(cds_cm.g2p(motif.location.start))
                                            else:
                                            # For reverse strand,  take into account stop codon
                                                first_aa_position = int(cds_cm.g2p(motif.location.end-3))
                        
                                            last_aa_position = first_aa_position + len(motif_record.seq)
                                        except:
                                            continue

                                        # Extract the motif sequence and, if it matches the one in the input file, annotate it
                                        transcript_sequence = transcript_record.seq[first_aa_position:last_aa_position]
                                        if motif_record.seq == transcript_sequence:
                                            # The codons of the feature have to be codons of the ORF: in another reading
                                            # frame, a feature of one residue can have the same residue by chance
                                            if not feature_in_alternative_cds(sorted(motif.location, reverse=transcript_exons_loc.strand < 0), cds_index):
                                                count_other_frame += 1
                                                continue
                                            annotations = motif_record.annotations
                                            gtf_attributes = get_motif_attributes(annotations)
                
                                            transcript_rows.append((annotations, [
                                                transcript_id, #seqname
                                                "UniProtKB/Swiss-Prot_Phosphosite", # source
                                                motif_record.annotations.get('feature'), # feature
                                                first_aa_position + 1, # start (1-based)
                                                last_aa_position, # end
                                                ".", # score
                                                ".", # strand
                                                ".", # frame
                                                gtf_attributes # attribute
                                        ]))

                        # For ensembl/refseq transcriptomes, faster
                        else:
                            motif_protein_id = motif_record.name

                            if motif_protein_id == transcript_protein_id:

                                try:    
                                    if motif.location.strand == 1:
                                        first_aa_position = int(cds_cm.g2p(motif.location.start))
                                    else:
                                        # For reverse strand,  take into account stop codon
                                        first_aa_position = int(cds_cm.g2p(motif.location.end-3))
                
                                    last_aa_position = first_aa_position + len(motif_record.seq)
                                except:
                                    continue

                                # Extract the motif sequence and, if it matches the one in the input file, annotate it
                                transcript_sequence = transcript_record.seq[first_aa_position:last_aa_position]
                                if motif_record.seq == transcript_sequence:
                                    annotations = motif_record.annotations
                                    gtf_attributes = get_motif_attributes(annotations)

                                    transcript_rows.append((annotations, [
                                        transcript_id, #seqname
                                        "UniProtKB/Swiss-Prot_Phosphosite", # source
                                        motif_record.annotations.get('feature'), # feature
                                        first_aa_position + 1, # start (1-based)
                                        last_aa_position, # end
                                        ".", # score
                                        ".", # strand
                                        ".", # frame
                                        gtf_attributes # attribute
                                ]))

                    # A match has priority when it gives features. A protein that gets none through it (its entry
                    # has no features, it is an alternative isoform of an entry without a canonical protein, or it
                    # is a piece with no feature inside it) is treated as one without a match: it takes the features
                    # at its position. A protein with one line through its match does not. In the long-read mode
                    # the protein is the ORF, named after the isoform
                    protein_in_table = transcript_id if args.db.upper() == "MYTRANSCRIPTS" else transcript_protein_id
                    if not transcript_rows and protein_in_table in matched_proteins:
                        count_empty_matches[matched_proteins[protein_in_table]] += 1
                        position_skipped = first_residue is None
                        if not position_skipped:
                            transcript_rows = get_rows_by_position(transcript_id, transcript_record, cds_in_order, cds_index, transcript_exons_loc.strand,
                                                                   chrom_domains[transcript_chr], first_base_index[transcript_chr],
                                                                   cds_phase, first_residue)
                        if transcript_rows:
                            empty_matches_by_position.add(transcript_id)
                    # The residue numbers of the features by position come from counting the codons of the CDS.
                    # When the protein of the file does not have one residue per codon, the count cannot be trusted
                    if position_skipped:
                        skipped_transcripts.append([transcript_id, transcript_record.name, len(str(transcript_record.seq).rstrip("*")),
                                                    len(cds_in_order), cds_phase])

                    transcript_rows = drop_transferred_duplicates(transcript_rows)
                    if transcript_id in transcripts_by_position:
                        count_by_position += len(transcript_rows)
                    if transcript_id in empty_matches_by_position:
                        count_rescued[matched_proteins[protein_in_table]] += 1
                        count_rescued_features[matched_proteins[protein_in_table]] += len(transcript_rows)
                    if not args.keep_both_sources:
                        rows_before = len(transcript_rows)
                        transcript_rows = drop_phosphosite_duplicates(transcript_rows)
                        count_both_sources += rows_before - len(transcript_rows)
                    output_file_tsv.writerows(row for annotations, row in transcript_rows)

            if unmatched_proteins:
                logging.info(f"{len(transcripts_by_position)} transcripts whose protein has no match to UniProt got "
                             f"{count_by_position} features by genome position")
            for match in OWN_MATCHES:
                if count_empty_matches[match]:
                    logging.info(f"{count_empty_matches[match]} transcripts have a protein matched to UniProt ({match}) that gets no "
                                 f"features through that match. {count_rescued[match]} of them got {count_rescued_features[match]} "
                                 f"features by genome position")
            if skipped_transcripts:
                logging.warning(f"{len(skipped_transcripts)} transcripts took no UniProt features by genome position, because their "
                                f"protein does not have one residue per codon of their CDS, so the residue numbers cannot be "
                                f"trusted (e.g. {', '.join(row[0] for row in skipped_transcripts[:5])})."
                                + (f" They are listed in {args.output_skipped}" if args.output_skipped else ""))
            if args.db.upper() == "MYTRANSCRIPTS":
                logging.info(f"{count_other_frame} features at the position of an ORF that no database has were left out "
                             f"because they are in another reading frame, with the same residues")
            if not args.keep_both_sources:
                logging.info(f"{count_both_sources} PhosphoSitePlus modifications were left out because Swiss-Prot reports the same "
                             f"modification at the same position (--keep_both_sources writes both)")

        if args.output_skipped:
            with open(args.output_skipped + ".tmp", "w") as output_skipped:
                output_skipped.write("transcript\tprotein\tprotein_residues\tcds_bases\tfirst_codon_phase\n")
                for row in skipped_transcripts:
                    output_skipped.write("\t".join(str(value) for value in row) + "\n")
            os.replace(args.output_skipped + ".tmp", args.output_skipped)

    except Exception as ex:
        logging.error(str(ex))
        traceback.print_exc()
        sys.exit(os.EX_SOFTWARE)

    sys.exit(os.EX_OK)


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
