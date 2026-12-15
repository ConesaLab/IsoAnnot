#!/usr/bin/env python3
"""
Author: Lorena de la Fuente Lorente
Refactored: Carlos Martínez
Modified by: Alessandra Martinez
Modified by: Raúl López

Script that gets the genomic coordinates of uniprot proteins and their features.
"""

import argparse, sys, os, re, logging, csv, itertools, traceback
from operator import itemgetter
from collections import defaultdict
from Bio.SeqIO.FastaIO import SimpleFastaParser
from Bio.SeqFeature import FeatureLocation, CompoundLocation, SeqFeature
from IsoAnnot import openfile, get_consecutive_parts, read_chr_ref_acc, normalize_id, argparse_nullable, UNIPROT_ANCHOR_DEFAULT, UNIPROT_ANCHORS
from CoordinateMapper.CoordinateMapper import CoordinateMapper
from CoordinateMapper.MapPositions import ProteinPosition, ProteinPositionError

# Shortest piece of a UniProt protein that a protein of the run can be matched to (get_fragment_matches)
MIN_FRAGMENT_LENGTH = 30
# Associations that do not come from a cross-reference of UniProt
SEQUENCE_ASSOCIATIONS = ("Sequence", "Fragment")


def get_fasta_sequences(fasta_files, matching_regex, keep_version="False", filter_function=None, reversed=False):
    '''
    Creates a dictionary that stores information from protein fasta files {ID:sequence}

    Args:
        Fasta files (list): uniprot, ensembl and refseq.
        Matching regex (str): regex used to extract sequence IDs.
        keep_version (boolean): keep version of sequence identifier in database
                              (ENSP3423143.1 -> ENSP3423143)
        filter function: function used to filter fasta records.
        reversed (bool): 
    
    Returns: 
        output results (dict): {ID:sequence}
    '''
    if reversed:
        output_results = defaultdict(list)
    else:
        output_results = {}

    # Regex used to capture sequence IDs
    capture_regex = re.compile(matching_regex)

    for fasta_file in fasta_files:
        logging.info(f"Reading fasta file {fasta_file}...\n")
        with openfile(fasta_file, "rt") as read_handler:
            for record in SimpleFastaParser(read_handler):
                # Filter record if function provided TODO??
                if filter_function and not filter_function(record[0]):
                    continue

                # Extract name from the FASTA identifier
                # Regex must contain only one group
                id_name = capture_regex.match(record[0]).group(1) 
                # normalize_id keeps mytranscripts ORF IDs whole: split(".") turned PB.1.1 and PB.1.2 into one PB key
                if keep_version.upper()=="FALSE":
                    id_name = normalize_id(id_name)

                if not reversed:
                    output_results[id_name] = record[1]
                else:
                    output_results[record[1]].append(id_name)

    return(output_results)


def protein_match(seq1, seq2, max_mismatches=3):
    """
    Pairwise alignment of protein sequences allowing no 
    gaps and a maximum number of mismatches.

    Args:
        seq1 (str): protein sequence 1
        seq2 (str): protein sequence 2
        max_mismatches (int): maximum number of mismatches allowed

    Returns:
        Boolean indicating if sequences match
    """
    mismatch = 0

    if seq1 == None or seq2 == None:
        return False

    else: 
        if len(seq1) == len(seq2):
            for i in range(0, len(seq1)):
                if seq1[i] != seq2[i]:
                    mismatch +=1
            
            if mismatch <= max_mismatches:
                return True
        else:
            return False


def get_sequence_anchors(uniprot_proteins, annotation_proteins):
    """
    Finds the proteins of an annotation that have exactly the sequence of a UniProt entry or of one of its
    isoforms. They can place the features of the entry on the genome without a cross-reference of UniProt,
    which only exist for Ensembl and RefSeq.

    Args:
        uniprot_proteins (dict): {UniProt ID or isoform ID (P26378-2): sequence}
        annotation_proteins (dict): {protein ID: sequence}

    Returns:
        sequence_anchors (dict): {UniProt ID: [protein IDs]}
    """
    proteins_by_sequence = defaultdict(list)
    for protein_id, sequence in annotation_proteins.items():
        proteins_by_sequence[sequence].append(protein_id)

    sequence_anchors = {}
    for uniprot_isoform, sequence in uniprot_proteins.items():
        uniprot_id = uniprot_isoform.split("-")[0]
        for protein_id in proteins_by_sequence.get(sequence, []):
            if protein_id not in sequence_anchors.setdefault(uniprot_id, []):
                sequence_anchors[uniprot_id].append(protein_id)

    return(sequence_anchors)


def associate_by_sequence(output_dict, uniprot_id, anchor_id, proteins_associations):
    """
    Associates a UniProt entry to a protein that has exactly the sequence of the entry or of one of its isoforms.
    """
    output_dict['ids_with_match'].add(uniprot_id)
    output_dict['associations'][uniprot_id]['Sequence']['proteins'].append(anchor_id)
    output_dict['associations'][uniprot_id]['Sequence']['transcripts'].append("NA")
    # Same rule as for the cross-references: a protein within 3 mismatches of the canonical sequence places
    # the features itself. Marking every protein that is identical to another isoform as alternative lost
    # the features of the exons it does not share with the canonical one
    if not protein_match(proteins_associations.get(uniprot_id), proteins_associations.get(anchor_id)):
        output_dict['alternative'].add((uniprot_id, anchor_id))


def get_associated_proteins(uniprot_associations, databases=None):
    """
    {protein ID: [UniProt IDs]} of the proteins associated to a UniProt entry.

    :param databases: only the associations of these kinds (SEQUENCE_ASSOCIATIONS). By default, the ones that
                      come from a cross-reference of UniProt.
    """
    associated = defaultdict(list)
    for uniprot_id, item_dbs in uniprot_associations['associations'].items():
        for db_id, db_data in item_dbs.items():
            if (db_id in databases) if databases else (db_id not in SEQUENCE_ASSOCIATIONS):
                for protein_id in db_data["proteins"]:
                    if uniprot_id not in associated[protein_id]:
                        associated[protein_id].append(uniprot_id)

    return(associated)


def get_main_uniprot_ids(fasta_files):
    """
    UniProt IDs of the main sequence of each protein of the proteome: the records that are not an isoform of
    another one. A reference proteome of UniProt has the isoforms in its additional file, as P26378-2 or as an
    unreviewed entry whose description starts with "Isoform of <UniProt ID>,".
    """
    main_ids = set()
    for fasta_file in fasta_files:
        with openfile(fasta_file, "rt") as read_handler:
            for title, sequence in SimpleFastaParser(read_handler):
                uniprot_id = title.split("|")[1] if title.count("|") >= 2 else title.split()[0]
                description = title.split(None, 1)[1] if len(title.split(None, 1)) > 1 else ""
                if "-" not in uniprot_id and not description.startswith("Isoform of "):
                    main_ids.add(uniprot_id)

    return(main_ids)


def get_fragment_matches(uniprot_proteins, candidate_proteins, main_ids):
    """
    Finds the proteins that are an exact piece of the main sequence of a UniProt protein: no mismatches, and a
    part of the UniProt protein missing at the start, at the end or both. The first residue of the protein is
    not compared, because it can be an M or an X written by convention where UniProt has another residue. A
    protein that contains a whole UniProt sequence is not a piece of it. The isoforms are not used: the
    features of a protein are the ones of its main sequence, at the positions of that sequence.

    The first MIN_FRAGMENT_LENGTH residues of each candidate (after the first one) are indexed, and each
    UniProt sequence is read once, so the time does not grow with the number of pairs.

    Args:
        uniprot_proteins (dict): {UniProt ID or isoform ID: sequence}
        candidate_proteins (dict): {protein ID: sequence}
        main_ids (set): UniProt IDs of the main sequences (get_main_uniprot_ids)

    Returns:
        fragments (dict): {protein ID: (UniProt ID, position of the first residue of the protein in the
                          UniProt sequence, 0-based)} of the proteins found at one place of one entry
        ambiguous (dict): {protein ID: [(UniProt ID, position)]} of the proteins found at several places
    """
    candidates_by_start = defaultdict(list)
    for protein_id, sequence in candidate_proteins.items():
        if len(sequence) - 1 >= MIN_FRAGMENT_LENGTH:
            candidates_by_start[sequence[1:MIN_FRAGMENT_LENGTH + 1]].append(protein_id)

    places = defaultdict(list)
    if candidates_by_start:
        for uniprot_id, uniprot_sequence in uniprot_proteins.items():
            if uniprot_id not in main_ids:
                continue
            # From 1: the first residue of the protein has to be a position of the UniProt sequence
            for position in range(1, len(uniprot_sequence) - MIN_FRAGMENT_LENGTH + 1):
                for protein_id in candidates_by_start.get(uniprot_sequence[position:position + MIN_FRAGMENT_LENGTH], ()):
                    if uniprot_sequence.startswith(candidate_proteins[protein_id][1:], position):
                        places[protein_id].append((uniprot_id, position - 1))

    fragments = {protein_id: found[0] for protein_id, found in places.items() if len(found) == 1}
    ambiguous = {protein_id: sorted(found) for protein_id, found in places.items() if len(found) > 1}

    return(fragments, ambiguous)


def get_fragment_row(fragment, feature_type, desc, start, end, source, uniprot_id, uniprot_sequence, modification=""):
    """
    Row of the domain file for a feature of a UniProt entry placed through a protein that is a piece of its
    sequence. The feature has to lie entirely inside the piece: a feature cut by its border is left out, not
    shortened. The row has two more columns than the others: the modification (empty for Swiss-Prot) and
    "fragment:<UniProt ID>", which uniprotPhosphosite_annotation.py writes in the Desc of the GFF3.

    Args:
        fragment (dict): the CDS of the protein ("cds"), its genomic positions in the order of the protein
                         ("positions"), the position of its first residue in the UniProt sequence ("offset")
                         and the piece of the UniProt sequence it has, 0-based and half-open ("start", "end")
        start, end (int): position of the feature in the UniProt sequence, 0-based and half-open

    Returns:
        the row, or None when the feature is not inside the piece
    """
    if start < fragment["start"] or end > fragment["end"] or start >= end:
        return None

    cds = fragment["cds"]
    feature_positions = fragment["positions"][(start - fragment["offset"]) * 3:(end - fragment["offset"]) * 3]
    parts = [(part[0] + 1, part[-1] + 1) for part in get_consecutive_parts(feature_positions)]

    return([feature_type, desc, cds.id, {1: "+", -1: "-"}.get(cds.location.strand, None),
            parts[0][0], parts[-1][1],
            ",".join(str(part_start) for part_start, part_end in parts),
            ",".join(str(part_end) for part_start, part_end in parts),
            end - start, len(feature_positions), uniprot_sequence[start:end], source, uniprot_id,
            cds.qualifiers['ref'], modification, f"fragment:{uniprot_id}"])


def write_protein_matches(filename, run_proteins, linked_proteins, linked_twins, identical_proteins, fragments, ambiguous_fragments,
                          isoform_only=()):
    """
    Writes the table that says how each protein of the run was matched to UniProt: by the cross-references
    (id), by identical sequence (sequence), as an exact piece of one UniProt protein (fragment, with the
    residues of the UniProt protein that it has), as a piece found at several places (several_fragments,
    which places no features) or not at all (none). The proteins of isoform_only are matched by the
    cross-references to an alternative isoform that gives them no features (id_isoform).
    uniprotPhosphosite_annotation.py gives the features at their position to the proteins with id or
    id_isoform that get none through the match.
    """
    with open(filename + ".tmp", "w") as output_match:
        output_match.write("protein\tmatch\tuniprot\tuniprot_residues\n")
        for protein_id, sequence in run_proteins.items():
            residues = "NA"
            if protein_id in linked_proteins or protein_id in linked_twins:
                match, uniprot_ids = "id", linked_proteins.get(protein_id) or linked_twins[protein_id]
                if protein_id in isoform_only:
                    match = "id_isoform"
            elif protein_id in identical_proteins:
                match, uniprot_ids = "sequence", identical_proteins[protein_id]
            elif protein_id in fragments:
                uniprot_id, offset = fragments[protein_id]
                match, uniprot_ids, residues = "fragment", [uniprot_id], f"{offset + 1}-{offset + len(sequence)}"
            elif protein_id in ambiguous_fragments:
                match, uniprot_ids = "several_fragments", [uniprot_id for uniprot_id, offset in ambiguous_fragments[protein_id]]
                residues = ",".join(f"{offset + 1}-{offset + len(sequence)}" for uniprot_id, offset in ambiguous_fragments[protein_id])
            else:
                match, uniprot_ids = "none", ["NA"]
            output_match.write(f"{protein_id}\t{match}\t{','.join(uniprot_ids)}\t{residues}\n")
    os.replace(filename + ".tmp", filename)


def get_uniprot_associations(uniprot_file, proteins_associations, valid_features, sequence_anchors=None, use_links=True, extra_entries=()):
    '''
    Reads Uniprot Parsed file and gets the information regarding protein features an associations to other databases.

    Args:
        uniprot_file (str)
        proteins_associations (dict): dictionary {ID:sequence} with the proteins we want to inspect.
        valid_features (list): protein features we are interested in. 
        sequence_anchors (dict): {UniProt ID: [protein IDs]} of get_sequence_anchors, associated without a cross-reference.
        use_links (bool): associate the Ensembl and RefSeq proteins that UniProt cross-references.
        extra_entries (set): UniProt IDs whose features are read also when no protein is associated to them
                             here, because the later tiers can associate one.

    Returns:
        output_dict (dict): 
    '''
    output_dict = {
        "associations": defaultdict(lambda: defaultdict(lambda : {"transcripts": [], "proteins": []})),
        "features": defaultdict(list),
        "ids_all": set([]),
        "ids_with_database": set([]),
        "ids_with_match": set([]),
        "alternative": set([]),
    }

    # Define the positions in the parsed uniprot file for the fields:
    # [referenceID, referenceTranscriptID]
    databases_indexes = {
        "RefSeq": [4, 5],
        "Ensembl": [5, 4],
        "EnsemblPlants": [5, 4],
        "EnsemblMetazoa": [5, 4]
    }

    # (UniProt ID, protein ID) associated by sequence, so that a cross-reference does not add them again
    anchored_by_sequence = set()

    logging.info(f"Analyzing uniprot data {uniprot_file}")

    with openfile(uniprot_file, "rt") as read_handler:
        tsv_reader = csv.reader(read_handler, delimiter="\t")
        # Row structure might be different depending on the row type and database 
        # But some fields are always the same
        for row in tsv_reader:
            uniprot_id, taxa_id_row, row_type, db_or_class, start_pos, end_pos = row[:6]  

            # First row of the entry: the anchors by sequence go in before its feature rows are read
            if sequence_anchors and uniprot_id not in output_dict['ids_all']:
                for anchor_id in sequence_anchors.get(uniprot_id, []):
                    associate_by_sequence(output_dict, uniprot_id, anchor_id, proteins_associations)
                    anchored_by_sequence.add((uniprot_id, anchor_id))

            output_dict['ids_all'].add(uniprot_id)
            row_desc = row[6] if row[6:] else "NA"
            
            # Rows containing a database association (DR) with Ensembl/Refseq
            if row_type == "DR" and  db_or_class in databases_indexes:
                # Get protein and transcript IDs in those databases
                refID, refTransID = itemgetter(*databases_indexes.get(db_or_class))(row)
                output_dict['ids_with_database'].add(uniprot_id)
                uniprot_isoform = ""

                if db_or_class == "RefSeq":
                    if ". [" in refTransID:
                        uniprot_isoform = refTransID.split(". [")[1].strip("]")
                        refTransID = refTransID.split(". [")[0]
                    refID = refID.split(".")[0]
                    refTransID = refTransID.split(".")[0] 

                if db_or_class == "EnsemblPlants": #keep version
                    # refID = refID.split(".")[0]
                    # refTransID = refTransID.split(".")[0] 
                    refGeneID = row[-1] 
                    if ". [" in refGeneID:
                        uniprot_isoform = refGeneID.split(". [")[1].strip("]")

                if db_or_class == "Ensembl" or  db_or_class == "EnsemblMetazoa":
                    refID = refID.split(".")[0]
                    refTransID = refTransID.split(".")[0] 
                    refGeneID = row[-1] 
                    if ". [" in refGeneID:
                        uniprot_isoform = refGeneID.split(". [")[1].strip("]")

                if len(uniprot_isoform) == 0:
                    uniprot_isoform = uniprot_id

                # Keep the association if the UniprotKB protein matches the protein 
                # encoded by the associated Ensembl/RefSeq transcript
                # allowing a maximum of 3 mismatches 
                if use_links and refID in proteins_associations and (uniprot_id, refID) not in anchored_by_sequence:
                    if protein_match(proteins_associations.get(uniprot_isoform), proteins_associations.get(refID)):
                        output_dict['ids_with_match'].add(uniprot_id)
                        output_dict['associations'][uniprot_id][db_or_class]['proteins'].append(refID)
                        output_dict['associations'][uniprot_id][db_or_class]['transcripts'].append(refTransID)
                        # The features are numbered on the canonical sequence, so they cannot be placed
                        # through a protein that only matches an alternative isoform
                        if not protein_match(proteins_associations.get(uniprot_id), proteins_associations.get(refID)):
                            output_dict['alternative'].add((uniprot_id, refID))
                    # canonical isoforms : have their version number in uniprot parsed file, but not in the fasta file
                    # eg: P26378-6
                    elif protein_match(proteins_associations.get(uniprot_id), proteins_associations.get(refID)):
                        output_dict['ids_with_match'].add(uniprot_id)
                        output_dict['associations'][uniprot_id][db_or_class]['proteins'].append(refID)
                        output_dict['associations'][uniprot_id][db_or_class]['transcripts'].append(refTransID)
            # For rows containing a protein FEATURE
            if row_type == "FT" and (uniprot_id in output_dict["ids_with_match"] or uniprot_id in extra_entries) and \
                (valid_features is None or db_or_class in valid_features) and start_pos.isdigit() and end_pos.isdigit():
                feature_instance = SeqFeature(FeatureLocation(int(start_pos), int(end_pos)),
                                                type=db_or_class,
                                                id=uniprot_id,
                                                qualifiers={"desc": row_desc})
                output_dict['features'][uniprot_id].append(feature_instance)
    
    return(output_dict)


def get_cds_from_gtf(gtf_file, chrom_ref={}, biomart_host = "", protein_ids=None):
    '''
    Gets CDS coordinates from GTF files 

    Args:
        gtf_file (str): Ensembl or Refseq.
        match_file (str): chromosome accession file needed for Refseq database.
        protein_ids: IDs of the protein FASTA of an annotation that is not Ensembl or RefSeq. Each CDS line
                     goes to its protein_id or, if the FASTA does not have it, to its transcript_id (SQANTI3
                     names the ORF after its transcript), and the IDs are kept whole (PB.1.1).

    Returns:
        feature_cds (dict): 
    '''
    logging.info(f"Reading GTF file {gtf_file}")

    protein_cds = defaultdict(list)
    feature_cds = {}
    strand_conversion = {"+": 1, "-": -1}
    
    with open(gtf_file, "r") as gtf_content:
        for line in gtf_content:
            if line[0] != "#":
                if line.split("\t")[2]=="CDS":
                    if protein_ids is not None:
                        line_ids = [line.split(attribute)[1].split(";")[0].replace('"', '').strip()
                                    for attribute in ("protein_id", "transcript_id") if attribute in line]
                        protein_id = next((line_id for line_id in line_ids if line_id in protein_ids), None)
                        if protein_id is None:
                            continue
                    else:
                        try:
                            protein_id = line.split("protein_id")[1].split(";")[0].replace('"', '').strip()
                        except IndexError:
                            continue
                    if "." in protein_id and chrom_ref and "plants" not in biomart_host and protein_ids is None:
                        protein_version = protein_id.split(".")[1]
                        protein_id = protein_id.split(".")[0]

                    chr = line.split("\t")[0]
                    chr_name = chrom_ref.get(chr, chr)
                    strand = line.split("\t")[6]
                    biopython_strand = strand_conversion.get(strand, strand)
                    start=int(line.split("\t")[3])
                    end=int(line.split("\t")[4])
                    seq_record = SeqFeature(FeatureLocation(start -1, end,
                                                biopython_strand), id=chr_name)
                    protein_cds[protein_id].append(seq_record)

    for protein_id, feature_list in protein_cds.items():
        location_list =  [feature.location for feature in feature_list] 

        # CompoundLocation does not accept less than 2 parts
        if len(location_list) > 1:
            location_object = CompoundLocation(location_list)
        else:
            location_object = location_list.pop()

        feature_cds[protein_id] = SeqFeature(location_object, type="CDS",
                                             id=feature_list[0].id, qualifiers={"ref": protein_id})
                                            # id = chr

    return(feature_cds)


def remove_stop_codon(cds):
    """
    Returns the CDS without its last codon. Ensembl and RefSeq GTFs leave the stop codon out of the CDS,
    but SQANTI3 and GFF3-derived annotations include it, and then the CDS is one codon longer than the protein.
    """
    strand = cds.location.strand
    positions = sorted(cds.location)
    positions = positions[3:] if strand == -1 else positions[:-3]
    parts = [FeatureLocation(part[0], part[-1] + 1, strand) for part in get_consecutive_parts(positions)]

    return(SeqFeature(sum(parts), type="CDS", id=cds.id, qualifiers=cds.qualifiers))


def get_phosphosite_modifications(filename):
    '''
    Parses Phosphosite files and creates a dictionary with information about protein modifications

    Args:
        filename (str)

    Returns:
        modifications_dict (dict)
    '''
    modifications_dict = defaultdict(list)
    capture_regex = re.compile(r"(\D+)(\d+)\-(.+)")

    mod_to_feature = {
        "ga": "CARBOHYD",
        "gl": "CARBOHYD"
    }

    mod_to_desc = {
        "ga": "O-linked (GalNAc...)",
        "gl": "O-linked (GlcNAc)",
        "sm": "Sumoylation",
        "ub": "Ubiquitination",
        "me": "methyl",
        "m1": "methyl",
        "m2": "dimethyl",
        "m3": "trimethyl",
        "p": "phospho",
        "ac": "acetyl"
    }

    aa_to_name = {"C": "cysteine", "D": "aspartate", "S": "serine", "Q": "glutamine", "K": "lysine",
                  "I": "isoleucine", "P": "proline", "T": "threonine", "F": "phenylalanine", "N": "asparagine",
                  "G": "glycine", "H": "histidine", "L": "leucine", "R": "arginine", "W": "tryptophan",
                  "A": "alanine", "V": "valine", "E": "glutamate", "Y": "tyrosine", "M": "methionine"}

    with openfile(filename, "rt") as read_handler:
        tsv_reader = csv.reader(itertools.islice(read_handler, 4, None), delimiter="\t")
        # Get modification information
        for phosphosite_row in tsv_reader:
            uniprot_id = phosphosite_row[2]
            phospho_mod = phosphosite_row[4]
            (motif, aa_position, mod_type) = capture_regex.match(phospho_mod).group(1, 2, 3)
            desc = mod_to_desc.get(mod_type, "")

            if mod_type in ["p", "m1", "m2", "m3", "m", "ac"]:
                desc += aa_to_name.get(motif)

            # Dictionary {proteinID:[list_of_modifications]}
            modifications_dict[uniprot_id].append({"motif": motif,
                                                   "modification": mod_type,
                                                   "aa_position": aa_position,
                                                   "feature": mod_to_feature.get(mod_type, "MOD_RES"),
                                                   "desc": desc,
                                                   "mod": phospho_mod})

    return(modifications_dict)


def split_isoform_cds(uniprot_id, cds_list, alternative):
    """
    Separates the CDSs of a UniProt entry into the ones of its canonical sequence and the ones of its
    alternative isoforms. UniProt numbers the features on the canonical sequence, so only the canonical
    CDSs can place them on the genome.

    Returns:
        -canonical_cds (list): CDSs of the proteins that match the canonical sequence
        -alternative_cds (list): (CDS, {genomic position: position in the CDS}) of the other proteins
    """
    canonical_cds, alternative_cds = [], []

    for cds in cds_list:
        if (uniprot_id, cds.qualifiers['ref']) in alternative:
            cds_positions = sorted(list(cds.location), reverse=int(cds.location.strand or 0) < 0)
            alternative_cds.append((cds, {gpos: cpos for cpos, gpos in enumerate(cds_positions)}))
        else:
            canonical_cds.append(cds)

    return(canonical_cds, alternative_cds)


def get_isoforms_without_canonical(uniprot_id, canonical_cds, alternative_cds, rescued):
    """
    Proteins of the alternative isoforms of an entry that get no features, because no protein that they can
    use has the canonical sequence. A protein associated by a cross-reference only uses the canonical
    proteins associated by a cross-reference (see rescued in main).
    """
    linked_canonical = [cds for cds in canonical_cds if (uniprot_id, cds.qualifiers['ref']) not in rescued]

    return([cds.qualifiers['ref'] for cds, cds_index in alternative_cds
            if not (canonical_cds if (uniprot_id, cds.qualifiers['ref']) in rescued else linked_canonical)])


def feature_in_alternative_cds(feature_positions, cds_index, phase=0):
    """
    Checks if an alternative isoform has a feature placed through the canonical CDS: its codons have to
    be in the CDS of the isoform, one after the other and in the same reading frame.

    Args:
        feature_positions (list): genomic positions of the feature, in the order of the canonical CDS
        cds_index (dict): {genomic position: position in the CDS} of the alternative isoform
        phase (int): bases of the CDS before its first complete codon (1 or 2 when it starts inside a codon)
    """
    first_position = cds_index.get(feature_positions[0])
    if first_position is None or (first_position - phase) % 3 != 0:
        return False

    return all(cds_index.get(gpos) == first_position + offset for offset, gpos in enumerate(feature_positions))


def main():
    try:
        parser = argparse.ArgumentParser(description="UniprotPhosphosite GenomicCoordinates")
        parser.add_argument("--uniprot_fasta", nargs="+", required=True)
        parser.add_argument("--refseq_fasta", nargs="*", required=False, default=[])
        parser.add_argument("--ensembl_fasta", nargs="*", required=False, default=[])
        parser.add_argument("--extra_fasta", nargs="*", required=False, default=[],
                            help="Protein FASTA of annotations that are not Ensembl or RefSeq (the user's own annotation, the ORFs of "
                                 "SQANTI3). UniProt has no cross-references to them, so they are always associated by sequence")
        parser.add_argument("--extra_gtf", nargs="*", required=False, default=[],
                            help="GTF with the CDS of each --extra_fasta, in the same order. The CDS lines carry the FASTA ID "
                                 "as protein_id or as transcript_id")
        parser.add_argument("--anchor", choices=UNIPROT_ANCHORS, default=UNIPROT_ANCHOR_DEFAULT,
                            help="How the Ensembl and RefSeq proteins are associated to UniProt entries: by the cross-references "
                                 "of UniProt (links), by identical sequence (sequence), or in tiers (" + UNIPROT_ANCHOR_DEFAULT + "): the cross-references, "
                                 "then the identical sequence for the proteins without one, then the proteins that are an exact "
                                 "piece of a UniProt protein (default: %(default)s)")
        parser.add_argument("--output_protein", required=True)
        parser.add_argument("--output_domain", required=True)
        parser.add_argument("--output_match", required=False, default=None,
                            help="Table with the match of every protein of the run to UniProt: id, sequence, fragment, "
                                 "several_fragments or none")
        parser.add_argument("--phosphosite_files", nargs="*", default=[],
                            help="Tables of PhosphoSitePlus (https://www.phosphosite.org), plain or gzipped. Without them "
                                 "only the UniProt features are written")
        parser.add_argument("--uniprot_parsed", required=True)
        parser.add_argument("--uniprot_valid_features", 
                            default=["ACT_SITE", "BINDING", "CARBOHYD", "COILED", "COMPBIAS", "CROSSLNK",
                                     "DISULFID", "DNA_BIND", "INTRAMEM", "LIPID", "METAL", "MOD_RES", "MOTIF",
                                     "REGION", "SITE", "TRANSMEM", "ZN_FING"])
                           
        # Any of them can come empty from the rule, when the run does not use that database
        parser.add_argument("--refseq_gtf", required=False, nargs="?", default=None, type=argparse_nullable)
        parser.add_argument("--ensembl_gtf", required=False, nargs="?", default=None, type=argparse_nullable)
        parser.add_argument("--chr_ref", required=False, nargs="?", default=None, type=argparse_nullable)
        parser.add_argument('--biomart_host', nargs="?", const="https://www.ensembl.org")

        args = parser.parse_args()

        if "plants" not in args.biomart_host:
            keep_version_ensembl = "FALSE"
            keep_version_refseq = "FALSE"
        else:
            keep_version_ensembl = "TRUE" #In EnsemblPlants version differenciates different transcripts
            keep_version_refseq = "FALSE"

        if len(args.extra_fasta) != len(args.extra_gtf):
            raise ValueError(f"--extra_fasta has {len(args.extra_fasta)} files and --extra_gtf has {len(args.extra_gtf)}: "
                             f"each protein FASTA needs the GTF with its CDS")
        if not (args.ensembl_fasta or args.refseq_fasta or args.extra_fasta):
            raise ValueError("No protein FASTA was given (--ensembl_fasta, --refseq_fasta or --extra_fasta), so the "
                             "UniProt features cannot be placed on the genome")
        # The RefSeq GTF has NCBI chromosome names, which only the table can translate
        if args.refseq_gtf and not args.chr_ref:
            raise ValueError("--refseq_gtf needs the chromosome accession table of NCBI (--chr_ref)")

        # Refseq chromosomes. Without the table the names are used as they come
        refseqChrom = read_chr_ref_acc(args.chr_ref, target_db="ensembl")
        if args.chr_ref:
            logging.info(f"Reading chr accession table {args.chr_ref}")
            logging.info(f"chr_conversion loaded with {len(refseqChrom)} entries")

        # Compile 3 databases in one dictionary containing protein identifiers and the sequence.
        uniprot_proteins = get_fasta_sequences(fasta_files=args.uniprot_fasta,
                                                 matching_regex=".*?\\|(.*?)\\|",
                                                 keep_version="FALSE")
        logging.info(f"Len of uniprot proteins: {len(uniprot_proteins)}")

        refseq_proteins = get_fasta_sequences(fasta_files=args.refseq_fasta,
                                                matching_regex="(.*?)\\.?\\s",
                                                keep_version=keep_version_refseq)
        logging.info(f"Len of refseq proteins: {len(refseq_proteins)}")

        ensembl_proteins = get_fasta_sequences(fasta_files=args.ensembl_fasta,
                                                 matching_regex="(.*?)\\.?\\s",
                                                 keep_version=keep_version_ensembl) 
        logging.info(f"Len of ensembl proteins: {len(ensembl_proteins)}")

        # SQANTI3 ends its ORFs with "*"
        extra_proteins = {protein_id: sequence.rstrip("*") for protein_id, sequence in
                          get_fasta_sequences(fasta_files=args.extra_fasta, matching_regex="(\\S+)", keep_version="TRUE").items()}
        if args.extra_fasta:
            logging.info(f"Len of extra proteins: {len(extra_proteins)}")
            shared_ids = set(extra_proteins) & (set(refseq_proteins) | set(ensembl_proteins))
            if shared_ids:
                logging.warning(f"{len(shared_ids)} proteins of --extra_fasta have the ID of an Ensembl or RefSeq protein, which is "
                                f"the one used (e.g. {', '.join(sorted(shared_ids)[:5])})")

        proteins_dict = {**uniprot_proteins, **extra_proteins, **refseq_proteins, **ensembl_proteins}

        # The extra proteins are associated by sequence in every case, Ensembl and RefSeq ones when asked
        sequence_proteins = dict(extra_proteins)
        if args.anchor != "links":
            sequence_proteins.update({**refseq_proteins, **ensembl_proteins})
        sequence_anchors = None
        if sequence_proteins:
            sequence_anchors = get_sequence_anchors(uniprot_proteins, sequence_proteins)
            logging.info(f"UniProt entries with a protein of the same sequence: {len(sequence_anchors)}")

        # In tiers, the association by sequence comes after the cross-references of every entry are known. The
        # proteins that can be associated by sequence are found first, so that the features of their entries are read
        in_tiers = args.anchor == UNIPROT_ANCHOR_DEFAULT
        run_proteins = {**extra_proteins, **refseq_proteins, **ensembl_proteins}
        fragments, ambiguous_fragments, later_entries = {}, {}, set()
        if in_tiers:
            identical_proteins = set(anchor_id for anchor_ids in (sequence_anchors or {}).values() for anchor_id in anchor_ids)
            fragments, ambiguous_fragments = get_fragment_matches(uniprot_proteins, {protein_id: sequence for protein_id, sequence in run_proteins.items()
                                                                                    if protein_id not in identical_proteins},
                                                                  get_main_uniprot_ids(args.uniprot_fasta))
            later_entries = set(sequence_anchors or {}) | set(uniprot_id for uniprot_id, offset in fragments.values())

        # Get links to other databases.
        uniprot_associations = get_uniprot_associations(uniprot_file=args.uniprot_parsed,
                                                        proteins_associations=proteins_dict,
                                                        valid_features=args.uniprot_valid_features,
                                                        sequence_anchors=None if in_tiers else sequence_anchors,
                                                        use_links=args.anchor != "sequence",
                                                        extra_entries=later_entries)

        linked_proteins = get_associated_proteins(uniprot_associations)
        # The extra proteins (ORFs, custom annotation) have no ID that UniProt can list. They are matched by ID
        # when an Ensembl or RefSeq protein with their sequence is: they get the features placed through it
        linked_by_sequence = defaultdict(list)
        for protein_id, uniprot_ids in linked_proteins.items():
            linked_by_sequence[proteins_dict.get(protein_id)].extend(uniprot_ids)
        linked_twins = {protein_id: sorted(set(linked_by_sequence[sequence])) for protein_id, sequence in extra_proteins.items()
                        if protein_id not in linked_proteins and sequence in linked_by_sequence}
        # (UniProt ID, protein ID) associated by sequence after the cross-references. A protein associated by a
        # cross-reference does not use them, so that its features are the ones of --anchor links
        rescued = set()
        if in_tiers:
            unmatched = {protein_id: sequence for protein_id, sequence in run_proteins.items()
                         if protein_id not in linked_proteins and protein_id not in linked_twins}
            # Tier 2: the proteins with no match by ID that have exactly the sequence of an entry or of an isoform
            for uniprot_id, anchor_ids in (sequence_anchors or {}).items():
                for anchor_id in anchor_ids:
                    if anchor_id in unmatched:
                        associate_by_sequence(uniprot_associations, uniprot_id, anchor_id, proteins_dict)
                        rescued.add((uniprot_id, anchor_id))
            # Tier 3: the rest, when they are an exact piece of one UniProt protein
            fragments = {protein_id: place for protein_id, place in fragments.items() if protein_id in unmatched}
            ambiguous_fragments = {protein_id: places for protein_id, places in ambiguous_fragments.items() if protein_id in unmatched}
            for protein_id, (uniprot_id, offset) in fragments.items():
                uniprot_associations['associations'][uniprot_id]['Fragment']['proteins'].append(protein_id)
                uniprot_associations['associations'][uniprot_id]['Fragment']['transcripts'].append("NA")
            uniprot_associations['features'] = {uniprot_id: features for uniprot_id, features in uniprot_associations['features'].items()
                                                if uniprot_id in uniprot_associations['associations']}
            logging.info(f"Proteins matched to UniProt by ID: {len(linked_proteins) + len(linked_twins)}, by identical sequence: "
                         f"{len(set(anchor_id for uniprot_id, anchor_id in rescued))}, as an exact piece of a UniProt protein: {len(fragments)}")
            if ambiguous_fragments:
                logging.warning(f"{len(ambiguous_fragments)} proteins are an exact piece of several UniProt proteins, or of one at "
                                f"several places, so no features were placed through them (e.g. {', '.join(sorted(ambiguous_fragments)[:5])})."
                                + (f" They are listed as several_fragments in {args.output_match}" if args.output_match else ""))
        logging.info(f"Len of uniprot associations: {len(uniprot_associations['associations'])}")
        logging.info(f"Len of uniprot features: {len(uniprot_associations['features'])}")

        # TODO: write a "match" and "noMatch" files if required

        # Get CDS information from databases
        # TODO: make this handler more general
        cds_ensembl = get_cds_from_gtf(args.ensembl_gtf, biomart_host=args.biomart_host) if args.ensembl_gtf else {}

        cds_refseq={}
        if args.refseq_gtf:
            cds_refseq = get_cds_from_gtf(args.refseq_gtf,
                                        chrom_ref=refseqChrom)  

        cds_extra = {}
        for gtf_file in args.extra_gtf:
            cds_extra.update(get_cds_from_gtf(gtf_file, chrom_ref=refseqChrom, protein_ids=extra_proteins))
        for protein_id, protein_cds in cds_extra.items():
            if len(protein_cds) == len(extra_proteins[protein_id]) * 3 + 3:
                cds_extra[protein_id] = remove_stop_codon(protein_cds)

        # A table that does not know the chromosomes of the GTFs leaves their proteins without features
        if args.chr_ref and (args.refseq_gtf or args.extra_gtf):
            refseqChrom.check_unmapped("uniprotPhosphosite_genomicCoordinates.py")
    
        logging.info(f"Len of ensembl CDS: {len(cds_ensembl)}")
        logging.info(f"Len of refseq CDS: {len(cds_refseq)}")
        if args.extra_gtf:
            logging.info(f"Len of extra CDS: {len(cds_extra)}")
        
        gtf_cds = {**cds_extra, **cds_ensembl, **cds_refseq}

        uniprot_cds = defaultdict(list)
        # CDSs of the proteins that are a piece of the entry. They only place the features inside the piece
        fragment_cds = defaultdict(list)
        entry_fragments = {}

        def _get_entry_fragments(uniprot_id):
            """The proteins that are a piece of the entry, as get_fragment_row takes them."""
            if uniprot_id not in entry_fragments:
                entry_fragments[uniprot_id] = []
                for cds in fragment_cds.get(uniprot_id, []):
                    protein_sequence = proteins_dict[cds.qualifiers['ref']]
                    offset = fragments[cds.qualifiers['ref']][1]
                    # The first residue is in the piece only when UniProt has the same one there
                    same_first_residue = protein_sequence[0] == proteins_dict[uniprot_id][offset]
                    entry_fragments[uniprot_id].append({
                        "cds": cds, "offset": offset,
                        "positions": sorted(list(cds.location), reverse=int(cds.location.strand or 0) < 0),
                        "start": offset if same_first_residue else offset + 1,
                        "end": offset + len(protein_sequence)})
            return entry_fragments[uniprot_id]
        # Proteins of alternative isoforms that get no feature, because no protein has the canonical sequence
        isoforms_without_canonical = set()

        strand_back_conversion = {1: "+", -1: "-"}
	
        def _retrieve_parts_positions(feature_gstart, feature_gend, exon_list):
            '''
            For a specific feature of a protein, it gets all the genomic 
            positions that, when translated, give rise to aminoacids are part 
            of the feature.

            Args:
                Protein_start (int): genomic start position of protein feature
                Protein_end (int): genomic end position of protein feature
                Exon_list (list): list of genomic positions that are part of 
                                  CDS.
            Returns:
                output_dict (dict): dictionary with genomic start and end
                genomic positions of the feature and its length.
            '''
            # Back to 1-based coordinates
            feature_gstart += 1 
            exon_list = [i+1 for i in exon_list]

            # Get genomic positions of the protein feature
            domain_gpos = sorted([feature_gstart, feature_gend])
            domain_gpos = set(range(domain_gpos[0], domain_gpos[1] + 1))

            # Intersection with mapper exon list
            common_pos = domain_gpos & set(exon_list)

            output_dict = {
                "start": [],
                "end": [],
                "len": 0
            }

            for loc_range in get_consecutive_parts(common_pos):
                output_dict["start"].append(loc_range[0])
                output_dict["end"].append(loc_range[-1])
                output_dict["len"] += loc_range[-1] - loc_range[0] + 1

            return output_dict


        with open(args.output_protein, "w") as output_protein:

            # OUTPUT 1: Protein file stores protein level information
            output_protein_tsv = csv.writer(output_protein, delimiter="\t")

            # Search associated protein and CDS in GTF files
            for uniprot_id, item_dbs in uniprot_associations['associations'].items():
                # Search in GTFs
                for db_id, db_data in item_dbs.items():
                    for protein_id in db_data.get("proteins"):
                        # Default values when no match is found
                        protein_len = len(proteins_dict.get(protein_id, 0))
                        protein_chr = protein_strand = cds_len = "NA"
                        match_tag = "NOT_id"
                        
                        # If protein CDS is found but does not match
                        if protein_id in gtf_cds:
                            protein_cds = gtf_cds.get(protein_id) 

                            # Override values
                            match_tag = "CDS_incomplete"
                            cds_len = len(protein_cds)
                            protein_chr = protein_cds.id
                            protein_strand = protein_cds.location.strand
                            protein_strand = strand_back_conversion.get(protein_strand, None)

                            # Complete the SeqFeature attributes if CDS length corresponds to protein length
                            if cds_len == (protein_len * 3):  
                                # Complete the SeqFeature attributes
                                # protein_cds.seq = proteins_dict.get(uniprot_id) #REVSIAR
                                protein_cds.qualifiers["uniprot"] = uniprot_id
                                #Store all the transcripts (CDSs) associated to a uniprot entry (main and secondary isoforms)
                                if db_id == "Fragment":
                                    fragment_cds[uniprot_id].append(protein_cds)
                                else:
                                    uniprot_cds[uniprot_id].append(protein_cds)
                                match_tag = "ok"

                            output_protein_tsv.writerow([
                                uniprot_id,     # Protein Uniprot ID
                                protein_id,     # Associated Protein ID in other database
                                protein_chr,    # Chromosome
                                protein_strand, # Strand
                                protein_len,    # Protein length (aa)
                                cds_len,        # Protein lenght (nt)
                                # Back to 1-based coordinates
                                list(map(lambda x: int(x.start) +1, protein_cds.location.parts)), # Start position of each CDS part
                                list(map(lambda x: int(x.end), protein_cds.location.parts)),  # End position of each CDS part
                                match_tag
                            ])

            # OUTPUT 2: Domain file contains info about domains, features and modifications in each protein 
            with  open(args.output_domain, "w") as output_domain:
                output_domain_tsv = csv.writer(output_domain, delimiter="\t")
                
                for uniprot_id, features in uniprot_associations['features'].items():
                    protein_sequence = proteins_dict.get(uniprot_id, None)  
                    canonical_cds, alternative_cds = split_isoform_cds(uniprot_id, uniprot_cds.get(uniprot_id, []), uniprot_associations['alternative'])
                    isoforms_without_canonical.update(get_isoforms_without_canonical(uniprot_id, canonical_cds, alternative_cds, rescued))

                    # Get feature position in protein   
                    for prot_feature in features:
                        # Change 0-based half-open to 0-based closed coordinates needed by CoordinateMapper
                        feature_pstart = ProteinPosition(prot_feature.location.start, index=None)
                        feature_pend = ProteinPosition(prot_feature.location.end - 1, index=None)

                        # Get genomic coordinates of the feature through the proteins with the canonical sequence
                        feature_places = {}
                        # The places found through a protein associated by a cross-reference
                        link_places = {}
                        for cds in canonical_cds:
                            cm = CoordinateMapper(cds)

                        # Get genomic coordinates of the feature (0-based half open)
                            try:
                                feature_gstart = int(cm.p2g(feature_pstart)[0])
                                feature_gend = int(cm.p2g(feature_pend)[1]) +1

                            except ProteinPositionError:
                                continue
                            
                            cds_positions = cm.exon_list
                            parts_in_cds =  _retrieve_parts_positions(feature_gstart, feature_gend, cds_positions)
                            motif_sequence = protein_sequence[prot_feature.location.start:prot_feature.location.end]
                            feature_positions = cds_positions[int(prot_feature.location.start) * 3:int(prot_feature.location.end) * 3]
                            feature_places.setdefault((cds.id, cds.location.strand, tuple(feature_positions)), parts_in_cds)
                            if (uniprot_id, cds.qualifiers['ref']) not in rescued:
                                link_places.setdefault((cds.id, cds.location.strand, tuple(feature_positions)), parts_in_cds)

                            output_domain_tsv.writerow([
                                prot_feature.type, # Feature type
                                prot_feature.qualifiers['desc'], # Description 
                                cds.id, # Chromosome
                                strand_back_conversion.get(cds.location.strand, None), # Strand
                                parts_in_cds["start"][0],   # Feature genomic start
                                parts_in_cds["end"][-1],    # Feature genomic end
                                ",".join(map(str, parts_in_cds["start"])), # Start position of feature in each CDS part
                                ",".join(map(str, parts_in_cds["end"])), # End position offeature in each CDS part
                                abs(feature_pend.pos - feature_pstart.pos) + 1, # Feature length (aa)
                                parts_in_cds["len"],    # Feature length (nt)
                                motif_sequence,         # Feature sequence
                                "SwissProt",            # Source
                                uniprot_id,             # Protein Uniprot ID
                                cds.qualifiers['ref']   # Associated Protein ID in other database
                            ])

                        # An alternative isoform gets the feature where the canonical protein has it,
                        # if it has those codons in the same reading frame
                        for cds, cds_index in alternative_cds:
                            usable_places = feature_places if (uniprot_id, cds.qualifiers['ref']) in rescued else link_places
                            for (place_chr, place_strand, feature_positions), parts_in_cds in usable_places.items():
                                if place_chr == cds.id and place_strand == cds.location.strand and feature_in_alternative_cds(feature_positions, cds_index):
                                    output_domain_tsv.writerow([
                                        prot_feature.type, # Feature type
                                        prot_feature.qualifiers['desc'], # Description
                                        cds.id, # Chromosome
                                        strand_back_conversion.get(cds.location.strand, None), # Strand
                                        parts_in_cds["start"][0],   # Feature genomic start
                                        parts_in_cds["end"][-1],    # Feature genomic end
                                        ",".join(map(str, parts_in_cds["start"])), # Start position of feature in each CDS part
                                        ",".join(map(str, parts_in_cds["end"])), # End position offeature in each CDS part
                                        abs(feature_pend.pos - feature_pstart.pos) + 1, # Feature length (aa)
                                        parts_in_cds["len"],    # Feature length (nt)
                                        motif_sequence,         # Feature sequence
                                        "SwissProt",            # Source
                                        uniprot_id,             # Protein Uniprot ID
                                        cds.qualifiers['ref']   # Associated Protein ID in other database
                                    ])
                                    break

                        # A protein that is a piece of the entry gets the features that are entirely inside the piece
                        for fragment in _get_entry_fragments(uniprot_id):
                            fragment_row = get_fragment_row(fragment, prot_feature.type, prot_feature.qualifiers['desc'],
                                                            int(prot_feature.location.start), int(prot_feature.location.end),
                                                            "SwissProt", uniprot_id, protein_sequence)
                            if fragment_row:
                                output_domain_tsv.writerow(fragment_row)

                # Phosphosite modifications
                for filename in args.phosphosite_files:
                    for uniprot_id, phospho_mods in get_phosphosite_modifications(filename).items():
                        protein_sequence = proteins_dict.get(uniprot_id, None)
                        canonical_cds, alternative_cds = split_isoform_cds(uniprot_id, uniprot_cds.get(uniprot_id, []), uniprot_associations['alternative'])
                        isoforms_without_canonical.update(get_isoforms_without_canonical(uniprot_id, canonical_cds, alternative_cds, rescued))

                        if protein_sequence:
                            # Get modification position in protein in 0-based coordinates
                            for phospho_mod in phospho_mods:
                                mod_pposition = int(phospho_mod.get("aa_position")) -1
                                # Check if sequence in protein matches to sequence in Phosphosite file                
                                if mod_pposition <= len(protein_sequence) -1:
                                    motif_pseq = protein_sequence[mod_pposition]

                                    feature_places = {}
                                    link_places = {}
                                    for cds in canonical_cds:
                                        if motif_pseq == phospho_mod.get("motif"):
                                            cm = CoordinateMapper(cds)

                                            # Get genomic coordinates 0-based half-open
                                            try: 
                                                domain_ppos = cm.p2g(mod_pposition) 
                                            except ProteinPositionError:
                                                continue
                                            
                                            domain_ppos_start = int(domain_ppos[0])
                                            domain_ppos_end = int(domain_ppos[1]) +1
                                            cds_positions = cm.exon_list
                                            parts_in_cds = _retrieve_parts_positions(domain_ppos_start, domain_ppos_end, cds_positions)
                                            feature_positions = cds_positions[mod_pposition * 3:mod_pposition * 3 + 3]
                                            feature_places.setdefault((cds.id, cds.location.strand, tuple(feature_positions)), parts_in_cds)
                                            if (uniprot_id, cds.qualifiers['ref']) not in rescued:
                                                link_places.setdefault((cds.id, cds.location.strand, tuple(feature_positions)), parts_in_cds)

                                            output_domain_tsv.writerow([
                                            phospho_mod['feature'], # Feature type
                                            phospho_mod['desc'],    # Description
                                            cds.id,  # Chromosome
                                            strand_back_conversion.get(cds.location.strand, None), # Strand
                                            # 1-based coordinates
                                            domain_ppos_start +1,  # Feature genomic start
                                            domain_ppos_end,    # Feature genomic end
                                            ",".join(map(str, parts_in_cds["start"])),   # Start position of feature in each CDS part
                                            ",".join(map(str, parts_in_cds["end"])),     # End position offeature in each CDS part
                                            1,      # Feature length (aa)
                                            parts_in_cds["len"],   # Feature length (nt)
                                            motif_pseq,         # Feature sequence
                                            "PhosphositePlus",     # Source
                                            uniprot_id,            # Protein Uniprot ID
                                            cds.qualifiers['ref'], # Associated Protein ID in other database
                                            phospho_mod['mod']      # Modification
                                    ])  

                                    # Same as for the SwissProt features of the alternative isoforms
                                    for cds, cds_index in alternative_cds:
                                        usable_places = feature_places if (uniprot_id, cds.qualifiers['ref']) in rescued else link_places
                                        for (place_chr, place_strand, feature_positions), parts_in_cds in usable_places.items():
                                            if place_chr == cds.id and place_strand == cds.location.strand and feature_in_alternative_cds(feature_positions, cds_index):
                                                output_domain_tsv.writerow([
                                                    phospho_mod['feature'], # Feature type
                                                    phospho_mod['desc'],    # Description
                                                    cds.id,  # Chromosome
                                                    strand_back_conversion.get(cds.location.strand, None), # Strand
                                                    parts_in_cds["start"][0],  # Feature genomic start
                                                    parts_in_cds["end"][-1],   # Feature genomic end
                                                    ",".join(map(str, parts_in_cds["start"])),   # Start position of feature in each CDS part
                                                    ",".join(map(str, parts_in_cds["end"])),     # End position offeature in each CDS part
                                                    1,      # Feature length (aa)
                                                    parts_in_cds["len"],   # Feature length (nt)
                                                    motif_pseq,         # Feature sequence
                                                    "PhosphositePlus",     # Source
                                                    uniprot_id,            # Protein Uniprot ID
                                                    cds.qualifiers['ref'], # Associated Protein ID in other database
                                                    phospho_mod['mod']      # Modification
                                                ])
                                                break

                                    # Same as for the SwissProt features of the proteins that are a piece of the entry
                                    if motif_pseq == phospho_mod.get("motif"):
                                        for fragment in _get_entry_fragments(uniprot_id):
                                            fragment_row = get_fragment_row(fragment, phospho_mod['feature'], phospho_mod['desc'],
                                                                            mod_pposition, mod_pposition + 1, "PhosphositePlus",
                                                                            uniprot_id, protein_sequence, phospho_mod['mod'])
                                            if fragment_row:
                                                output_domain_tsv.writerow(fragment_row)

            if args.output_match:
                # An extra protein (ORF, custom annotation) with the sequence of one of these proteins gets nothing
                # through the match either
                sequences_without_canonical = set(proteins_dict.get(protein_id) for protein_id in isoforms_without_canonical)
                isoform_only = isoforms_without_canonical | set(protein_id for protein_id in linked_twins
                                                                if extra_proteins[protein_id] in sequences_without_canonical)
                write_protein_matches(args.output_match, run_proteins, linked_proteins, linked_twins,
                                      get_associated_proteins(uniprot_associations, ("Sequence",)), fragments, ambiguous_fragments,
                                      isoform_only)

            if isoforms_without_canonical:
                logging.warning(f"{len(isoforms_without_canonical)} proteins match an alternative UniProt isoform whose canonical sequence "
                                f"has no protein in the reference annotations, so they get no UniProt or PhosphoSitePlus features "
                                f"through it (e.g. {', '.join(sorted(isoforms_without_canonical)[:5])})."
                                + (f" With --anchor {UNIPROT_ANCHOR_DEFAULT} they get the features that other proteins place at their "
                                   f"codons, and they are listed as id_isoform in {args.output_match}" if in_tiers and args.output_match else ""))

                                                
    except Exception as ex:
        logging.error(str(ex))
        traceback.print_exc()
        sys.exit(os.EX_SOFTWARE)

    sys.exit(os.EX_OK)


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
