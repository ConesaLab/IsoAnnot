#!/usr/bin/env python3
'''
Author: Lorena de la Fuente Lorente
Refactored: Carlos Martínez 
Modified by: Alessandra Martinez

Script that parses UTRscan output and writes it in
GTF format
'''

import argparse, sys, os, re, logging, csv, traceback
from collections import Counter
from IsoAnnot import openfile, normalize_id
from t2goAnnotationFile import get_structural_classification_df


UTRSITE_FILE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "software", "bin", "UtrSite.Command")


def read_utrsite_regions(filename):
    """
    UTR where each UTRsite motif acts, from the catalogue UtrScan runs with: "5", "3" or "all".
    Its headers are "// Signal : uORF|U0033|Upstream Open Reading Frame (uORF)|5|Pattern Similarity|*2759*".
    """
    regions = {}
    with open(filename) as read_handler:
        for line in read_handler:
            if line.startswith("// Signal"):
                fields = line.split(":", 1)[1].split("|")
                regions[fields[0].strip()] = fields[3].strip()
    return regions


# NCBI taxonomy IDs that include every organism: root and cellular organisms
ALL_ORGANISMS = ("1", "131567")


def read_utrsite_taxa(filename):
    """
    Group of organisms where each UTRsite motif is described: the NCBI taxonomy ID in the last field of the
    catalogue headers ("*2759*" for Eukaryota, "*6656*" for Arthropoda). Empty when the header has none.
    """
    taxa = {}
    with open(filename) as read_handler:
        for line in read_handler:
            if line.startswith("// Signal"):
                fields = line.split(":", 1)[1].split("|")
                taxa[fields[0].strip()] = fields[5].strip().strip("*") if len(fields) > 5 else ""
    return taxa


def is_motif_of_species(motif_taxon, lineage):
    """
    False when the motif is described in a group of organisms the species is not part of: the SXL binding
    site of arthropods in a human transcript. Motifs without a group, or with one that includes every organism,
    are always of the species, and so is every motif when the lineage of the species is not known.

    :param motif_taxon: NCBI taxonomy ID of the group, "" for a motif without one or not in the catalogue
    :param lineage: NCBI taxonomy IDs of the groups the species belongs to. Empty when it is not known
    """
    return not lineage or not motif_taxon or motif_taxon in ALL_ORGANISMS or motif_taxon in lineage


def get_motif_feature(motif, motif_region, start, end, cds_start, cds_end, keep_noncoding):
    """
    Feature of a UtrScan hit, or None when it is not written. UtrScan searches every motif along the whole
    transcript, so a motif is kept only in the UTR its catalogue entry gives: an "upstream ORF" after the
    CDS is not one. Transcripts without a CDS have no UTR: their motifs are written as ncRNAmotif, without
    the ones of the 5'UTR (uORF, IRES...), which act on the translation of a CDS.

    :param motif_region: "5", "3" or "all". Motifs that are not in the catalogue count as "all".
    :param cds_start, cds_end: None for a non-coding transcript
    """
    if cds_start is None:
        if not keep_noncoding or motif_region == "5":
            return None
        return "PAS" if "PAS" in motif else "ncRNAmotif"
    if end < cds_start:
        if motif_region == "3":
            return None
        return "uORF" if motif == "uORF" else "5UTRmotif"
    if cds_end < start:
        if motif_region == "5":
            return None
        return "PAS" if "PAS" in motif else "3UTRmotif"
    return None


def read_utrscan_files(filename):
    motif_regex =  re.compile(r"^(U[0-9]+)\s+-\s([\w-]+)\s+-\s+(.+)$")
    transcript_regex = re.compile(r"^(.+?)\s.*:\s([\w-]+)\s\[([0-9]+),([0-9]+)\]")

    motif_info = {}

    with openfile(filename, "rt") as read_handler:
        for line in read_handler:
            # First lines of UTRscan output contain the definition of domain.
            # Extract the info from them.
            if line.startswith("U"):
                motif_capture = re.match(motif_regex, line)
                motif_id, motif, motif_desc = motif_capture.groups()
                motif_info[motif] = {"id": motif_id, "desc": motif_desc}

            # The next lines contain the results of UTRScan for each transcript
            # TODO: is enough with this check?
            elif ":" in line:
                transcript_info = re.match(transcript_regex, line)
                transcript, motif, cord_start, cord_end = transcript_info.groups()

                line_dict = {
                    "transcript": transcript,
                    "motif": motif,
                    "motif_id": motif_info.get(motif).get('id'),
                    "motif_desc": motif_info.get(motif).get('desc'),
                    "start": cord_start,
                    "end": cord_end
                }
                yield line_dict


def main():

    try: 

        parser = argparse.ArgumentParser(description='UTRScan')
        parser.add_argument('--utrscan_file', nargs=None, required=True)
        parser.add_argument('--classification_file', nargs=None, required=True)
        parser.add_argument('--output', nargs=None, required=True)
        parser.add_argument('--utrsite_file', default=UTRSITE_FILE, help="UTRsite catalogue UtrScan ran with (default: %(default)s)")
        parser.add_argument('--skip_noncoding', action="store_true", help="Leave out the motifs of transcripts without a CDS")
        parser.add_argument('--lineage', nargs="*", default=[], help="NCBI taxonomy IDs of the groups the species belongs to (2759 33208 7742 40674 for human). "
                            "The motifs UTRsite describes in other groups are left out. Without it every motif is kept")

        args = parser.parse_args()

        # Get info from files
        transcript_info = get_structural_classification_df(args.classification_file)
        utrscan_info = read_utrscan_files(args.utrscan_file)
        motif_regions = read_utrsite_regions(args.utrsite_file)
        motif_taxa = read_utrsite_taxa(args.utrsite_file)
        n_features = Counter()
        n_other_organisms = Counter()

        with open(args.output, "w") as output_file:
            logging.info(f"Starting UTRScan conversion to GTF {args.output}")

            output_file_tsv = csv.writer(output_file, delimiter="\t")
            for transcript_utrscan in utrscan_info:
                transcript_id = transcript_utrscan.get("transcript")

                # Strip the version only when the exact ID is not in the classification. transcript_versioned is
                # not used here, so a wrong value in the config cannot empty the layer.
                if transcript_id not in transcript_info:
                    transcript_id = normalize_id(transcript_id)

                if transcript_id in transcript_info:
                    transcript_params = transcript_info.get(transcript_id)
                    coding = transcript_params.get("cds_start") is not None
                    feature = get_motif_feature(transcript_utrscan["motif"], motif_regions.get(transcript_utrscan["motif"], "all"),
                                                int(transcript_utrscan["start"]), int(transcript_utrscan["end"]),
                                                int(transcript_params["cds_start"]) if coding else None,
                                                int(transcript_params["cds_end"]) if coding else None,
                                                keep_noncoding=not args.skip_noncoding)
                    # Counted after the UTR rule, so the summary gives the lines that this filter takes out of the layer
                    motif_taxon = motif_taxa.get(transcript_utrscan["motif"], "")
                    if feature and not is_motif_of_species(motif_taxon, args.lineage):
                        n_other_organisms[motif_taxon] += 1
                        continue
                    n_features[feature or ("left out, coding" if coding else "left out, non-coding")] += 1
                    if feature:
                        gtf_attributes = f"ID={transcript_utrscan['motif_id']}; Name={transcript_utrscan['motif']}; Desc={transcript_utrscan['motif_desc']}"
                        output_file_tsv.writerow([
                            transcript_id,  # seqname
                            "UTRsite",  # source
                            feature,
                            transcript_utrscan.get("start"),  # start
                            transcript_utrscan.get("end"),  # end
                            ".",  # score
                            transcript_params.get("strand"),  # strand
                            ".",  # frame
                            gtf_attributes  # attribute
                        ])

        logging.info("UtrScan hits: " + ", ".join(f"{count} {name}" for name, count in sorted(n_features.items())))
        if not args.lineage:
            logging.info("UTRsite motifs of every group of organisms were kept: the lineage of the species was not given")
        else:
            logging.info(f"UTRsite motifs left out because they are described in groups of organisms the species is not part of "
                         f"(lineage {' '.join(args.lineage)}): "
                         + (", ".join(f"{count} of taxonomy ID {taxon}" for taxon, count in sorted(n_other_organisms.items())) or "none"))

    except Exception as ex:
        logging.error(str(ex), exc_info=True)
        traceback.print_exc()
        sys.exit(os.EX_SOFTWARE)

    sys.exit(os.EX_OK)

if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
