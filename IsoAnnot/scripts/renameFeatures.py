#!/usr/bin/env python3

'''
Author: Pedro Salguero - psalguero@cipf.es
Script to add a new field inside Description field that indicates the PosType for each annot (T, P, G or N)
'''

import argparse, logging, os, re
from collections import Counter

#line + (T,P,G,N)
def addPosType(res, line, posType):
    res.write(line[0:-1] + "; PosType=" + posType + "\n")


# PosType written by the layer itself, as layer_custom_features.py does for the user's features
POS_TYPE_REGEX = re.compile(r"(?:^|;)\s*PosType=([^;\s]*)")


def getPosType(attributes):
    """PosType already present in the attributes of a line, or None."""
    match = POS_TYPE_REGEX.search(attributes)
    return match.group(1) if match else None


def addUnknown(res, line, fields, unknown_pairs):
    # Unknown source/feature pairs (e.g. from user extra_transcript_layers, extra_genomic_layers or extra_protein_layers files) used to
    # stop the loop, which truncated the file with exit code 0. Keep them without a position.
    unknown_pairs[f"{fields[1]}/{fields[2]}"] += 1
    addPosType(res, line, "N")


def updateGTF(filepath, outputpath):
    unknown_pairs = Counter()
    # open annotation file and process all data. Write to a .tmp file so that a failed run leaves no
    # partial output file behind.
    with open(filepath, 'r') as f, open(outputpath + ".tmp", "w") as res:
        # process all entries - no header line in file
        for idx, line in enumerate(f, 1):
            if len(line) == 0:
                break
            else:
                if line and line[0] != "#":
                    fields = line.split("\t")
                    if len(fields) == 9:
                        posType = getPosType(fields[8])
                        if posType is not None:
                            # The table below only knows the features of IsoAnnot's own layers. A new kind of
                            # feature got PosType=N and lost its position, so a PosType that comes with the
                            # line is kept, and not written a second time.
                            if posType not in ("T", "P", "G", "N"):
                                os.remove(outputpath + ".tmp")
                                raise ValueError(f"Invalid line {idx} (PosType={posType} instead of T, P, G or N): {line}")
                            res.write(line.rstrip("\n") + "\n")

                        elif fields[1] == "tappAS":
                            if fields[2] == 'transcript':
                                addPosType(res, line, "T")
                            elif fields[2] == 'gene':
                                addPosType(res, line, "T")
                            elif fields[2] == 'CDS':
                                addPosType(res, line, "T")   
                            elif fields[2] == 'genomic':
                                addPosType(res, line, "G")
                            elif fields[2] == 'exon':
                                addPosType(res, line, "G")
                            elif fields[2] == 'splice_junction':
                                addPosType(res, line, "G")
                            elif fields[2] == 'protein':
                                addPosType(res, line, "P")
                            else:
                                addUnknown(res, line, fields, unknown_pairs)

                        elif fields[1] == "COILS":   
                            if fields[2] == 'COILED':
                                addPosType(res, line, "P")
                            else:
                                addUnknown(res, line, fields, unknown_pairs)

                        elif fields[1] == "GeneOntology":
                            if fields[2] in ('C', 'cellular_component'):
                                addPosType(res, line, "N")
                            elif fields[2] in ('F', 'molecular_function'):
                                addPosType(res, line, "N")
                            elif fields[2] in ('P', 'biological_process'):
                                addPosType(res, line, "N")
                            elif fields[2] in ('eco'):
                                addPosType(res, line, "N") # Fran tomato annot
                            else:
                                addPosType(res, line, "N")
                                #print(line)
                                #break

                        elif fields[1] == "MOBIDB_LITE": 
                            if fields[2] == 'DISORDER' :
                                addPosType(res, line, "P")
                            else:
                                addUnknown(res, line, fields, unknown_pairs)

                        elif fields[1] == "NMD": 
                            if fields[2] == 'NMD':
                                addPosType(res, line, "T")
                            else:
                                addUnknown(res, line, fields, unknown_pairs)

                        elif fields[1] in ("PAR-CLIP", "PAR-clip"):
                            if fields[2] in ('RNA_binding', 'RNA_Binding_Protein', 'RBP_Binding') or fields[2].startswith('RNA_binding_'):
                                addPosType(res, line, "T")
                            else:
                                addUnknown(res, line, fields, unknown_pairs)

                        elif fields[1] == "PFAM":    
                            if fields[2] == 'DOMAIN':
                                addPosType(res, line, "P")
                            elif fields[2] in ("CLAN","clan"):
                                addPosType(res, line, "N")
                            else:
                                addUnknown(res, line, fields, unknown_pairs)

                        elif fields[1] == "Provean": 
                            if fields[2] == 'FunctionalImpact':
                                addPosType(res, line, "N")
                            else:
                                addUnknown(res, line, fields, unknown_pairs)

                        elif fields[1] in ("REACTOME","Reactome"):
                            if fields[2] in ('PATHWAY','pathway', 'Pathway'):
                                addPosType(res, line, "N")
                            else:
                                addUnknown(res, line, fields, unknown_pairs)

                        elif fields[1] == "RepeatMasker":
                            if fields[2] == 'repeat':
                                addPosType(res, line, "T")
                            else:
                                addUnknown(res, line, fields, unknown_pairs)

                        elif fields[1] == "SIGNALP_EUK": 
                            if fields[2] == 'SIGNAL':
                                addPosType(res, line, "P")
                            else:
                                addUnknown(res, line, fields, unknown_pairs)

                        elif fields[1] == "TMHMM":   
                            if fields[2] == 'TRANSMEM':
                                addPosType(res, line, "P")
                            else:
                                addUnknown(res, line, fields, unknown_pairs)

                        elif fields[1] == "TranscriptAttributes":
                            if fields[2] == '3UTR_Length':
                                addPosType(res, line, "T")
                            elif fields[2] == '5UTR_Length':
                                addPosType(res, line, "T")
                            elif fields[2] == 'CDS':
                                addPosType(res, line, "T")
                            elif fields[2] == 'polyA_Site':
                                addPosType(res, line, "T")
                            else:
                                addUnknown(res, line, fields, unknown_pairs)

                        elif fields[1] == "UTRsite": 
                            if fields[2] == 'uORF':
                                addPosType(res, line, "T")
                            elif fields[2] == '5UTRmotif':
                                addPosType(res, line, "T")
                            elif fields[2] == 'PAS':
                                addPosType(res, line, "T")
                            elif fields[2] == '3UTRmotif':
                                addPosType(res, line, "T")
                            elif fields[2] == 'ncRNAmotif':
                                addPosType(res, line, "T")
                            else:
                                addUnknown(res, line, fields, unknown_pairs)

                        elif fields[1] in ("UniProtKB/Swiss-Prot_Phosphosite", "Swissprot_Phosphosite"):
                            if fields[2] == 'ACT_SITE':
                                addPosType(res, line, "P")
                            elif fields[2] == 'BINDING':
                                addPosType(res, line, "P")
                            elif fields[2] == 'PTM':
                                addPosType(res, line, "P")
                            elif fields[2] == 'MOTIF':
                                addPosType(res, line, "P")
                            elif fields[2] == 'COILED':
                                addPosType(res, line, "P")
                            elif fields[2] == 'TRANSMEM':
                                addPosType(res, line, "P")
                            elif fields[2] == 'COMPBIAS':
                                addPosType(res, line, "P")
                            elif fields[2] == 'INTRAMEM':
                                addPosType(res, line, "P")
                            # layer_uniprot writes UniProt's own NONT_STD and CA_BIND names
                            elif fields[2] in ('NON_STD', 'NONT_STD', 'CA_BIND'):
                                addPosType(res, line, "P")
                            else:
                                addUnknown(res, line, fields, unknown_pairs)

                        elif fields[1] in ("NucImport"): 
                            if fields[2] == 'NLS': 
                                addPosType(res, line, "P")
                            else:
                                addUnknown(res, line, fields, unknown_pairs)

                        elif fields[1] == "miRWalk":
                            # One feature per seed match class (get_mirna_bs_annotation.py); miRNA_binding_site is the old name
                            if fields[2] in ["miRNA_8mer", "miRNA_7mer", "miRNA_6mer", "miRNA_noncanonical", "miRNA_binding_site"]:
                                addPosType(res, line, "T")
                            else:
                                addUnknown(res, line, fields, unknown_pairs)

                        elif fields[1] == "scanForMotifs":   
                            if fields[2] == 'PAS':
                                addPosType(res, line, "T")
                            elif fields[2] in ('3UTRmotif', "3'UTRmotif"):
                                addPosType(res, line, "T")
                            else:
                                addUnknown(res, line, fields, unknown_pairs)

                        elif fields[1] == "MetaCyc":
                            if fields[2] == 'pathway':
                                addPosType(res, line, "N")
                            else:
                                addUnknown(res, line, fields, unknown_pairs)

                        elif fields[1] == "KEGG":
                            if fields[2] in ('pathway','Pathway'):
                                addPosType(res, line, "N")
                            else:
                                addUnknown(res, line, fields, unknown_pairs)

                        elif fields[1] == "SUPERFAMILY":
                            if fields[2] == 'DOMAIN':
                                addPosType(res, line, "P")
                            else:
                                addUnknown(res, line, fields, unknown_pairs)

                        elif fields[1] == "SMART":
                            if fields[2] == 'DOMAIN':
                                addPosType(res, line, "P")
                            else:
                                addUnknown(res, line, fields, unknown_pairs)

                        elif fields[1] == "TIGRFAM":
                            if fields[2] == 'DOMAIN':
                                addPosType(res, line, "P")
                            else:
                                addUnknown(res, line, fields, unknown_pairs)

                        elif fields[1] == "psRNATarget":
                            if fields[2] == 'miRNA':
                                addPosType(res, line, "T")
                            else:
                                addUnknown(res, line, fields, unknown_pairs)

                        elif fields[1] == "CORUM":
                            if fields[2] == 'Complex':
                                addPosType(res, line, "P")
                            else:
                                addUnknown(res, line, fields, unknown_pairs)

                        elif fields[1] == "Orthologues":
                            if fields[2] == 'S.tuberosum':
                                addPosType(res, line, "N")
                            elif fields[2] in ('A.thaliana'):
                                addPosType(res, line, "N")
                            else:
                                addUnknown(res, line, fields, unknown_pairs)

                        else:
                            addUnknown(res, line, fields, unknown_pairs)

                    else:
                        # tappAS refuses to load a file with such a line
                        os.remove(outputpath + ".tmp")
                        raise ValueError(f"Invalid line {idx} ({len(fields)} columns instead of 9): {line}")

    os.replace(outputpath + ".tmp", outputpath)
    if unknown_pairs:
        pairs = ", ".join(f"{pair}: {count}" for pair, count in sorted(unknown_pairs.items()))
        logging.warning(f"{sum(unknown_pairs.values())} lines have a source/feature pair that renameFeatures.py "
                        f"does not know ({pairs}). They were kept with PosType=N (no position).")
    print("File has been created succesfuly")

def main():
    parser = argparse.ArgumentParser(description="Adds PosType to every line of the annotation, which tappAS needs.")
    parser.add_argument("annotation", help="GFF3 written by t2goAnnotationFile.py")
    parser.add_argument("output", help="Final GFF3, with PosType in every line")
    args = parser.parse_args()

    print("Relabeling all features...")
    updateGTF(args.annotation, args.output)

if __name__ == "__main__":
    main()
