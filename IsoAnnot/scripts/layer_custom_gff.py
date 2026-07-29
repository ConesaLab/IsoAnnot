#!/usr/bin/env python3
"""
Author: Antigravity AI
Script: IsoAnnot Extra Custom GFF Feature Layer Generator (layer_custom_gff.py)

Reads an extra user-supplied custom GFF3 file (containing non-standard manual annotations,
ChIP-seq peaks, m6A sites, uORFs, custom domains, etc.) and projects them onto query transcripts.
Uses dynamic Feature-Type and Attribute inference to assign PosType (G, T, P, N) without
hardcoding tool names.
"""

import argparse
import os
import sys
import csv
from IsoAnnot import openfile, argparse_nullable, read_chr_ref_acc


def infer_pos_type(seqname, feature_type, attributes, contig_set=None, transcript_set=None):
    """
    Dynamically infers PosType (G, T, P, N) for custom GFF features:
    1. Checks column 9 attributes for explicit 'PosType=G|T|P|N'.
    2. Evaluates column 3 feature type against Sequence Ontology conventions.
    3. Evaluates column 1 seqname context (Chromosome vs Transcript).
    4. Safe fallback to 'N' (No Position / Functional).
    """
    # Priority 1: Explicit attribute in Column 9
    if "PosType" in attributes:
        val = str(attributes["PosType"]).strip().upper()
        if val in ("G", "T", "P", "N"):
            return val

    feat_lower = str(feature_type).strip().lower()

    # Priority 2: Feature type Sequence Ontology matching
    genomic_features = {
        "exon", "genomic", "splice_junction", "promoter", "enhancer", "peak",
        "chip_seq_peak", "atac_peak", "variant", "snv", "indel", "gwas_hit",
        "open_chromatin", "tf_binding_site", "regulatory_region", "cbs"
    }
    transcript_features = {
        "mrna", "transcript", "utr", "5utr", "3utr", "motif", "repeat", "uorf",
        "polya_site", "rna_modification", "m6a_site", "mirna_binding_site",
        "hairpin", "splice_site_motif", "nmd_target"
    }
    protein_features = {
        "protein", "cds", "domain", "pfam", "smart", "site", "ptm", "active_site",
        "binding_site", "signal_peptide", "nls", "transmembrane", "disordered_region",
        "post_translational_modification", "phosphorylation_site", "cleavage_site"
    }
    functional_features = {
        "go", "geneontology", "pathway", "reactome", "kegg", "ontology", "comment", "note"
    }

    if feat_lower in genomic_features:
        return "G"
    if feat_lower in transcript_features:
        return "T"
    if feat_lower in protein_features:
        return "P"
    if feat_lower in functional_features:
        return "N"

    # Priority 3: Column 1 Seqname Context
    seq_str = str(seqname).strip()
    if contig_set and seq_str in contig_set:
        return "G"
    if transcript_set and seq_str in transcript_set:
        return "T"

    # Priority 4: Safe Fallback
    return "N"


def parse_attributes_to_dict(attr_str):
    """Parses GFF3 column 9 attribute string into a key-value dictionary."""
    attr_dict = {}
    if not attr_str or attr_str == ".":
        return attr_dict
    
    parts = attr_str.strip().split(";")
    for part in parts:
        part = part.strip()
        if not part:
            continue
        if "=" in part:
            k, v = part.split("=", 1)
            attr_dict[k.strip()] = v.strip().replace('"', '')
        elif " " in part:
            k, v = part.split(" ", 1)
            attr_dict[k.strip()] = v.strip().replace('"', '')
        else:
            attr_dict[part] = "true"
    return attr_dict


def process_custom_gff(custom_gff_path, classification_path, gtf_path, output_path, database="ensembl"):
    """
    Reads custom GFF3 features and writes formatted GTF lines with explicit PosType tags.
    """
    transcript_ids = set()
    contigs = set()

    # Load transcript IDs from classification file if available
    if classification_path and os.path.exists(classification_path):
        with openfile(classification_path, "rt") as f:
            reader = csv.DictReader(f, delimiter="\t")
            for row in reader:
                tid = row.get("isoform", "").strip()
                if tid:
                    transcript_ids.add(tid)
                chrom = row.get("chrom", "").strip()
                if chrom:
                    contigs.add(chrom)

    out_records = []

    with openfile(custom_gff_path, "rt") as f:
        for line_num, line in enumerate(f, 1):
            if not line.strip() or line.startswith("#"):
                continue

            cols = line.strip().split("\t")
            if len(cols) < 9:
                continue

            seqname = cols[0].strip()
            source = cols[1].strip() or "CustomGFF"
            feat_type = cols[2].strip() or "custom_feature"
            start = cols[3].strip()
            end = cols[4].strip()
            score = cols[5].strip() or "."
            strand = cols[6].strip() or "."
            frame = cols[7].strip() or "."
            attr_str = cols[8].strip()

            attr_dict = parse_attributes_to_dict(attr_str)
            pos_type = infer_pos_type(seqname, feat_type, attr_dict, contigs, transcript_ids)

            # Target transcript determination
            target_tid = attr_dict.get("transcript_id") or attr_dict.get("Parent") or attr_dict.get("ID") or seqname
            
            # Re-format attribute string with explicit PosType
            if "PosType" not in attr_dict:
                attr_str += f"; PosType={pos_type}"

            if "ID" not in attr_dict:
                feat_id = attr_dict.get("Name") or f"{feat_type}_{line_num}"
                attr_str = f"ID={feat_id}; " + attr_str

            out_records.append([
                target_tid,
                source,
                feat_type,
                start,
                end,
                score,
                strand,
                frame,
                attr_str
            ])

    # Write layer GTF output
    os.makedirs(os.path.dirname(output_path), exist_ok=True)
    with open(output_path, "w") as out:
        for rec in out_records:
            out.write("\t".join(rec) + "\n")


def main():
    parser = argparse.ArgumentParser(description="IsoAnnot Extra Custom GFF Layer Generator")
    parser.add_argument("--custom_gff", required=True, help="Path to extra custom GFF3 file")
    parser.add_argument("--classification_file", required=False, help="SQANTI classification file")
    parser.add_argument("--gtf_file", required=False, help="SQANTI corrected GTF file")
    parser.add_argument("--output", required=True, help="Output layer GTF file path")
    parser.add_argument("--database", default="ensembl", help="Active database mode")
    args = parser.parse_args()

    process_custom_gff(
        custom_gff_path=args.custom_gff,
        classification_path=args.classification_file,
        gtf_path=args.gtf_file,
        output_path=args.output,
        database=args.database
    )


if __name__ == "__main__":
    main()
