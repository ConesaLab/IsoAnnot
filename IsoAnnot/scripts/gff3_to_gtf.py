#!/usr/bin/env python3
"""
GFF3 to GTF Converter Module for IsoAnnot.
Normalizes GFF3 key-value attributes (ID=..., Parent=..., Name=...) to standard GTF format
(gene_id "...", transcript_id "...", gene_name "...").
"""

import sys
import os
import argparse
import gzip
import logging

logging.basicConfig(level=logging.INFO, format="[%(levelname)s] %(message)s")

PREFIXES_TO_STRIP = ("gene:", "transcript:", "rna-", "mRNA:", "gene-", "cds-", "protein-", "exon-")


def clean_attribute_value(val):
    """Strips common database prefixes like gene:, transcript:, rna-."""
    if not val:
        return ""
    val_str = str(val).strip()
    for prefix in PREFIXES_TO_STRIP:
        if val_str.lower().startswith(prefix.lower()):
            return val_str[len(prefix):]
    return val_str


def parse_gff3_attributes(attr_string):
    """
    Parses column 9 of a GFF3 line into a dictionary.
    GFF3 attributes use key=value pairs separated by semicolons.
    """
    attrs = {}
    if not attr_string or attr_string == ".":
        return attrs

    for item in attr_string.strip().split(";"):
        item = item.strip()
        if not item:
            continue
        if "=" in item:
            key, val = item.split("=", 1)
            attrs[key.strip()] = val.strip()
        elif " " in item:
            # Fallback for GTF-like formatting in column 9
            parts = item.split(" ", 1)
            key = parts[0].strip()
            val = parts[1].strip().strip('"')
            attrs[key] = val
    return attrs


def convert_gff3_to_gtf(input_gff_path, output_gtf_path):
    """
    Converts a GFF3 file into a standardized GTF file for IsoAnnot and SQANTI3.
    """
    opener_in = gzip.open if input_gff_path.endswith(".gz") else open
    opener_out = gzip.open if output_gtf_path.endswith(".gz") else open

    # First pass: map transcript ID -> gene ID from mRNA/transcript/exon parent links
    tx_to_gene = {}
    tx_to_name = {}

    logging.info(f"Pass 1: Scanning {input_gff_path} for transcript and gene relationships...")

    with opener_in(input_gff_path, "rt") as f_in:
        for line in f_in:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.strip().split("\t")
            if len(parts) < 9:
                continue

            feature_type = parts[2].strip()
            attrs = parse_gff3_attributes(parts[8])

            raw_id = attrs.get("ID", "")
            raw_parent = attrs.get("Parent", "")
            raw_name = attrs.get("Name", attrs.get("gene_name", ""))
            raw_gene_id = attrs.get("gene_id", "")

            clean_id = clean_attribute_value(raw_id)
            clean_parent = clean_attribute_value(raw_parent)
            clean_gene = clean_attribute_value(raw_gene_id) or clean_parent
            clean_name = clean_attribute_value(raw_name)

            if feature_type in ("mRNA", "transcript", "primary_transcript", "lnc_RNA", "biological_region"):
                if clean_id:
                    if clean_gene:
                        tx_to_gene[clean_id] = clean_gene
                    if clean_name:
                        tx_to_name[clean_id] = clean_name

    logging.info(f"Pass 2: Converting GFF3 records to GTF format -> {output_gtf_path}...")

    converted_count = 0

    with opener_in(input_gff_path, "rt") as f_in, opener_out(output_gtf_path, "wt") as f_out:
        for line in f_in:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.strip().split("\t")
            if len(parts) < 9:
                continue

            seqname, source, feature_type, start, end, score, strand, frame, attr_str = parts
            attrs = parse_gff3_attributes(attr_str)

            # Map GFF3 feature type to standard GTF feature type
            norm_type = feature_type
            if feature_type in ("mRNA", "primary_transcript", "lnc_RNA", "biological_region"):
                norm_type = "transcript"

            # Determine transcript_id and gene_id
            raw_id = attrs.get("ID", "")
            raw_parent = attrs.get("Parent", "")
            raw_gene_id = attrs.get("gene_id", "")
            raw_tx_id = attrs.get("transcript_id", "")

            clean_id = clean_attribute_value(raw_id)
            clean_parent = clean_attribute_value(raw_parent)
            clean_tx_id = clean_attribute_value(raw_tx_id) or (clean_id if norm_type == "transcript" else clean_parent)
            clean_gene_id = clean_attribute_value(raw_gene_id) or tx_to_gene.get(clean_tx_id) or clean_parent or clean_tx_id

            if not clean_tx_id:
                clean_tx_id = clean_id or "unknown_tx"
            if not clean_gene_id:
                clean_gene_id = clean_tx_id

            gene_name = attrs.get("Name") or attrs.get("gene_name") or tx_to_name.get(clean_tx_id) or clean_gene_id
            clean_gene_name = clean_attribute_value(gene_name)

            # Construct standardized GTF attribute string
            gtf_attrs = f'gene_id "{clean_gene_id}"; transcript_id "{clean_tx_id}";'
            if clean_gene_name:
                gtf_attrs += f' gene_name "{clean_gene_name}";'

            gtf_line = f"{seqname}\t{source}\t{norm_type}\t{start}\t{end}\t{score}\t{strand}\t{frame}\t{gtf_attrs}\n"
            f_out.write(gtf_line)
            converted_count += 1

    logging.info(f"Conversion complete. Converted {converted_count} records to {output_gtf_path}.")
    return converted_count


def main():
    parser = argparse.ArgumentParser(description="GFF3 to GTF Converter for IsoAnnot")
    parser.add_argument("--input_gff", required=True, help="Input GFF3 file path")
    parser.add_argument("--output_gtf", required=True, help="Output GTF file path")
    args = parser.parse_args()

    try:
        convert_gff3_to_gtf(args.input_gff, args.output_gtf)
    except Exception as e:
        sys.exit(f"ERROR converting GFF3 to GTF: {e}")


if __name__ == "__main__":
    main()
