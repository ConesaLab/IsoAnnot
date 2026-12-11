#!/usr/bin/env python3

"""
Author: Carlos Martínez
Modified by: Alessandra Martinez
Modified by: Raúl López

Script to retrieve Gene Ontology information at gene resolution
(all the transcripts coming from the same gene will have the same
GO terms).
"""

import argparse, sys, os, logging, csv, traceback
import pandas as pd
from IsoAnnot import read_biomart_table, biomart_gene_columns, rows_of_gene, log_genes_found, BIOMART_GENE_COLUMNS
from t2goAnnotationFile import get_structural_classification_df


def write_output(transcript_id, go_feature, go_accession, go_name, output_filename):
    output_filename.writerow([
        transcript_id,  # seqname
        "GeneOntology",  # source
        go_feature.split("_")[1][0].upper(),  # feature            
        ".",  # start
        ".",  # end
        ".",  # score
        ".",  # strand
        ".",  # frame
        f"ID={go_accession}; Name={go_name}"  # attribute
    ])


def main():

    allowed_features = ["molecular_function", "cellular_component", "biological_process"]
    try:
        parser = argparse.ArgumentParser(description='LayerGO')
        parser.add_argument('--classification_file', required=True)
        parser.add_argument('--output', nargs=None, required=True)
        parser.add_argument('--db', nargs=None, required=True)
        parser.add_argument('--biomart_table', required=True, help='Table written by save_biomart_tables.py, with the BioMart answer of the Ensembl release in use')
        parser.add_argument('--gene_column', choices=list(BIOMART_GENE_COLUMNS), default=None,
                            help='Where the gene of an isoform is looked for: id (Gene stable ID), name (Gene name) or any (the ID, then the name). By default, id with --db mytranscripts and name otherwise')
        args = parser.parse_args()

        # Get info from files
        transcript_info = get_structural_classification_df(args.classification_file)

        # Select the appropriate gene identifier column based on the database choice
        gene_columns = biomart_gene_columns(args.db, args.gene_column)
        go_columns = ["GO term accession", "GO term name", "GO domain"]
        # With any, a table of the user can have one of the two gene columns
        required = go_columns if args.gene_column == "any" else gene_columns + go_columns
        biomart_table = read_biomart_table(args.biomart_table, "layer_go", required)
        gene_columns = [column for column in gene_columns if column in biomart_table.columns]
        if not gene_columns:
            raise ValueError(f"{args.biomart_table} has no column with the genes: Gene stable ID (the gene IDs of the "
                             f"annotation of the run) or Gene name.")

        go_tables = []
        for gene_column in gene_columns:
            # The table has one row per gene ID, name and GO term: the rows of the columns used here are made unique
            go_table = biomart_table[[gene_column] + go_columns].drop_duplicates()
            # Remove NAs and allow only specific go categories
            go_table = go_table.dropna()
            go_tables.append((gene_column, go_table[go_table['GO domain'].isin(allowed_features)]))

        # For each transcript, annotate GO terms linked to its associated gene 
        with open(args.output, "w") as output_file:
            logging.info(f"Starting GO conversion to GTF {args.output}")
            output_file_tsv = csv.writer(output_file, delimiter="\t")
            genes_found = set()
            for transcript, info in transcript_info.items():
                select_gene = rows_of_gene(go_tables, info["ref_gene_name"], without_version=args.gene_column == "any")
                if select_gene.empty:
                    continue
                genes_found.add(info["ref_gene_name"])
                select_gene_dict = select_gene.to_dict(orient="records")
                for record in select_gene_dict:  
                    go_feature = record["GO domain"]
                    go_accession = record["GO term accession"]
                    go_name = record["GO term name"]
                    write_output(transcript, go_feature, go_accession, go_name, output_file_tsv)
        log_genes_found("layer_go", len(genes_found), {info["ref_gene_name"] for info in transcript_info.values()},
                        gene_columns, args.biomart_table)

    except Exception as ex:
        logging.error(str(ex), exc_info=True)
        traceback.print_exc()
        sys.exit(os.EX_SOFTWARE)

    sys.exit(os.EX_OK)


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()

