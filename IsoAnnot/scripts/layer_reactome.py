#!/usr/bin/env python3
'''
Author: Lorena de la Fuente Lorente
Refactored: Carlos Martínez
Modified by: Alessandra Martínez
Modified by: Raúl López

Script that retrieves Reactome information at gene resolution
(all the transcripts coming from the same gene will have the same
Reactome entries).
'''

import argparse, sys, os, logging, csv
import pandas as pd
from IsoAnnot import openfile, read_biomart_table, biomart_gene_columns, rows_of_gene, log_genes_found, BIOMART_GENE_COLUMNS
from t2goAnnotationFile import get_structural_classification_df


def get_reactome_info(filename):
    '''
    Retrieve information from reactome file.
    '''
    with openfile(filename, "rt") as read_handler:
        tsv_reader = csv.reader(read_handler, delimiter="\t")

        for line_fields in tsv_reader:
            line_dict = {
                "gene": line_fields[0],
                "id": line_fields[1],
                "name": line_fields[3]
            }
            yield line_dict


def write_output(transcript_id, reactome_id, pathway, output_filename):
    output_filename.writerow([
            transcript_id,  # seqname
            "REACTOME",  # source
            "PATHWAY",  # feature
            ".",  # start
            ".",  # end
            ".",  # score
            ".",  # strand
            ".",  # frame
            f"ID={reactome_id}; Name={pathway}"  # attribute
        ])


def main():
    try:
        parser = argparse.ArgumentParser(description='IsoAnnot Reactome Layer')
        parser.add_argument('--reactome_file', nargs=None, required=True)
        parser.add_argument('--classification_file', nargs=None, required=True)
        parser.add_argument('--output', nargs=None, required=True)
        parser.add_argument('--species', nargs=None, required=True)
        parser.add_argument('--db', nargs=None, required=True)
        parser.add_argument('--biomart_table', required=True, help='Table written by save_biomart_tables.py, with the BioMart answer of the Ensembl release in use')
        parser.add_argument('--gene_column', choices=list(BIOMART_GENE_COLUMNS), default=None,
                            help='Where the gene of an isoform is looked for: id (Gene stable ID), name (Gene name) or any (the ID, then the name). By default, id with --db mytranscripts and name otherwise')

        args = parser.parse_args()

        # Get info from files
        transcript_info = get_structural_classification_df(args.classification_file)
        reactome_info = pd.read_csv(args.reactome_file, sep='\t', header=None)
        reactome_info.rename(columns={reactome_info.columns[0]: 'ensembl_gene_id', reactome_info.columns[1]: 'reactome_ID', reactome_info.columns[2]: 'URL', reactome_info.columns[3]: 'pathway', reactome_info.columns[4]: 'evidence', reactome_info.columns[5]: 'species'}, inplace=True)
        reactome_info = reactome_info[reactome_info.species == args.species]

        # Get ENSG-Gene_name conversion from the BioMart table and connect it with
        # the reactome dataframe
        # The Reactome file names the genes by their Ensembl gene ID, so the table always needs both columns
        gene_name_table = read_biomart_table(args.biomart_table, "layer_reactome", ['Gene stable ID', 'Gene name'])[['Gene stable ID', 'Gene name']].drop_duplicates()
        gene_name_table.rename(columns={'Gene stable ID': 'ensembl_gene_id', 'Gene name': 'gene_name'}, inplace=True)
        gene_name_table = gene_name_table.dropna()
        reactome_info = pd.merge(reactome_info, gene_name_table, how='inner', on='ensembl_gene_id')
        
        # Select the appropriate gene identifier column based on the database choice
        table_columns = biomart_gene_columns(args.db, args.gene_column)
        gene_columns = [{"Gene stable ID": "ensembl_gene_id", "Gene name": "gene_name"}[column] for column in table_columns]
        # Reactome lists a gene-pathway pair once per evidence code (IEA, TAS), and a gene name can have
        # several Ensembl IDs, so the same pathway was written several times for one transcript
        reactome_tables = [(gene_column, reactome_info.drop_duplicates([gene_column, "reactome_ID"])) for gene_column in gene_columns]

        # For each transcript, annotate Reactome entries linked to its associated gene 
        with open(args.output, "w") as output_file:
            logging.info(f"Starting Reactome conversion to GTF {args.output}")
            output_file_tsv = csv.writer(output_file, delimiter="\t")
            genes_found = set()
            for transcript, info in transcript_info.items():
                select_gene = rows_of_gene(reactome_tables, info["ref_gene_name"], without_version=args.gene_column == "any")
                if select_gene.empty:
                    continue
                genes_found.add(info["ref_gene_name"])
                select_gene_dict = select_gene.to_dict(orient="records")
                for record in select_gene_dict:  
                    reactome_id = record["reactome_ID"]
                    pathway = record["pathway"]
                    write_output(transcript,reactome_id, pathway, output_file_tsv)
        log_genes_found("layer_reactome", len(genes_found), {info["ref_gene_name"] for info in transcript_info.values()},
                        table_columns, args.biomart_table)

    except Exception as ex:
        logging.error(str(ex), exc_info=True)
        sys.exit(os.EX_SOFTWARE)

    sys.exit(os.EX_OK)

if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()

