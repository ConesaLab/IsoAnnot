import os
import sys
import tempfile
import pytest

# Add scripts directory to path
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "scripts")))

from gff3_to_gtf import convert_gff3_to_gtf, parse_gff3_attributes, clean_attribute_value


def test_clean_attribute_value():
    assert clean_attribute_value("gene:AT1G01010") == "AT1G01010"
    assert clean_attribute_value("transcript:AT1G01010.1") == "AT1G01010.1"
    assert clean_attribute_value("rna-NM_001001.1") == "NM_001001.1"
    assert clean_attribute_value("custom_gene_1") == "custom_gene_1"


def test_parse_gff3_attributes():
    attr_str = "ID=transcript:TX1;Parent=gene:GENE1;Name=FOO;biotype=protein_coding"
    parsed = parse_gff3_attributes(attr_str)
    assert parsed["ID"] == "transcript:TX1"
    assert parsed["Parent"] == "gene:GENE1"
    assert parsed["Name"] == "FOO"


def test_convert_ensembl_gff3_to_gtf():
    gff3_content = (
        "##gff-version 3\n"
        "1\tEnsembl\tgene\t1000\t5000\t.\t+\t.\tID=gene:AT1G01010;Name=ANAC001;biotype=protein_coding\n"
        "1\tEnsembl\tmRNA\t1000\t5000\t.\t+\t.\tID=transcript:AT1G01010.1;Parent=gene:AT1G01010;Name=ANAC001\n"
        "1\tEnsembl\texon\t1000\t1500\t.\t+\t.\tID=exon:AT1G01010.1-1;Parent=transcript:AT1G01010.1\n"
        "1\tEnsembl\texon\t2000\t5000\t.\t+\t.\tID=exon:AT1G01010.1-2;Parent=transcript:AT1G01010.1\n"
    )

    with tempfile.NamedTemporaryFile("w+", delete=False, suffix=".gff3") as in_f, \
         tempfile.NamedTemporaryFile("w+", delete=False, suffix=".gtf") as out_f:
        in_f.write(gff3_content)
        in_f.flush()
        in_path, out_path = in_f.name, out_f.name

    try:
        count = convert_gff3_to_gtf(in_path, out_path)
        assert count == 4

        with open(out_path, "r") as res_f:
            lines = [l.strip() for l in res_f if l.strip()]

        assert 'gene_id "AT1G01010";' in lines[1]
        assert 'transcript_id "AT1G01010.1";' in lines[1]
        assert 'gene_name "ANAC001";' in lines[1]
        assert lines[1].split("\t")[2] == "transcript"

        assert 'gene_id "AT1G01010";' in lines[2]
        assert 'transcript_id "AT1G01010.1";' in lines[2]
        assert lines[2].split("\t")[2] == "exon"
    finally:
        if os.path.exists(in_path):
            os.remove(in_path)
        if os.path.exists(out_path):
            os.remove(out_path)


def test_convert_refseq_gff3_to_gtf():
    gff3_content = (
        "##gff-version 3\n"
        "NC_000001.11\tRefSeq\tgene\t100\t2000\t.\t-\t.\tID=gene-GENE2;gene_id=GENE2;Name=BRCA1\n"
        "NC_000001.11\tRefSeq\tmRNA\t100\t2000\t.\t-\t.\tID=rna-NM_001;Parent=gene-GENE2;Name=NM_001\n"
        "NC_000001.11\tRefSeq\texon\t100\t500\t.\t-\t.\tID=exon-NM_001-1;Parent=rna-NM_001\n"
    )

    with tempfile.NamedTemporaryFile("w+", delete=False, suffix=".gff3") as in_f, \
         tempfile.NamedTemporaryFile("w+", delete=False, suffix=".gtf") as out_f:
        in_f.write(gff3_content)
        in_f.flush()
        in_path, out_path = in_f.name, out_f.name

    try:
        count = convert_gff3_to_gtf(in_path, out_path)
        assert count == 3

        with open(out_path, "r") as res_f:
            lines = [l.strip() for l in res_f if l.strip()]

        assert 'gene_id "GENE2";' in lines[1]
        assert 'transcript_id "NM_001";' in lines[1]
        assert lines[1].split("\t")[2] == "transcript"
    finally:
        if os.path.exists(in_path):
            os.remove(in_path)
        if os.path.exists(out_path):
            os.remove(out_path)
