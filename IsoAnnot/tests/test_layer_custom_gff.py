#!/usr/bin/env python3
"""
Unit tests for IsoAnnot/scripts/layer_custom_gff.py
Tests feature parsing, PosType dynamic auto-inference, and GTF layer formatting.
"""

import os
import sys
import tempfile
import pytest

# Ensure scripts directory is on PATH
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "scripts")))

from layer_custom_gff import infer_pos_type, parse_attributes_to_dict, process_custom_gff


def test_infer_pos_type_explicit():
    attrs = {"PosType": "P", "ID": "feat1"}
    assert infer_pos_type("chr1", "exon", attrs) == "P"


def test_infer_pos_type_feature_matching():
    assert infer_pos_type("chr1", "exon", {}) == "G"
    assert infer_pos_type("chr1", "promoter", {}) == "G"
    assert infer_pos_type("transcript_1", "motif", {}) == "T"
    assert infer_pos_type("transcript_1", "m6A_site", {}) == "T"
    assert infer_pos_type("protein_1", "domain", {}) == "P"
    assert infer_pos_type("protein_1", "active_site", {}) == "P"
    assert infer_pos_type("any", "pathway", {}) == "N"


def test_infer_pos_type_seqname_context():
    contigs = {"chr1", "chr2", "NC_000001.11"}
    transcripts = {"PB.1.1", "PB.2.1"}

    assert infer_pos_type("chr1", "custom_feature", {}, contig_set=contigs) == "G"
    assert infer_pos_type("PB.1.1", "custom_feature", {}, transcript_set=transcripts) == "T"
    assert infer_pos_type("unknown_seq", "custom_feature", {}) == "N"


def test_parse_attributes_to_dict():
    attr_str = "ID=domain1; Name=PfamDomain; PosType=P; Note=\"Test note\""
    parsed = parse_attributes_to_dict(attr_str)
    assert parsed["ID"] == "domain1"
    assert parsed["Name"] == "PfamDomain"
    assert parsed["PosType"] == "P"
    assert parsed["Note"] == "Test note"


def test_process_custom_gff_end_to_end():
    gff_content = (
        "##gff-version 3\n"
        "chr1\tMyLab\tpromoter\t100\t500\t.\t+\t.\tID=prom1; Name=CustomPromoter\n"
        "PB.1.1\tMyLab\tm6A_site\t250\t251\t.\t+\t.\tID=m6a_1; transcript_id=PB.1.1\n"
        "PB.1.1\tMyLab\tcustom_domain\t10\t50\t.\t+\t.\tID=dom1; PosType=P\n"
    )

    with tempfile.NamedTemporaryFile("w+", delete=False, suffix=".gff3") as tmp_gff, \
         tempfile.NamedTemporaryFile("w+", delete=False, suffix=".gtf") as tmp_out:

        tmp_gff.write(gff_content)
        tmp_gff.flush()

        process_custom_gff(
            custom_gff_path=tmp_gff.name,
            classification_path=None,
            gtf_path=None,
            output_path=tmp_out.name
        )

        with open(tmp_out.name, "r") as res:
            lines = [l.strip() for l in res if l.strip()]

        assert len(lines) == 3
        # Check PosType tags in attributes
        assert "PosType=G" in lines[0]
        assert "PosType=T" in lines[1]
        assert "PosType=P" in lines[2]

        os.remove(tmp_gff.name)
        os.remove(tmp_out.name)
