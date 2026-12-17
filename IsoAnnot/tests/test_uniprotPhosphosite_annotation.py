import ast
import os
import re
import sys

import pytest

main_path = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "scripts"))
sys.path.insert(0, main_path)

from IsoAnnot import UNIPROT_ANCHOR_DEFAULT
from uniprotPhosphosite_annotation import get_codon_numbering, get_first_codon_phase

# NM_900001.1 of the synthetic dataset, as gtfToGenePred -genePredExt writes it (0-based starts).
GENEPRED_NM_900001 = "NM_900001.1\tNC_000001.11\t+\t1000\t3400\t1100\t3203\t3\t1000,2000,3000,\t1200,2150,3400,\t0\tSYNA\tcmpl\tcmpl\t0,-1,-1,\n"


def test_refseq_mode_projects_motifs_from_the_ensembl_genome(run_script, synthetic_dir, tmp_path):
    """The motif file is on Ensembl chromosome "1"; RefSeq transcripts on NC_000001.11 must still get the motif."""
    genepred = tmp_path / "refseq.genepred"
    genepred.write_text(GENEPRED_NM_900001)
    # Serine 6 of NP_900001.1 (MDQLNS...) is the codon 1116-1118 of chromosome 1, in the first CDS exon.
    motifs = tmp_path / "uniprot_gcord_domainGenomic.txt"
    motifs.write_text("\t".join(["MOD_RES", "Phosphoserine", "1", "+", ".", ".", "1116", "1118", ".", ".", "S",
                                 "UniProtKB", "P0SYA1", "NP_900001"]) + "\n")
    output = tmp_path / "uniprot_Phosphosite_info.txt"
    result = run_script("uniprotPhosphosite_annotation.py", "--orf_fasta", synthetic_dir / "refseq_protein.faa",
                        "--classification_file", synthetic_dir / "refseq_sqanti_classification.txt",
                        "--genepred_file", genepred, "--uniprotmotif_file", motifs,
                        "--chr_ref", synthetic_dir / "chr2acc", "--keep_version", "True", "--db", "refseq",
                        "--biomart_host", "https://www.ensembl.org", "--output", output)
    assert result.returncode == 0, result.stderr
    assert output.read_text().splitlines() == [
        "NM_900001.1\tUniProtKB/Swiss-Prot_Phosphosite\tPTM\t6\t6\t.\t.\t.\t"
        "ID=Phosphoserine; Name=Phosphoserine; Desc=Phosphoserine_UniProtKB"]


def motif_line(feature, description, start, end, sequence, protein_id, strand="+"):
    """One line of uniprot_gcord_domainGenomic.txt, on Ensembl chromosome 1."""
    return "\t".join([feature, description, "1", strand, ".", ".", str(start), str(end), ".", ".", sequence,
                      "SwissProt", "P0SYA1", protein_id]) + "\n"


def run_long_read_isoform(run_script, synthetic_dir, tmp_path, motif_lines, assoc_lines, *options):
    """
    Runs the script in mytranscripts mode on PB.1.1, a long-read isoform with the exons and the ORF of
    NM_900001.1 (protein MDQLNSAS...), and returns the output lines.
    """
    genepred = tmp_path / "mytranscripts.genepred"
    genepred.write_text(GENEPRED_NM_900001.replace("NM_900001.1\tNC_000001.11", "PB.1.1\t1"))
    classification = tmp_path / "sqanti_classification.txt"
    classification.write_text("isoform\tcoding\tCDS_start\tCDS_end\nPB.1.1\tcoding\t101\t550\n")
    protein = [line for line in (synthetic_dir / "refseq_protein.faa").read_text().split(">") if line.startswith("NP_900001.1")][0]
    orfs = tmp_path / "final_sqanti_corrected.faa"
    orfs.write_text(">PB.1.1 synthetic ORF\n" + protein.split("\n", 1)[1])
    motifs = tmp_path / "uniprot_gcord_domainGenomic.txt"
    motifs.write_text("".join(motif_lines))
    assoc = tmp_path / "protein_assoc_data.txt"
    assoc.write_text("".join(assoc_lines))
    output = tmp_path / "uniprot_Phosphosite_info.txt"
    result = run_script("uniprotPhosphosite_annotation.py", "--orf_fasta", orfs, "--classification_file", classification,
                        "--genepred_file", genepred, "--uniprotmotif_file", motifs, "--chr_ref", synthetic_dir / "chr2acc",
                        "--protein_association", assoc, "--keep_version", "True", "--db", "mytranscripts",
                        "--biomart_host", "www.ensembl.org", "--output", output, *options)
    assert result.returncode == 0, result.stderr
    if options:
        return output.read_text().splitlines(), result.stderr
    return output.read_text().splitlines()


PHOSPHOSERINE_6 = ("PB.1.1\tUniProtKB/Swiss-Prot_Phosphosite\tPTM\t6\t6\t.\t.\t.\t"
                   "ID=Phosphoserine; Name=Phosphoserine; Desc=Phosphoserine_SwissProt")


def test_reference_mode_only_gives_a_transcript_the_motifs_of_its_protein(run_script, synthetic_dir, tmp_path):
    """Motifs are looked up by protein ID: the serine of another protein at the same codon is not written."""
    genepred = tmp_path / "refseq.genepred"
    genepred.write_text(GENEPRED_NM_900001)
    motifs = tmp_path / "uniprot_gcord_domainGenomic.txt"
    motifs.write_text(motif_line("MOD_RES", "N-acetylserine", 1116, 1118, "S", "NP_900009")
                      + motif_line("MOD_RES", "Phosphoserine", 1116, 1118, "S", "NP_900001"))
    output = tmp_path / "uniprot_Phosphosite_info.txt"
    result = run_script("uniprotPhosphosite_annotation.py", "--orf_fasta", synthetic_dir / "refseq_protein.faa",
                        "--classification_file", synthetic_dir / "refseq_sqanti_classification.txt",
                        "--genepred_file", genepred, "--uniprotmotif_file", motifs,
                        "--chr_ref", synthetic_dir / "chr2acc", "--keep_version", "True", "--db", "refseq",
                        "--biomart_host", "www.ensembl.org", "--output", output)
    assert result.returncode == 0, result.stderr
    assert output.read_text().splitlines() == [PHOSPHOSERINE_6.replace("PB.1.1", "NM_900001.1")]


def test_novel_long_read_orf_gets_the_motifs_it_overlaps(run_script, synthetic_dir, tmp_path):
    """
    A novel ORF has no protein to look up, so its motifs are found by position: the serine inside its
    CDS is written, the one 5 Mb away (another genomic bin) and the one on the other strand are not.
    """
    lines = run_long_read_isoform(run_script, synthetic_dir, tmp_path,
                                  [motif_line("MOD_RES", "Phosphoserine", 1116, 1118, "S", "ENSP_OTHER"),
                                   motif_line("MOD_RES", "Phosphoserine", 1116, 1118, "S", "ENSP_MINUS", strand="-"),
                                   motif_line("MOD_RES", "Phosphoserine", 5001116, 5001118, "S", "ENSP_FAR")],
                                  ["PB.1.1\tProtein_PB.1.1\tnovel\tsequence\n"])
    assert lines == [PHOSPHOSERINE_6]


def test_matched_long_read_orf_does_not_reuse_the_position_of_the_previous_motif(run_script, synthetic_dir, tmp_path):
    """
    The second motif of the matched protein lies in an intron of PB.1.1. It used to be written at the
    position of the motif before it (serine 6), because the residue there is also a serine.
    """
    lines = run_long_read_isoform(run_script, synthetic_dir, tmp_path,
                                  [motif_line("MOD_RES", "Phosphoserine", 1116, 1118, "S", "NP_900001"),
                                   motif_line("MOD_RES", "N-acetylserine", 1500, 1502, "S", "NP_900001")],
                                  ["PB.1.1\tP0SYA1\tswissprot\tsequence\n", "PB.1.1\tNP_900001\trefseq\tsequence\n"])
    assert lines == [PHOSPHOSERINE_6]


def test_matched_long_read_orf_with_versioned_refseq_id(run_script, synthetic_dir, tmp_path):
    """
    protein_assoc has the RefSeq IDs with their version and the motifs don't (NP_900001.1 and NP_900001):
    the ORF still gets the motifs of its protein.
    """
    lines = run_long_read_isoform(run_script, synthetic_dir, tmp_path,
                                  [motif_line("MOD_RES", "Phosphoserine", 1116, 1118, "S", "NP_900001")],
                                  ["PB.1.1\tP0SYA1\tswissprot\tsequence\n", "PB.1.1\tNP_900001.1\trefseq\tsequence\n"])
    assert lines == [PHOSPHOSERINE_6]


def run_refseq_motifs(run_script, synthetic_dir, tmp_path, motif_lines, *options):
    """Runs the script in refseq mode on NM_900001.1 with the given motifs, and returns the output lines and the log."""
    genepred = tmp_path / "refseq.genepred"
    genepred.write_text(GENEPRED_NM_900001)
    motifs = tmp_path / "uniprot_gcord_domainGenomic.txt"
    motifs.write_text("".join(motif_lines))
    output = tmp_path / "uniprot_Phosphosite_info.txt"
    result = run_script("uniprotPhosphosite_annotation.py", "--orf_fasta", synthetic_dir / "refseq_protein.faa",
                        "--classification_file", synthetic_dir / "refseq_sqanti_classification.txt",
                        "--genepred_file", genepred, "--uniprotmotif_file", motifs,
                        "--chr_ref", synthetic_dir / "chr2acc", "--keep_version", "True", "--db", "refseq",
                        "--biomart_host", "www.ensembl.org", "--output", output, *options)
    assert result.returncode == 0, result.stderr
    return output.read_text().splitlines(), result.stderr


def test_note_in_brackets_before_the_residue_is_not_part_of_the_id(run_script, synthetic_dir, tmp_path):
    """tappAS rejects IDs with spaces: "(Microbial infection) Phosphoserine" was written whole as the ID."""
    lines, log = run_refseq_motifs(run_script, synthetic_dir, tmp_path,
                                   [motif_line("MOD_RES", "(Microbial infection) Phosphoserine; by host", 1116, 1118, "S", "NP_900001")])
    assert lines == ["NM_900001.1\tUniProtKB/Swiss-Prot_Phosphosite\tPTM\t6\t6\t.\t.\t.\t"
                     "ID=Phosphoserine; Name=Phosphoserine; Desc=(Microbial Infection) Phosphoserine_SwissProt"]
    assert "ID with spaces" not in log


def test_any_other_id_with_spaces_is_joined_and_reported_once(run_script, synthetic_dir, tmp_path):
    """A wording that no rule covers still gives an ID tappAS accepts, and one warning with the count."""
    lines, log = run_refseq_motifs(run_script, synthetic_dir, tmp_path,
                                   [motif_line("MOD_RES", "Phosphoserine or phosphothreonine; alternate", 1116, 1118, "S", "NP_900001")])
    assert lines == ["NM_900001.1\tUniProtKB/Swiss-Prot_Phosphosite\tPTM\t6\t6\t.\t.\t.\t"
                     "ID=Phosphoserine_Or_Phosphothreonine; Name=Phosphoserine_Or_Phosphothreonine; "
                     "Desc=Phosphoserine Or Phosphothreonine_SwissProt"]
    assert log.count("ID with spaces") == 1 and "1 UniProt features had an ID with spaces" in log


@pytest.mark.parametrize("description, desc", [
    ("N-linked (GlcNAc...) asparagine", "N-Linked (Glcnac...) Asparagine"),
    ("N-linked (GlcNAc...) (complex) asparagine; by host. Other note", "N-Linked (Glcnac...) (Complex) Asparagine"),
    ("N-linked (GlcNAc...) asparagine {ECO:0000255}", "N-Linked (Glcnac...) Asparagine "),
    ("N-linked (GlcNAc) asparagine. Other note", "N-Linked (Glcnac) Asparagine"),
    ("N-linked (GlcNAc....) asparagine", "N-Linked (Glcnac...")])
def test_three_dots_do_not_end_the_description(run_script, synthetic_dir, tmp_path, description, desc):
    """
    The description ended at the first full stop, so "N-linked (GlcNAc...) asparagine" was written as
    "N-Linked (Glcnac". A single full stop, a semicolon and "{" still end it. Asparagine 5 of NP_900001 is the
    codon 1113-1115.
    """
    lines, log = run_refseq_motifs(run_script, synthetic_dir, tmp_path,
                                   [motif_line("CARBOHYD", description, 1113, 1115, "N", "NP_900001")])
    assert lines == [f"NM_900001.1\tUniProtKB/Swiss-Prot_Phosphosite\tPTM\t5\t5\t.\t.\t.\tID=Carbohyd; Name=Carbohyd; Desc={desc}_SwissProt"]


@pytest.mark.parametrize("feature, description, desc", [
    ("DISULFID", "ECO:0000269|PubMed:12888274,ECO:0007744|PDB:1N2K", "Disulfide bond"),
    ("DISULFID", "Interchain. ECO:0000269|PubMed:21908432", "Interchain"),
    ("DNA_BIND", "", "DNA binding"),
    ("ACT_SITE", "", "Active site"),
    ("ACT_SITE", "Nucleophile. ECO:0000255", "Nucleophile"),
    ("COILED", "", "Regions of coiled coil within the protein"),
    ("COILED", "ECO:0000255", "Regions of coiled coil within the protein")])
def test_feature_without_text_is_described_by_its_type(run_script, synthetic_dir, tmp_path, feature, description, desc):
    """
    UniProt gives many features only the code of their evidence, or nothing. The code was written as the description
    ("Eco:0000269|Pubmed:12888274"), and the description was empty when there was no code ("Desc=_SwissProt").
    """
    lines, log = run_refseq_motifs(run_script, synthetic_dir, tmp_path,
                                   [motif_line(feature, description, 1113, 1115, "N", "NP_900001")])
    assert [line.split("Desc=")[1] for line in lines] == [f"{desc}_SwissProt"]


def test_every_uniprot_feature_type_has_a_description():
    """A type added to the features that are read needs its name: without it, a feature with no text stops the run."""
    source = open(os.path.join(main_path, "uniprotPhosphosite_annotation.py")).read()
    allowed = ast.literal_eval(re.search(r"allowed_features = (\[.*?\])", source, re.S).group(1))
    names = ast.literal_eval(re.search(r"feature_type_names = (\{.*?\})", source, re.S).group(1))
    assert set(allowed) - set(names) == {"COILED"}


def psp_line(description, start, end, sequence, protein_id):
    """One PhosphoSitePlus line of uniprot_gcord_domainGenomic.txt, as uniprotPhosphosite_genomicCoordinates.py writes it."""
    return "\t".join(["MOD_RES", description, "1", "+", str(start), str(end), str(start), str(end), "1", "3", sequence,
                      "PhosphositePlus", "P0SYA1", protein_id, f"{sequence}6-p"]) + "\n"


# Serine 6 of NP_900001.1 (codon 1116-1118) with three modifications: a phosphorylation in both sources,
# an acetylation only in Swiss-Prot and a methylation whose degree differs between the sources
BOTH_SOURCES = [motif_line("MOD_RES", "Phosphoserine; by PKA", 1116, 1118, "S", "NP_900001"),
                psp_line("phosphoserine", 1116, 1118, "S", "NP_900001"),
                motif_line("MOD_RES", "N-acetylserine", 1116, 1118, "S", "NP_900001"),
                motif_line("MOD_RES", "N6,N6-dimethylserine", 1116, 1118, "S", "NP_900001"),
                psp_line("methylserine", 1116, 1118, "S", "NP_900001")]
ROW = "NM_900001.1\tUniProtKB/Swiss-Prot_Phosphosite\tPTM\t6\t6\t.\t.\t.\t"
SWISSPROT_ROWS = [ROW + "ID=Phosphoserine; Name=Phosphoserine; Desc=Phosphoserine_SwissProt",
                  ROW + "ID=Acetylation; Name=Acetylation; Desc=N-Acetylserine_SwissProt",
                  ROW + "ID=Methylation; Name=Methylation; Desc=N6,N6-Dimethylserine_SwissProt"]
METHYLSERINE = ROW + "ID=Methylation; Name=Methylation; Desc=Methylserine_PhosphositePlus"


def test_ptm_reported_by_both_sources_is_written_once_as_swissprot(run_script, synthetic_dir, tmp_path):
    """
    The phosphoserine of PhosphoSitePlus is left out, because Swiss-Prot has it. Its methylserine stays:
    the Swiss-Prot row at that residue is a dimethylation, which is another modification.
    """
    lines, log = run_refseq_motifs(run_script, synthetic_dir, tmp_path, BOTH_SOURCES)
    assert sorted(lines) == sorted(SWISSPROT_ROWS + [METHYLSERINE])
    assert "1 PhosphoSitePlus modifications were left out" in log


def test_keep_both_sources_writes_the_ptm_once_for_each_source(run_script, synthetic_dir, tmp_path):
    lines, log = run_refseq_motifs(run_script, synthetic_dir, tmp_path, BOTH_SOURCES, "--keep_both_sources")
    assert sorted(lines) == sorted(SWISSPROT_ROWS + [METHYLSERINE, ROW + "ID=Phosphoserine; Name=Phosphoserine; Desc=Phosphoserine_PhosphositePlus"])


GENEPRED_ENST_1 = GENEPRED_NM_900001.replace("NM_900001.1\tNC_000001.11", "ENST00000000001\t1")


def run_ensembl(run_script, synthetic_dir, tmp_path, genepred_text, keep_version="False", classification=None):
    """Runs the script in Ensembl mode with a phosphoserine on serine 6 of ENSP00000000001."""
    genepred = tmp_path / "ensembl.genepred"
    genepred.write_text(genepred_text)
    motifs = tmp_path / "uniprot_gcord_domainGenomic.txt"
    motifs.write_text(motif_line("MOD_RES", "Phosphoserine", 1116, 1118, "S", "ENSP00000000001"))
    output = tmp_path / "uniprot_Phosphosite_info.txt"
    result = run_script("uniprotPhosphosite_annotation.py", "--orf_fasta", synthetic_dir / "ensembl_pep.fa",
                        "--classification_file", classification or synthetic_dir / "ensembl_sqanti_classification.txt",
                        "--genepred_file", genepred, "--uniprotmotif_file", motifs,
                        "--chr_ref", synthetic_dir / "chr2acc", "--keep_version", keep_version, "--db", "ensembl",
                        "--biomart_host", "e115.ensembl.org", "--output", output)
    return result, output


@pytest.mark.parametrize("keep_version", ["False", "True"])
def test_ensembl_protein_is_found_whatever_transcript_versioned_says(run_script, synthetic_dir, tmp_path, keep_version):
    """
    The Ensembl protein FASTA has versions (ENSP00000000001.2) and the classification does not. With
    transcript_versioned: True in an Ensembl config no transcript found its protein, and the layer was empty.
    """
    result, output = run_ensembl(run_script, synthetic_dir, tmp_path, GENEPRED_ENST_1, keep_version)
    assert result.returncode == 0, result.stderr
    assert output.read_text().splitlines() == [PHOSPHOSERINE_6.replace("PB.1.1", "ENST00000000001")]
    assert "the UniProt layer will be empty" not in result.stderr


def test_warns_when_no_coding_transcript_has_its_protein(run_script, synthetic_dir, tmp_path):
    """A classification and a protein FASTA of different annotations give an empty layer: it is said once."""
    classification = tmp_path / "classification.txt"
    classification.write_text((synthetic_dir / "ensembl_sqanti_classification.txt").read_text().replace("\tENSP0000", "\tOTHERP0000"))
    result, output = run_ensembl(run_script, synthetic_dir, tmp_path, GENEPRED_ENST_1, classification=classification)
    assert result.returncode == 0, result.stderr
    assert output.read_text() == ""
    assert result.stderr.count("coding transcripts of") == 1
    assert "has its protein in the protein FASTA, so the UniProt layer will be empty" in result.stderr


def test_stops_when_the_table_does_not_know_the_chromosomes_of_the_transcripts(run_script, synthetic_dir, tmp_path):
    """Transcripts on chromosomes that chr2acc can't translate got no motif, without an error."""
    result, output = run_ensembl(run_script, synthetic_dir, tmp_path, GENEPRED_ENST_1.replace("\t1\t+", "\tNW_999999.1\t+"))
    assert result.returncode != 0
    assert "Critical Error in uniprotPhosphosite_annotation.py: 1/1 chromosome lookups failed" in result.stderr


@pytest.mark.parametrize("motif_protein, assoc_lines", [
    # The UniProt entry was placed on the genome through the ORF of the isoform itself
    ("PB.1.1", ["PB.1.1\tP0SYA1\tswissprot\tsequence\n"]),
    # or through the protein of the custom annotation with the same sequence, whose ID keeps its dots
    ("MYGENE1.t1.p1", ["PB.1.1\tP0SYA1\tswissprot\tsequence\n", "PB.1.1\tMYGENE1.t1.p1\tcustom\tsequence\n"]),
])
def test_matched_long_read_orf_without_ensembl_or_refseq(run_script, synthetic_dir, tmp_path, motif_protein, assoc_lines):
    """
    A run with no database: an ORF with the sequence of a UniProt entry has no Ensembl or RefSeq protein
    to look its motifs up by. It gets the motifs placed through itself or through a protein of the custom
    annotation, and not the motif of another protein at the same codon.
    """
    lines = run_long_read_isoform(run_script, synthetic_dir, tmp_path,
                                  [motif_line("MOD_RES", "Phosphoserine", 1116, 1118, "S", motif_protein),
                                   motif_line("MOD_RES", "N-acetylserine", 1116, 1118, "S", "PB.9.1")],
                                  assoc_lines)
    assert lines == [PHOSPHOSERINE_6]


### Features that do not come from a protein matched to UniProt by its ID or by its whole sequence ###

POSITION_NOTE = " (by position)"


def match_table(tmp_path, rows):
    """The table of uniprotPhosphosite_genomicCoordinates.py (--output_match) with the given (protein, match) rows."""
    table = tmp_path / "uniprot_protein_match.tsv"
    table.write_text("protein\tmatch\tuniprot\tuniprot_residues\n"
                     + "".join(f"{protein}\t{match}\tNA\tNA\n" for protein, match in rows))
    return table


def test_feature_placed_through_a_piece_of_a_uniprot_protein_says_so_in_desc(run_script, synthetic_dir, tmp_path):
    """The note is in Desc, which tappAS shows. The ID stays the one of any other phosphoserine, without spaces."""
    fragment_row = motif_line("MOD_RES", "Phosphoserine", 1116, 1118, "S", "NP_900001").rstrip("\n") + "\t\tfragment:P0SYA1\n"
    lines, log = run_refseq_motifs(run_script, synthetic_dir, tmp_path, [fragment_row])
    assert lines == [PHOSPHOSERINE_6.replace("PB.1.1", "NM_900001.1") + " (piece of P0SYA1)"]


@pytest.mark.parametrize("match", ["none", "several_fragments"])
def test_protein_without_a_match_gets_the_features_in_its_reading_frame(run_script, synthetic_dir, tmp_path, match):
    """
    NP_900001 has no match to UniProt, and other proteins place features inside its CDS. It gets the ones whose
    codons are codons of NM_900001.1, also through the first intron (leucine 34 is the codon 1200,2001-2002), once
    each. It does not get the serine one base later, which is the same residue only by chance, nor the features
    on the other strand, of another residue, or through an intron that it does not have.
    """
    motifs = [motif_line("MOD_RES", "Phosphoserine", 1116, 1118, "S", "NP_900009"),
              motif_line("MOD_RES", "Phosphoserine", 1116, 1118, "S", "XP_900010"),
              motif_line("SITE", "Cleavage", "1200,2001", "1200,2002", "L", "NP_900009"),
              motif_line("MOD_RES", "N-acetylserine", 1117, 1119, "S", "NP_900009"),
              motif_line("MOD_RES", "O-acetylserine", 1116, 1118, "S", "NP_900009", strand="-"),
              motif_line("MOD_RES", "Phosphothreonine", 1116, 1118, "T", "NP_900009"),
              motif_line("REGION", "Disordered", "1198,2501", "1200,2503", "LY", "NP_900009")]
    lines, log = run_refseq_motifs(run_script, synthetic_dir, tmp_path, motifs,
                                   "--protein_match", match_table(tmp_path, [("NP_900001", match), ("NP_900009", "id")]))
    assert lines == [PHOSPHOSERINE_6.replace("PB.1.1", "NM_900001.1") + POSITION_NOTE,
                     "NM_900001.1\tUniProtKB/Swiss-Prot_Phosphosite\tMOTIF\t34\t34\t.\t.\t.\t"
                     "ID=Site; Name=Site; Desc=Cleavage_SwissProt" + POSITION_NOTE]
    assert "1 transcripts whose protein has no match to UniProt got 2 features by genome position" in log


def test_feature_by_position_has_one_note_when_it_was_placed_through_a_piece(run_script, synthetic_dir, tmp_path):
    fragment_row = motif_line("MOD_RES", "Phosphoserine", 1116, 1118, "S", "XP_900010").rstrip("\n") + "\t\tfragment:P0SYA1\n"
    lines, log = run_refseq_motifs(run_script, synthetic_dir, tmp_path, [fragment_row],
                                   "--protein_match", match_table(tmp_path, [("NP_900001", "none")]))
    assert lines == [PHOSPHOSERINE_6.replace("PB.1.1", "NM_900001.1") + POSITION_NOTE]


def test_nothing_is_placed_by_position_without_the_match_table(run_script, synthetic_dir, tmp_path):
    """Without the table (uniprot_match links or sequence) a protein only gets the features placed through itself."""
    lines, log = run_refseq_motifs(run_script, synthetic_dir, tmp_path,
                                   [motif_line("MOD_RES", "Phosphoserine", 1116, 1118, "S", "NP_900009")])
    assert lines == []


@pytest.mark.parametrize("match", ["id", "id_isoform", "sequence", "fragment"])
def test_matched_protein_without_features_gets_them_by_position(run_script, synthetic_dir, tmp_path, match):
    """
    The match of NP_900001 gives it nothing: UniProt lists it for an unreviewed entry without features (id), or for
    an alternative isoform of an entry whose canonical sequence has no protein matched by ID (id_isoform); it has the
    sequence of an entry without features (sequence); or it is a piece of a UniProt protein with no feature inside
    it (fragment). It is treated as a protein without a match, and gets the features that other proteins place at
    its codons.
    """
    motifs = [motif_line("MOD_RES", "Phosphoserine", 1116, 1118, "S", "NP_900009"),
              motif_line("MOD_RES", "N-acetylserine", 1117, 1119, "S", "NP_900009")]
    lines, log = run_refseq_motifs(run_script, synthetic_dir, tmp_path, motifs,
                                   "--protein_match", match_table(tmp_path, [("NP_900001", match), ("NP_900009", "id")]))
    assert lines == [PHOSPHOSERINE_6.replace("PB.1.1", "NM_900001.1") + POSITION_NOTE]
    assert (f"1 transcripts have a protein matched to UniProt ({match}) that gets no features through that match. 1 of them "
            "got 1 features by genome position") in log


@pytest.mark.parametrize("match", ["id", "id_isoform", "sequence", "fragment"])
def test_matched_protein_with_one_feature_takes_nothing_by_position(run_script, synthetic_dir, tmp_path, match):
    """A protein that gets a feature through its match takes nothing by position: its lines do not change."""
    motifs = [motif_line("SITE", "Cleavage", 1110, 1112, "L", "NP_900001"),
              motif_line("MOD_RES", "Phosphoserine", 1116, 1118, "S", "NP_900009")]
    lines, log = run_refseq_motifs(run_script, synthetic_dir, tmp_path, motifs,
                                   "--protein_match", match_table(tmp_path, [("NP_900001", match)]))
    assert lines == ["NM_900001.1\tUniProtKB/Swiss-Prot_Phosphosite\tMOTIF\t4\t4\t.\t.\t.\tID=Site; Name=Site; Desc=Cleavage_SwissProt"]


@pytest.mark.parametrize("match", ["id", "id_isoform", "sequence"])
def test_matched_long_read_orf_without_features_gets_them_by_position(run_script, synthetic_dir, tmp_path, match):
    """
    The ORF has the sequence of ENSP_ISOFORM, which is matched by ID and places no feature (id, id_isoform), or the
    sequence of a UniProt entry without features (sequence). Without the table the ORF gets nothing, as before.
    """
    motifs = [motif_line("MOD_RES", "Phosphoserine", 1116, 1118, "S", "ENSP_OTHER")]
    assoc = ["PB.1.1\tP0SYA1\tswissprot\tsequence\n", "PB.1.1\tENSP_ISOFORM\tensembl\tsequence\n"]
    assert run_long_read_isoform(run_script, synthetic_dir, tmp_path, motifs, assoc) == []
    lines, log = run_long_read_isoform(run_script, synthetic_dir, tmp_path, motifs, assoc,
                                       "--protein_match", match_table(tmp_path, [("PB.1.1", match)]))
    assert lines == [PHOSPHOSERINE_6 + POSITION_NOTE]


def test_novel_long_read_orf_does_not_get_a_feature_in_another_reading_frame(run_script, synthetic_dir, tmp_path):
    """
    The acetylserine is one base after the codon of serine 6. The base 1117 is in that codon, so the feature was
    written on serine 6: only the residue was compared, and it is the same by chance.
    """
    lines, log = run_long_read_isoform(run_script, synthetic_dir, tmp_path,
                                       [motif_line("MOD_RES", "Phosphoserine", 1116, 1118, "S", "ENSP_OTHER"),
                                        motif_line("MOD_RES", "N-acetylserine", 1117, 1119, "S", "ENSP_OTHER")],
                                       ["PB.1.1\tProtein_PB.1.1\tnovel\tsequence\n"], "--keep_version", "True")
    assert lines == [PHOSPHOSERINE_6]
    assert "1 features at the position of an ORF that no database has were left out because they are in another reading frame, with the same residues" in log


def test_long_read_orf_gets_a_feature_once_when_a_whole_protein_and_a_piece_place_it(run_script, synthetic_dir, tmp_path):
    """
    A novel ORF takes the features at its position from every protein. The serine placed through a whole
    protein and through a piece is written once, without the note. The leucine only comes from the piece.
    """
    fragment_rows = [motif_line("MOD_RES", "Phosphoserine", 1116, 1118, "S", "PB.2.1").rstrip("\n") + "\t\tfragment:P0SYA1\n",
                     motif_line("SITE", "Cleavage", 1110, 1112, "L", "PB.2.1").rstrip("\n") + "\t\tfragment:P0SYA1\n"]
    lines = run_long_read_isoform(run_script, synthetic_dir, tmp_path,
                                  [motif_line("MOD_RES", "Phosphoserine", 1116, 1118, "S", "ENSP_OTHER")] + fragment_rows * 2,
                                  ["PB.1.1\tProtein_PB.1.1\tnovel\tsequence\n"])
    assert sorted(lines) == sorted([PHOSPHOSERINE_6,
                                    "PB.1.1\tUniProtKB/Swiss-Prot_Phosphosite\tMOTIF\t4\t4\t.\t.\t.\t"
                                    "ID=Site; Name=Site; Desc=Cleavage_SwissProt (piece of P0SYA1)"])


def run_tiers_on_the_synthetic_dataset(run_script, synthetic_dir, tmp_path, anchor):
    """
    Runs the two UniProt scripts in refseq mode on the synthetic dataset, with two more proteins of the gene SYNA:
    XP_900007.1, which starts at residue 35 of P0SYA1 with an M in place of the tyrosine, and XP_900008.1, which is
    P0SYA1 with an alanine in place of glycine 50. UniProt only lists NP_900001.1, for P0SYA1.
    Returns the lines of the layer of each transcript and the match table.
    """
    protein_a = [record for record in (synthetic_dir / "uniprot.fasta").read_text().split(">") if "|P0SYA1|" in record][0]
    protein_a = "".join(protein_a.split("\n")[1:])
    (tmp_path / "refseq_protein.faa").write_text((synthetic_dir / "refseq_protein.faa").read_text()
                                                 + f">XP_900007.1 synthetic\nM{protein_a[35:]}\n"
                                                 + f">XP_900008.1 synthetic\n{protein_a[:49]}A{protein_a[50:]}\n")
    cds = 'NC_000001.11\ttest\tCDS\t{}\t{}\t.\t+\t0\tgene_id "SYNA"; transcript_id "{}"; protein_id "{}";\n'
    (tmp_path / "refseq.gtf").write_text((synthetic_dir / "refseq.gtf").read_text()
                                         + cds.format(2003, 2150, "XM_900007.1", "XP_900007.1") + cds.format(3001, 3200, "XM_900007.1", "XP_900007.1")
                                         + "".join(cds.format(start, end, "XM_900008.1", "XP_900008.1") for start, end in [(1101, 1200), (2001, 2150), (3001, 3200)]))
    (tmp_path / "parsed.txt").write_text("P0SYA1\t9606\tDR\tRefSeq\tNP_900001.1\tNM_900001.1\n"
                                         "P0SYA1\t9606\tFT\tMOD_RES\t5\t6\tPhosphoserine\n"        # serine 6
                                         "P0SYA1\t9606\tFT\tREGION\t30\t45\tDisordered\n"          # residues 31 to 45
                                         "P0SYA1\t9606\tFT\tMOD_RES\t36\t37\tPhosphoserine\n"      # serine 37
                                         "P0SYA1\t9606\tFT\tBINDING\t49\t50\tSubstrate\n"          # glycine 50
                                         "P0SYA1\t9606\tFT\tMOD_RES\t64\t65\tPhosphoserine\n"      # serine 65
                                         "A0A0S1YNA6\t9606\tFT\tMOD_RES\t85\t86\tPhosphotyrosine\n")  # tyrosine 86, not in P0SYA1
    (tmp_path / "phosphosite.txt").write_text("header\n" * 4)
    result = run_script("uniprotPhosphosite_genomicCoordinates.py", "--uniprot_fasta", synthetic_dir / "uniprot.fasta",
                        synthetic_dir / "uniprot_additional.fasta", "--refseq_fasta", tmp_path / "refseq_protein.faa",
                        "--refseq_gtf", tmp_path / "refseq.gtf", "--chr_ref", synthetic_dir / "chr2acc", "--uniprot_parsed", tmp_path / "parsed.txt",
                        "--phosphosite_files", tmp_path / "phosphosite.txt", "--biomart_host", "www.ensembl.org", "--anchor", anchor,
                        "--output_protein", tmp_path / "protein.txt", "--output_domain", tmp_path / "domain.txt",
                        "--output_match", tmp_path / "match.tsv")
    assert result.returncode == 0, result.stderr

    (tmp_path / "genepred.txt").write_text(
        GENEPRED_NM_900001 + GENEPRED_NM_900001.replace("NM_900001.1", "XM_900008.1")
        + "NM_900002.1\tNC_000001.11\t+\t1000\t3400\t1100\t2511\t4\t1000,2000,2500,3000,\t1200,2150,2600,3400,\t0\tSYNA\tcmpl\tcmpl\t0,-1,-1,-1,\n"
        + "XM_900007.1\tNC_000001.11\t+\t2000\t3400\t2002\t3203\t2\t2000,3000,\t2150,3400,\t0\tSYNA\tcmpl\tcmpl\t0,-1,\n")
    (tmp_path / "classification.txt").write_text("isoform\tcoding\tCDS_start\tCDS_end\trefProt\n"
                                                 "NM_900001.1\tcoding\t101\t550\tNP_900001.1\n"
                                                 "NM_900002.1\tcoding\t101\t361\tNP_900002.1\n"
                                                 "XM_900007.1\tcoding\t3\t350\tXP_900007.1\n"
                                                 "XM_900008.1\tcoding\t101\t550\tXP_900008.1\n")
    options = ["--protein_match", tmp_path / "match.tsv"] if anchor == UNIPROT_ANCHOR_DEFAULT else []
    result = run_script("uniprotPhosphosite_annotation.py", "--orf_fasta", tmp_path / "refseq_protein.faa",
                        "--classification_file", tmp_path / "classification.txt", "--genepred_file", tmp_path / "genepred.txt",
                        "--uniprotmotif_file", tmp_path / "domain.txt", "--chr_ref", synthetic_dir / "chr2acc",
                        "--keep_version", "True", "--db", "refseq", "--biomart_host", "www.ensembl.org", *options,
                        "--output", tmp_path / "uniprot_Phosphosite_info.txt")
    assert result.returncode == 0, result.stderr
    layer = {}
    for line in (tmp_path / "uniprot_Phosphosite_info.txt").read_text().splitlines():
        fields = line.split("\t")
        layer.setdefault(fields[0], []).append((fields[2], int(fields[3]), int(fields[4]), fields[8]))
    matches = dict(line.split("\t")[:2] for line in (tmp_path / "match.tsv").read_text().splitlines()[1:])
    return {transcript: sorted(rows) for transcript, rows in layer.items()}, matches


def test_tiers_on_the_synthetic_dataset(run_script, synthetic_dir, tmp_path):
    """One protein for each tier: its features, its note, and the same lines as before for the protein matched by ID."""
    links_layer, links_matches = run_tiers_on_the_synthetic_dataset(run_script, synthetic_dir, tmp_path, "links")
    layer, matches = run_tiers_on_the_synthetic_dataset(run_script, synthetic_dir, tmp_path, UNIPROT_ANCHOR_DEFAULT)
    phosphoserine, region = "ID=Phosphoserine; Name=Phosphoserine; Desc=Phosphoserine_SwissProt", "ID=Region; Name=Region; Desc=Disordered_SwissProt"
    binding = "ID=Binding; Name=Binding; Desc=Substrate_SwissProt"

    # Tier 1: the protein that UniProt lists
    assert set(links_layer) == {"NM_900001.1"}
    assert layer["NM_900001.1"] == links_layer["NM_900001.1"] == [
        ("BINDING", 50, 50, binding), ("MOTIF", 31, 45, region), ("PTM", 6, 6, phosphoserine), ("PTM", 37, 37, phosphoserine),
        ("PTM", 65, 65, phosphoserine)]
    # Tier 2: NP_900002.1 has the sequence of A0A0S1YNA6. It gets the features of that entry, not the ones of P0SYA1
    assert layer["NM_900002.1"] == [("PTM", 86, 86, "ID=Phosphotyrosine; Name=Phosphotyrosine; Desc=Phosphotyrosine_SwissProt")]
    # Tier 3: the region is cut by the start of the piece, and serine 6 is before it
    note = " (piece of P0SYA1)"
    assert layer["XM_900007.1"] == [("BINDING", 16, 16, binding + note), ("PTM", 3, 3, phosphoserine + note), ("PTM", 31, 31, phosphoserine + note)]
    # Tier 4: every feature of the position but the one on the residue that differs
    assert layer["XM_900008.1"] == [("MOTIF", 31, 45, region + POSITION_NOTE), ("PTM", 6, 6, phosphoserine + POSITION_NOTE),
                                    ("PTM", 37, 37, phosphoserine + POSITION_NOTE), ("PTM", 65, 65, phosphoserine + POSITION_NOTE)]
    assert matches == {"NP_900001": "id", "NP_900002": "sequence", "NP_900003": "sequence", "NP_900004": "sequence",
                       "NP_900006": "none", "XP_900007": "fragment", "XP_900008": "none"}
    assert links_matches == {"NP_900001": "id", "NP_900002": "none", "NP_900003": "none", "NP_900004": "none",
                             "NP_900006": "none", "XP_900007": "none", "XP_900008": "none"}


### Residue numbers of the features by position: first codon and protein of the file ###

CLASSIFICATION_HEADER = "isoform\tcoding\tCDS_start\tCDS_end\trefProt\n"
NP_900001_START = "MDQLNSASTRYRQSNVSSRDDRGGCSSTRSVTTL"


@pytest.mark.parametrize("frames, strand, phase", [(["0", "2", "-1"], 1, 0), (["2", "1"], 1, 1), (["1", "0"], 1, 2),
                                                   (["-1", "0", "1"], -1, 2), (["1", "2"], -1, 1), ([], 1, 0),
                                                   (["-1", "-1"], -1, 0)])
def test_phase_of_the_first_codon_from_the_frames_of_the_genepred(frames, strand, phase):
    """gtfToGenePred writes the position in the codon of the first CDS base of each exon, in the order of the genome."""
    assert get_first_codon_phase(frames, strand) == phase


@pytest.mark.parametrize("cds_length, phase, protein, first_residue", [
    (30, 0, "MAAAAAAAAA", 0),      # one residue per codon
    (33, 0, "MAAAAAAAAA", 0),      # the CDS includes the stop codon (SQANTI3, GFF3)
    (33, 0, "MAAAAAAAAA*", 0),
    (32, 0, "MAAAAAAAAA", 0),      # incomplete last codon, not written
    (32, 0, "MAAAAAAAAAX", 0),     # incomplete last codon, written
    (31, 1, "XAAAAAAAAAA", 1),     # Ensembl: X for the incomplete first codon
    (32, 2, "XAAAAAAAAAA", 1),
    (32, 2, "AAAAAAAAAA", 0),      # no residue for the incomplete first codon
    (30, 0, "MAAAAAAAAAAAAAAAAAAAAAA", None),   # 13 residues more than codons, as NP_001358973
    (31, 1, "XAAAAAAAAAAAA", None),
    (30, 0, "MAAAAAAAAAX", None),  # a residue more without an incomplete codon
    (30, 0, "MAAAAAAA", None)])
def test_residue_of_the_first_complete_codon(cds_length, phase, protein, first_residue):
    assert get_codon_numbering(cds_length, phase, protein) == first_residue


def run_reference_transcript(run_script, synthetic_dir, tmp_path, genepred, classification_row, protein, motif_lines, matches):
    """
    Runs the script in refseq mode on one transcript written for the test, with its protein NP_900050.1. Returns the
    output lines, the log and the rows of the table of the transcripts that took nothing by position.
    """
    files = {"test.genepred": genepred, "classification.txt": CLASSIFICATION_HEADER + classification_row,
             "protein.faa": f">NP_900050.1 synthetic\n{protein}\n", "motifs.txt": "".join(motif_lines)}
    for name, text in files.items():
        (tmp_path / name).write_text(text)
    result = run_script("uniprotPhosphosite_annotation.py", "--orf_fasta", tmp_path / "protein.faa",
                        "--classification_file", tmp_path / "classification.txt", "--genepred_file", tmp_path / "test.genepred",
                        "--uniprotmotif_file", tmp_path / "motifs.txt", "--chr_ref", synthetic_dir / "chr2acc",
                        "--keep_version", "True", "--db", "refseq", "--biomart_host", "www.ensembl.org",
                        "--protein_match", match_table(tmp_path, matches), "--output_skipped", tmp_path / "skipped.tsv",
                        "--output", tmp_path / "info.txt")
    assert result.returncode == 0, result.stderr
    skipped = [line.split("\t") for line in (tmp_path / "skipped.tsv").read_text().splitlines()]
    assert skipped[0] == ["transcript", "protein", "protein_residues", "cds_bases", "first_codon_phase"]
    return (tmp_path / "info.txt").read_text().splitlines(), result.stderr, skipped[1:]


@pytest.mark.parametrize("match", ["none", "id"])
def test_cds_that_starts_inside_a_codon_counts_from_its_first_complete_codon(run_script, synthetic_dir, tmp_path, match):
    """
    NM_900050.1 is NM_900001.1 without its first 104 bases: its CDS starts at 1105, the second base of the codon
    of aspartate 2 (1104-1106), so the phase is 2 and the frame of the genePred is 1. Its protein has an X for
    that codon, as Ensembl writes it: X QLNS... Serine 6 of the whole protein (1116-1118) is its residue 5, and
    leucine 34 (1200,2001-2002) its residue 33. Counted from the first base of the CDS, no codon was a codon of
    another protein and the transcript got nothing.
    """
    genepred = "NM_900050.1\tNC_000001.11\t+\t1104\t2150\t1104\t2150\t2\t1104,2000,\t1200,2150,\t0\tSYNA\tincmpl\tincmpl\t1,0,\n"
    protein = "X" + NP_900001_START[2:]
    cds_end = 2 + 3 * (len(protein) - 1)
    motifs = [motif_line("MOD_RES", "Phosphoserine", 1116, 1118, "S", "NP_900009"),
              motif_line("SITE", "Cleavage", "1200,2001", "1200,2002", "L", "NP_900009"),
              motif_line("MOD_RES", "N-acetylserine", 1117, 1119, "S", "NP_900009")]
    lines, log, skipped = run_reference_transcript(run_script, synthetic_dir, tmp_path, genepred,
                                                   f"NM_900050.1\tcoding\t1\t{cds_end}\tNP_900050.1\n", protein, motifs,
                                                   [("NP_900050", match)])
    row = "NM_900050.1\tUniProtKB/Swiss-Prot_Phosphosite\t"
    assert lines == [row + "PTM\t5\t5\t.\t.\t.\tID=Phosphoserine; Name=Phosphoserine; Desc=Phosphoserine_SwissProt" + POSITION_NOTE,
                     row + "MOTIF\t33\t33\t.\t.\t.\tID=Site; Name=Site; Desc=Cleavage_SwissProt" + POSITION_NOTE]
    assert skipped == []


GENEPRED_NM_900050_WHOLE = GENEPRED_NM_900001.replace("NM_900001.1", "NM_900050.1")


@pytest.mark.parametrize("match", ["none", "id", "sequence", "fragment"])
def test_protein_that_does_not_fit_its_cds_takes_nothing_by_position(run_script, synthetic_dir, tmp_path, match):
    """
    The protein of the file has 13 residues more than the CDS has codons (as NP_001358973, whose CDS on the genome
    lacks a part). The residue numbers of the features by position come from counting codons, so they cannot be
    trusted: the transcript takes nothing, with one warning, and it is listed.
    """
    protein = NP_900001_START + "A" * (150 - len(NP_900001_START) + 13)
    lines, log, skipped = run_reference_transcript(run_script, synthetic_dir, tmp_path, GENEPRED_NM_900050_WHOLE,
                                                   "NM_900050.1\tcoding\t101\t550\tNP_900050.1\n", protein,
                                                   [motif_line("MOD_RES", "Phosphoserine", 1116, 1118, "S", "NP_900009")],
                                                   [("NP_900050", match)])
    assert lines == []
    assert skipped == [["NM_900050.1", "NP_900050.1", "163", "450", "0"]]
    assert "1 transcripts took no UniProt features by genome position, because their protein does not have one residue per codon" in log
    assert "(e.g. NM_900050.1). They are listed in" in log


def test_protein_that_does_not_fit_its_cds_keeps_the_features_of_its_own_match(run_script, synthetic_dir, tmp_path):
    protein = NP_900001_START + "A" * (150 - len(NP_900001_START) + 13)
    lines, log, skipped = run_reference_transcript(run_script, synthetic_dir, tmp_path, GENEPRED_NM_900050_WHOLE,
                                                   "NM_900050.1\tcoding\t101\t550\tNP_900050.1\n", protein,
                                                   [motif_line("MOD_RES", "Phosphoserine", 1116, 1118, "S", "NP_900050")],
                                                   [("NP_900050", "id")])
    assert lines == ["NM_900050.1\tUniProtKB/Swiss-Prot_Phosphosite\tPTM\t6\t6\t.\t.\t.\tID=Phosphoserine; Name=Phosphoserine; Desc=Phosphoserine_SwissProt"]
    assert skipped == []


def test_novel_long_read_orf_that_does_not_fit_its_cds_takes_nothing_by_position(run_script, synthetic_dir, tmp_path):
    """The ORF of the classification has 450 bases and the protein of the FASTA 150 residues. With a CDS of 400, it does not fit."""
    classification_fit = "isoform\tcoding\tCDS_start\tCDS_end\nPB.1.1\tcoding\t101\t550\n"
    motifs = [motif_line("MOD_RES", "Phosphoserine", 1116, 1118, "S", "ENSP_OTHER")]
    assoc = ["PB.1.1\tProtein_PB.1.1\tnovel\tsequence\n"]
    lines, log = run_long_read_isoform(run_script, synthetic_dir, tmp_path, motifs, assoc, "--output_skipped", tmp_path / "skipped.tsv")
    assert lines == [PHOSPHOSERINE_6] and (tmp_path / "skipped.tsv").read_text().count("\n") == 1
    (tmp_path / "short.txt").write_text(classification_fit.replace("550", "500"))
    lines, log = run_long_read_isoform(run_script, synthetic_dir, tmp_path, motifs, assoc, "--output_skipped", tmp_path / "skipped.tsv",
                                       "--classification_file", tmp_path / "short.txt")
    assert lines == []
    assert (tmp_path / "skipped.tsv").read_text().splitlines()[1].split("\t") == ["PB.1.1", "PB.1.1", "150", "400", "0"]
