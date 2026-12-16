import os
import sys

import pytest

main_path = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "scripts"))
sys.path.insert(0, main_path)

from collections import Counter

from layer_utrscan import UTRSITE_FILE, get_motif_feature, is_motif_of_species, read_utrsite_regions, read_utrsite_taxa


def test_read_utrsite_regions():
    """The catalogue IsoAnnot ships gives the UTR of each of its 59 motifs."""
    regions = read_utrsite_regions(UTRSITE_FILE)
    assert len(regions) == 59
    assert {motif: regions[motif] for motif in ("uORF", "IRES", "TOP", "PAS", "MBE", "K-BOX", "IRE", "SXL_BS")} == {
        "uORF": "5", "IRES": "5", "TOP": "5", "PAS": "3", "MBE": "3", "K-BOX": "3", "IRE": "all", "SXL_BS": "all"}
    assert sorted(set(regions.values())) == ["3", "5", "all"]


@pytest.mark.parametrize("motif, region, start, end, expected", [
    ("uORF", "5", 20, 90, "uORF"),          # before the CDS (101-550)
    ("IRES", "5", 20, 90, "5UTRmotif"),
    ("IRE", "all", 20, 90, "5UTRmotif"),
    ("MBE", "3", 20, 26, None),             # a 3'UTR motif found in the 5'UTR
    ("uORF", "5", 600, 700, None),          # an "upstream ORF" after the CDS
    ("IRES", "5", 600, 700, None),
    ("MBE", "3", 600, 606, "3UTRmotif"),
    ("IRE", "all", 600, 630, "3UTRmotif"),
    ("PAS", "3", 720, 750, "PAS"),
    ("uORF", "5", 90, 160, None),           # across the start of the CDS
    ("MBE", "3", 300, 306, None),           # inside the CDS
])
def test_get_motif_feature_coding(motif, region, start, end, expected):
    """In a coding transcript a motif is kept only in the UTR of its catalogue entry."""
    assert get_motif_feature(motif, region, start, end, 101, 550, keep_noncoding=True) == expected


@pytest.mark.parametrize("motif, region, keep_noncoding, expected", [
    ("MBE", "3", True, "ncRNAmotif"),
    ("IRE", "all", True, "ncRNAmotif"),
    ("PAS", "3", True, "PAS"),
    ("uORF", "5", True, None),      # no CDS to be upstream of
    ("IRES", "5", True, None),
    ("MBE", "3", False, None),
    ("PAS", "3", False, None),
])
def test_get_motif_feature_noncoding(motif, region, keep_noncoding, expected):
    """A transcript without a CDS has no UTR: its motifs are ncRNAmotif, or left out when asked."""
    assert get_motif_feature(motif, region, 300, 330, None, None, keep_noncoding=keep_noncoding) == expected


def test_read_utrsite_taxa():
    """The catalogue IsoAnnot ships gives one group of organisms (NCBI taxonomy ID) for each of its 59 motifs."""
    taxa = read_utrsite_taxa(UTRSITE_FILE)
    assert len(taxa) == 59
    assert Counter(taxa.values()) == {"2759": 7, "33208": 23, "7742": 16, "40674": 3, "6656": 4, "50557": 4, "33090": 2}
    assert {motif: taxa[motif] for motif in ("uORF", "PAS", "MBE", "SXL_BS", "TNF", "POLB", "HLE", "TPP_riboswitch")} == {
        "uORF": "2759", "PAS": "2759", "MBE": "33208", "SXL_BS": "6656", "TNF": "7742", "POLB": "40674", "HLE": "50557",
        "TPP_riboswitch": "33090"}


def test_read_utrsite_taxa_without_group(tmp_path):
    """A header without the group field, or with an empty one, gives no group."""
    catalogue = tmp_path / "UtrSite.Command"
    catalogue.write_text("// Signal : OLD|U0001|An entry without the group (OLD)|3|Pattern Similarity\nuuu\n##\n"
                         "// Signal : EMPTY|U0002|An entry with an empty group (EMPTY)|3|Pattern Similarity|\r\nuuu\n##\n"
                         "// Signal : FLY|U0003|An entry of insects (FLY)|3|Pattern Similarity|*50557*\r\nuuu\n##\n")
    assert read_utrsite_taxa(catalogue) == {"OLD": "", "EMPTY": "", "FLY": "50557"}


HUMAN, FLY = ["2759", "33208", "7742", "40674"], ["2759", "33208", "6656", "50557"]


@pytest.mark.parametrize("motif_taxon, lineage, expected", [
    ("2759", HUMAN, True),
    ("40674", HUMAN, True),
    ("6656", HUMAN, False),       # SXL binding site, described in arthropods
    ("50557", HUMAN, False),
    ("33090", HUMAN, False),
    ("6656", FLY, True),
    ("7742", FLY, False),
    ("", HUMAN, True),            # no group, or a motif that is not in the catalogue
    ("1", HUMAN, True),           # every organism
    ("131567", HUMAN, True),
    ("6656", [], True),           # species of unknown lineage
])
def test_is_motif_of_species(motif_taxon, lineage, expected):
    """A motif is of the species when the species belongs to its group, the group is everything or nothing is known."""
    assert is_motif_of_species(motif_taxon, lineage) == expected


CLASSIFICATION = ("isoform\tchrom\tstrand\tlength\tstructural_category\tassociated_gene\tassociated_transcript\tRTS_stage"
                  "\tcoding\tORF_length\tCDS_start\tCDS_end\n"
                  "TX1\t1\t+\t750\tprotein_coding\tSYNA\tTX1\tNA\tcoding\t150\t101\t550\n"
                  "NC1\t1\t-\t700\tlncRNA\tSYNC\tNC1\tNA\tnon_coding\tNA\tNA\tNA\n")
UTRSCAN = ("U0033 - uORF            - Upstream Open Reading Frame (uORF)\n"
           "U0035 - MBE             - Musashi binding element (MBE)\n"
           "U0043 - PAS             - Polyadenylation Signal (PAS)\n"
           "U9999 - NEWMOTIF        - A motif that is not in the catalogue (NEWMOTIF)\n"
           "TX1 length=750 : uORF [20,90]\n"
           "TX1 length=750 : MBE [30,36]\n"
           "TX1 length=750 : uORF [600,700]\n"
           "TX1 length=750 : MBE [610,616]\n"
           "TX1 length=750 : PAS [720,750]\n"
           "TX1 length=750 : NEWMOTIF [40,50]\n"
           "NC1 length=700 : uORF [100,200]\n"
           "NC1 length=700 : MBE [300,306]\n"
           "NC1 length=700 : PAS [670,700]\n")


def run_layer(run_script, tmp_path, *options):
    classification = tmp_path / "classification.txt"
    classification.write_text(CLASSIFICATION)
    utrscan = tmp_path / "utrscan.txt"
    utrscan.write_text(UTRSCAN)
    output = tmp_path / "layer_utrscan.gtf"
    result = run_script("layer_utrscan.py", "--utrscan_file", utrscan, "--classification_file", classification,
                        "--output", output, *options)
    assert result.returncode == 0, result.stderr
    return [tuple(line.split("\t")[:5]) + (line.split("\t")[8].split(";")[1].strip(),) for line in output.read_text().splitlines()], result.stderr


def test_layer_utrscan_keeps_each_motif_in_its_utr(run_script, tmp_path):
    """
    UtrScan reports every motif along the whole transcript. The upstream ORF after the CDS and the 3'UTR
    motif before it are left out, and the motifs of the non-coding transcript, which used to be 3UTRmotif,
    are ncRNAmotif. A motif that is not in the catalogue is kept where it is found.
    """
    rows, log = run_layer(run_script, tmp_path)
    assert rows == [
        ("TX1", "UTRsite", "uORF", "20", "90", "Name=uORF"),
        ("TX1", "UTRsite", "3UTRmotif", "610", "616", "Name=MBE"),
        ("TX1", "UTRsite", "PAS", "720", "750", "Name=PAS"),
        ("TX1", "UTRsite", "5UTRmotif", "40", "50", "Name=NEWMOTIF"),
        ("NC1", "UTRsite", "ncRNAmotif", "300", "306", "Name=MBE"),
        ("NC1", "UTRsite", "PAS", "670", "700", "Name=PAS"),
    ]
    assert ("UtrScan hits: 1 3UTRmotif, 1 5UTRmotif, 2 PAS, 2 left out, coding, 1 left out, non-coding, "
            "1 ncRNAmotif, 1 uORF") in log


def test_layer_utrscan_skip_noncoding(run_script, tmp_path):
    """--skip_noncoding (utrscan_noncoding: False) leaves out every motif of the transcripts without a CDS."""
    rows, _ = run_layer(run_script, tmp_path, "--skip_noncoding")
    assert [row[0] for row in rows] == ["TX1", "TX1", "TX1", "TX1"]


def test_layer_utrscan_without_lineage_keeps_every_group(run_script, tmp_path):
    """Without --lineage no motif is left out for its group of organisms, and the log says so."""
    rows, log = run_layer(run_script, tmp_path)
    assert len(rows) == 6
    assert "UTRsite motifs of every group of organisms were kept: the lineage of the species was not given" in log


def test_layer_utrscan_leaves_out_motifs_of_other_organisms(run_script, tmp_path):
    """
    For a plant (Eukaryota, Viridiplantae) the Musashi element, described in Metazoa, is left out, and the
    motifs of Eukaryota and the one that is not in the catalogue are kept. The summary counts the lines the
    filter took out: the MBE before the CDS was already left out by its UTR.
    """
    rows, log = run_layer(run_script, tmp_path, "--lineage", "2759", "33090")
    assert rows == [
        ("TX1", "UTRsite", "uORF", "20", "90", "Name=uORF"),
        ("TX1", "UTRsite", "PAS", "720", "750", "Name=PAS"),
        ("TX1", "UTRsite", "5UTRmotif", "40", "50", "Name=NEWMOTIF"),
        ("NC1", "UTRsite", "PAS", "670", "700", "Name=PAS"),
    ]
    assert "UtrScan hits: 1 5UTRmotif, 2 PAS, 2 left out, coding, 1 left out, non-coding, 1 uORF" in log
    assert ("UTRsite motifs left out because they are described in groups of organisms the species is not part of "
            "(lineage 2759 33090): 2 of taxonomy ID 33208\n") in log


def test_layer_utrscan_lineage_with_every_group_of_the_hits(run_script, tmp_path):
    """For an animal the same hits are all kept, and the summary says that none was left out."""
    rows, log = run_layer(run_script, tmp_path, "--lineage", "2759", "33208", "7742", "40674")
    assert len(rows) == 6
    assert "(lineage 2759 33208 7742 40674): none\n" in log


def test_rename_features_ncrna_motif(run_script, tmp_path):
    """ncRNAmotif is a positional transcript feature, as the other UTRsite ones."""
    gff3 = tmp_path / "annotation.gff3"
    gff3.write_text("NC1\tUTRsite\tncRNAmotif\t300\t306\t.\t-\t.\tID=U0035; Name=MBE; Desc=Musashi binding element (MBE)\n")
    result = run_script("renameFeatures.py", gff3, tmp_path / "final.gff3")
    assert result.returncode == 0, result.stderr
    assert (tmp_path / "final.gff3").read_text() == (
        "NC1\tUTRsite\tncRNAmotif\t300\t306\t.\t-\t.\tID=U0035; Name=MBE; Desc=Musashi binding element (MBE); PosType=T\n")
    assert "does not know" not in result.stderr
