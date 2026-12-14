import os
import sys

import pytest

main_path = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "scripts"))
sys.path.insert(0, main_path)

from IsoAnnot import UNIPROT_ANCHOR_DEFAULT
from uniprotPhosphosite_genomicCoordinates import get_fragment_matches, get_main_uniprot_ids

# Synthetic gene on chromosome 1 (+) with three coding exons of four codons: 101-112, 201-212 and 301-312.
# The canonical protein P0ISO1 (MASKTTTTGSYW) uses the three; isoform P0ISO1-2 (MASKGSYW) skips the second.
CANONICAL, ISOFORM = "ENSP00000000101", "ENSP00000000102"
UNIPROT_FASTA = ">sp|P0ISO1|ISO_HUMAN Synthetic\nMASKTTTTGSYW\n>sp|P0ISO1-2|ISO_HUMAN Isoform 2 of Synthetic\nMASKGSYW\n"
PARSED = ("P0ISO1\t9606\tDR\tEnsembl\tENST00000000101.1\tENSP00000000101.1\tENSG00000000101.1. [P0ISO1-1]\n"
          "P0ISO1\t9606\tDR\tEnsembl\tENST00000000102.1\tENSP00000000102.1\tENSG00000000101.1. [P0ISO1-2]\n"
          "P0ISO1\t9606\tFT\tMOD_RES\t2\t3\tPhosphoserine\n"       # serine 3, in the first exon
          "P0ISO1\t9606\tFT\tMOD_RES\t4\t5\tPhosphothreonine\n"    # threonine 5, in the skipped exon
          "P0ISO1\t9606\tFT\tMOD_RES\t9\t10\tPhosphoserine\n"      # serine 10, serine 6 of the isoform
          "P0ISO1\t9606\tFT\tREGION\t2\t10\tDisordered\n")         # goes through the skipped exon
PHOSPHOSITE = "header\n" * 4 + "\t".join(["ISO", "ISO", "P0ISO1", "ISO", "Y11-p"]) + "\n"


def cds_lines(protein_id, exons):
    return "".join(f'1\ttest\tCDS\t{start}\t{end}\t.\t+\t0\tgene_id "ENSG00000000101"; protein_id "{protein_id}";\n'
                   for start, end in exons)


def run_genomic_coordinates(run_script, tmp_path, gtf_text, ensembl_fasta, anchor="links", phosphosite=True):
    """Runs the script on the synthetic gene and returns its log and the rows of the domain file."""
    files = {"uniprot.fasta": UNIPROT_FASTA, "pep.fa": ensembl_fasta, "parsed.txt": PARSED,
             "phosphosite.txt": PHOSPHOSITE, "ensembl.gtf": gtf_text}
    for name, text in files.items():
        (tmp_path / name).write_text(text)
    result = run_script("uniprotPhosphosite_genomicCoordinates.py", "--uniprot_fasta", tmp_path / "uniprot.fasta",
                        "--ensembl_fasta", tmp_path / "pep.fa", "--uniprot_parsed", tmp_path / "parsed.txt",
                        *(["--phosphosite_files", tmp_path / "phosphosite.txt"] if phosphosite else []),
                        "--ensembl_gtf", tmp_path / "ensembl.gtf",
                        "--biomart_host", "https://www.ensembl.org", "--output_protein", tmp_path / "protein.txt",
                        "--output_domain", tmp_path / "domain.txt", "--anchor", anchor)
    assert result.returncode == 0, result.stderr
    rows = [line.split("\t") for line in (tmp_path / "domain.txt").read_text().splitlines()]
    return result.stderr, rows


def test_alternative_isoform_gets_the_features_at_the_codons_of_the_canonical_protein(run_script, tmp_path):
    """
    UniProt numbers the features on the canonical sequence. The isoform used to get them at the same
    residue number: serine 10 was lost, and a feature could land on another residue of the same kind.
    """
    gtf = cds_lines(CANONICAL, [(101, 112), (201, 212), (301, 312)]) + cds_lines(ISOFORM, [(101, 112), (301, 312)])
    fasta = f">{CANONICAL}.1 pep\nMASKTTTTGSYW\n>{ISOFORM}.1 pep\nMASKGSYW\n"
    log, rows = run_genomic_coordinates(run_script, tmp_path, gtf, fasta)
    places = {protein: [(row[1], row[4], row[5], row[10]) for row in rows if row[13] == protein]
              for protein in (CANONICAL, ISOFORM)}
    assert places[CANONICAL] == [("Phosphoserine", "107", "109", "S"), ("Phosphothreonine", "201", "203", "T"),
                                 ("Phosphoserine", "304", "306", "S"), ("Disordered", "107", "306", "SKTTTTGS"),
                                 ("phosphotyrosine", "307", "309", "Y")]
    # The threonine and the region need the skipped exon, so the isoform does not get them
    assert places[ISOFORM] == [("Phosphoserine", "107", "109", "S"), ("Phosphoserine", "304", "306", "S"),
                               ("phosphotyrosine", "307", "309", "Y")]
    assert "match an alternative UniProt isoform" not in log


def test_without_phosphosite_tables_only_the_uniprot_features_are_written(run_script, tmp_path):
    """The PhosphoSitePlus tables are the user's to download: a run without them keeps the UniProt features."""
    gtf = cds_lines(CANONICAL, [(101, 112), (201, 212), (301, 312)])
    log, rows = run_genomic_coordinates(run_script, tmp_path, gtf, f">{CANONICAL}.1 pep\nMASKTTTTGSYW\n", phosphosite=False)
    assert [row[1] for row in rows] == ["Phosphoserine", "Phosphothreonine", "Phosphoserine", "Disordered"]


def test_alternative_isoform_in_another_reading_frame_gets_no_feature(run_script, tmp_path):
    """The isoform starts one base later in the last exon, so the codon of serine 10 is not a codon in it."""
    gtf = cds_lines(CANONICAL, [(101, 112), (201, 212), (301, 312)]) + cds_lines(ISOFORM, [(101, 112), (302, 313)])
    fasta = f">{CANONICAL}.1 pep\nMASKTTTTGSYW\n>{ISOFORM}.1 pep\nMASKGSYW\n"
    log, rows = run_genomic_coordinates(run_script, tmp_path, gtf, fasta)
    assert [(row[1], row[4], row[5]) for row in rows if row[13] == ISOFORM] == [("Phosphoserine", "107", "109")]


def test_isoform_without_a_canonical_protein_gets_no_feature_and_is_reported(run_script, tmp_path):
    """Without a protein of the canonical sequence, nothing says where the features are on the genome."""
    gtf = cds_lines(ISOFORM, [(101, 112), (301, 312)])
    fasta = f">{ISOFORM}.1 pep\nMASKGSYW\n"
    log, rows = run_genomic_coordinates(run_script, tmp_path, gtf, fasta)
    assert rows == []
    assert f"1 proteins match an alternative UniProt isoform" in log and ISOFORM in log


def test_stops_when_the_table_does_not_know_the_chromosomes_of_the_refseq_gtf(run_script, synthetic_dir, tmp_path):
    """RefSeq CDSs on sequences that chr2acc can't translate were kept under a name the genome does not have."""
    files = {"uniprot.fasta": UNIPROT_FASTA, "pep.fa": f">{CANONICAL}.1 pep\nMASKTTTTGSYW\n", "parsed.txt": PARSED,
             "phosphosite.txt": PHOSPHOSITE, "ensembl.gtf": cds_lines(CANONICAL, [(101, 112), (201, 212), (301, 312)]),
             "refseq.gtf": cds_lines("NP_900101.1", [(101, 112)]).replace("1\ttest", "NW_999999.1\ttest")}
    for name, text in files.items():
        (tmp_path / name).write_text(text)
    result = run_script("uniprotPhosphosite_genomicCoordinates.py", "--uniprot_fasta", tmp_path / "uniprot.fasta",
                        "--ensembl_fasta", tmp_path / "pep.fa", "--uniprot_parsed", tmp_path / "parsed.txt",
                        "--phosphosite_files", tmp_path / "phosphosite.txt", "--ensembl_gtf", tmp_path / "ensembl.gtf",
                        "--refseq_gtf", tmp_path / "refseq.gtf", "--chr_ref", synthetic_dir / "chr2acc",
                        "--biomart_host", "e115.ensembl.org", "--output_protein", tmp_path / "protein.txt",
                        "--output_domain", tmp_path / "domain.txt")
    assert result.returncode != 0
    assert "Critical Error in uniprotPhosphosite_genomicCoordinates.py: 1/1 chromosome lookups failed" in result.stderr


def run_with_files(run_script, tmp_path, files, *options):
    """Writes the files, runs the script with the options and returns the process and the rows of the domain file."""
    files = {"uniprot.fasta": UNIPROT_FASTA, "parsed.txt": PARSED, "phosphosite.txt": PHOSPHOSITE, **files}
    for name, text in files.items():
        (tmp_path / name).write_text(text)
    result = run_script("uniprotPhosphosite_genomicCoordinates.py", "--uniprot_fasta", tmp_path / "uniprot.fasta",
                        "--uniprot_parsed", tmp_path / "parsed.txt", "--phosphosite_files", tmp_path / "phosphosite.txt",
                        "--biomart_host", "https://www.ensembl.org", "--output_protein", tmp_path / "protein.txt",
                        "--output_domain", tmp_path / "domain.txt",
                        *[tmp_path / option if option in files else option for option in options])
    rows = []
    if (tmp_path / "domain.txt").exists():
        rows = [line.split("\t") for line in (tmp_path / "domain.txt").read_text().splitlines()]
    return result, rows


CANONICAL_PLACES = [("Phosphoserine", "107", "109", "S"), ("Phosphothreonine", "201", "203", "T"),
                    ("Phosphoserine", "304", "306", "S"), ("Disordered", "107", "306", "SKTTTTGS"),
                    ("phosphotyrosine", "307", "309", "Y")]
FEATURES_ONLY = "".join(line + "\n" for line in PARSED.splitlines() if "\tFT\t" in line)


@pytest.mark.parametrize("anchor", ["sequence", UNIPROT_ANCHOR_DEFAULT])
def test_protein_with_the_sequence_of_the_entry_is_an_anchor_without_a_cross_reference(run_script, tmp_path, anchor):
    """With one database, the entries that UniProt only cross-references to the other one had no anchor."""
    files = {"parsed.txt": FEATURES_ONLY, "pep.fa": f">{CANONICAL}.1 pep\nMASKTTTTGSYW\n>{ISOFORM}.1 pep\nMASKGSYW\n",
             "ensembl.gtf": cds_lines(CANONICAL, [(101, 112), (201, 212), (301, 312)]) + cds_lines(ISOFORM, [(101, 112), (301, 312)])}
    result, rows = run_with_files(run_script, tmp_path, files, "--ensembl_fasta", "pep.fa", "--ensembl_gtf", "ensembl.gtf",
                                  "--anchor", anchor)
    assert result.returncode == 0, result.stderr
    assert [(row[1], row[4], row[5], row[10]) for row in rows if row[13] == CANONICAL] == CANONICAL_PLACES
    # The protein with the sequence of isoform 2 is an alternative isoform, as with a cross-reference
    assert [(row[1], row[4], row[5]) for row in rows if row[13] == ISOFORM] == [
        ("Phosphoserine", "107", "109"), ("Phosphoserine", "304", "306"), ("phosphotyrosine", "307", "309")]


def test_links_do_not_use_the_sequence(run_script, tmp_path):
    """--anchor links leaves a protein without a cross-reference out, as up to v0.9.3."""
    files = {"parsed.txt": FEATURES_ONLY, "pep.fa": f">{CANONICAL}.1 pep\nMASKTTTTGSYW\n",
             "ensembl.gtf": cds_lines(CANONICAL, [(101, 112), (201, 212), (301, 312)])}
    result, rows = run_with_files(run_script, tmp_path, files, "--ensembl_fasta", "pep.fa", "--ensembl_gtf", "ensembl.gtf",
                                  "--anchor", "links")
    assert result.returncode == 0, result.stderr
    assert rows == []


def test_tiers_keep_the_features_of_an_isoform_that_differs_in_one_residue(run_script, tmp_path):
    """
    Isoform 2 uses another second exon (251-262) and differs from the canonical sequence in one residue, so
    the cross-references let it place the features itself (at most 3 mismatches). As an anchor by sequence it
    was marked as an alternative isoform, and lost the features of the exon it does not share.
    """
    uniprot = UNIPROT_FASTA.replace("MASKGSYW", "MASKTTTSGSYW")
    files = {"uniprot.fasta": uniprot, "pep.fa": f">{CANONICAL}.1 pep\nMASKTTTTGSYW\n>{ISOFORM}.1 pep\nMASKTTTSGSYW\n",
             "ensembl.gtf": cds_lines(CANONICAL, [(101, 112), (201, 212), (301, 312)])
                            + cds_lines(ISOFORM, [(101, 112), (251, 262), (301, 312)])}
    places = {}
    for anchor in ("links", UNIPROT_ANCHOR_DEFAULT, "sequence"):
        result, rows = run_with_files(run_script, tmp_path, files, "--ensembl_fasta", "pep.fa", "--ensembl_gtf", "ensembl.gtf",
                                      "--anchor", anchor)
        assert result.returncode == 0, result.stderr
        places[anchor] = sorted(tuple(row) for row in rows)
    assert ("Phosphothreonine", "251", "253", ISOFORM) in [(row[1], row[4], row[5], row[13]) for row in places["links"]]
    assert places[UNIPROT_ANCHOR_DEFAULT] == places["links"]
    assert places["sequence"] == places["links"]


def test_runs_with_refseq_only(run_script, synthetic_dir, tmp_path):
    """The Ensembl proteins and GTF were required, also in a run that only has RefSeq."""
    parsed = "P0ISO1\t9606\tDR\tRefSeq\tNP_900101.1\tNM_900101.1. [P0ISO1-1]\n" + FEATURES_ONLY
    files = {"parsed.txt": parsed, "refseq.faa": ">NP_900101.1 synthetic\nMASKTTTTGSYW\n",
             "refseq.gtf": cds_lines("NP_900101.1", [(101, 112), (201, 212), (301, 312)]).replace("1\ttest", "NC_000001.11\ttest")}
    result, rows = run_with_files(run_script, tmp_path, files, "--refseq_fasta", "refseq.faa", "--refseq_gtf", "refseq.gtf",
                                  "--chr_ref", synthetic_dir / "chr2acc", "--ensembl_fasta", "--ensembl_gtf", "")
    assert result.returncode == 0, result.stderr
    assert [(row[1], row[4], row[5], row[10]) for row in rows if row[13] == "NP_900101"] == CANONICAL_PLACES
    assert {row[2] for row in rows} == {"1"}


@pytest.mark.parametrize("anchor", ["links", UNIPROT_ANCHOR_DEFAULT])
@pytest.mark.parametrize("strand", ["+", "-"])
def test_extra_proteins_are_anchors_by_sequence_without_ensembl_or_refseq(run_script, tmp_path, strand, anchor):
    """
    ORFs as SQANTI3 writes them: named after the transcript, with a final "*" and the stop codon in the CDS.
    No Ensembl, RefSeq or chromosome table is given, and --anchor links does not leave them out.
    """
    if strand == "+":
        exons = [(101, 112), (201, 212), (301, 315)]
        places = [("Phosphoserine", "107", "109", "S"), ("Phosphothreonine", "201", "203", "T"),
                  ("Phosphoserine", "304", "306", "S"), ("Disordered", "107,201,301", "112,212,306", "SKTTTTGS"),
                  ("phosphotyrosine", "307", "309", "Y")]
    else:
        # Mirror image of the gene: the stop codon is at 98-100
        exons = [(98, 112), (201, 212), (301, 312)]
        places = [("Phosphoserine", "304", "306", "S"), ("Phosphothreonine", "210", "212", "T"),
                  ("Phosphoserine", "107", "109", "S"), ("Disordered", "107,201,301", "112,212,306", "SKTTTTGS"),
                  ("phosphotyrosine", "104", "106", "Y")]
    gtf = "".join(f'chr1\tSQANTI3\tCDS\t{start}\t{end}\t.\t{strand}\t.\ttranscript_id "PB.1.1"; gene_id "G1";\n'
                  for start, end in exons)
    files = {"parsed.txt": FEATURES_ONLY, "orfs.faa": ">PB.1.1\tPB.1.1.p1|12_aa\nMASKTTTTGSYW*\n>PB.1.2\tPB.1.2.p1\nMAAA*\n",
             "orfs.gtf": gtf}
    result, rows = run_with_files(run_script, tmp_path, files, "--extra_fasta", "orfs.faa", "--extra_gtf", "orfs.gtf",
                                  "--anchor", anchor)
    assert result.returncode == 0, result.stderr
    # Columns 6 and 7 (the parts of the feature in the CDS) are the ones uniprotPhosphosite_annotation.py reads
    assert [(row[1], row[6], row[7], row[10]) for row in rows if row[13] == "PB.1.1"] == places
    assert {(row[2], row[3]) for row in rows} == {("chr1", strand)}
    assert len(rows) == len(places)


@pytest.mark.parametrize("options, message", [
    ([], "No protein FASTA was given"),
    (["--extra_fasta", "pep.fa"], "--extra_fasta has 1 files and --extra_gtf has 0"),
    (["--refseq_fasta", "pep.fa", "--refseq_gtf", "ensembl.gtf"], "--refseq_gtf needs the chromosome accession table")])
def test_stops_when_the_protein_sets_are_incomplete(run_script, tmp_path, options, message):
    files = {"pep.fa": f">{CANONICAL}.1 pep\nMASKTTTTGSYW\n", "ensembl.gtf": cds_lines(CANONICAL, [(101, 112)])}
    result, rows = run_with_files(run_script, tmp_path, files, *options)
    assert result.returncode != 0
    assert message in result.stderr


### Tiers: the ID first, then the identical sequence, then the exact piece of a UniProt protein ###

# A UniProt protein of 60 residues on one exon of chromosome 1 (+): residue i (from 0) is the codon 1001+3i..1003+3i
LONG = "MAEQKLISEEDLNSAVDHPGRPLQWTYKACDEFGHIKLMNPQRSTVWYAEGGSCDFHKLW"
LONG_FASTA = f">sp|P0LNG1|LNG_HUMAN Synthetic long\n{LONG}\n"
LONG_PARSED = ("P0LNG1\t9606\tFT\tMOD_RES\t7\t8\tPhosphoserine\n"      # serine 8
               "P0LNG1\t9606\tFT\tMOD_RES\t13\t14\tPhosphoserine\n"    # serine 14
               "P0LNG1\t9606\tFT\tREGION\t8\t20\tDisordered\n"         # residues 9 to 20
               "P0LNG1\t9606\tFT\tMOD_RES\t52\t53\tPhosphoserine\n")   # serine 53
LONG_PHOSPHOSITE = "header\n" * 4 + "\t".join(["LNG", "LNG", "P0LNG1", "LNG", "T45-p"]) + "\n"


def piece_cds(protein_id, first, last, strand="+"):
    """CDS line of a protein that has the residues first to last (from 1) of LONG."""
    return (f'1\ttest\tCDS\t{1001 + 3 * (first - 1)}\t{1000 + 3 * last}\t.\t{strand}\t0\t'
            f'gene_id "ENSG00000000201"; protein_id "{protein_id}";\n')


class TestGetFragmentMatches:
    """Test suite for get_fragment_matches."""

    @pytest.mark.parametrize("protein, position", [
        (LONG[10:], 10),            # lacks the start
        (LONG[:45], 0),             # lacks the end
        (LONG[10:50], 10),          # lacks both
        ("M" + LONG[11:], 10),      # the first residue is an M written by convention
        ("X" + LONG[11:50], 10),    # or an X, for a CDS that starts inside a codon
        ("X" + LONG[1:], 0),        # the whole protein but its first residue
    ])
    def test_exact_piece_is_found_at_its_position(self, protein, position):
        fragments, ambiguous = get_fragment_matches({"P0LNG1": LONG}, {"PIECE": protein}, {"P0LNG1"})
        assert fragments == {"PIECE": ("P0LNG1", position)}
        assert ambiguous == {}

    @pytest.mark.parametrize("protein", [
        LONG[10:30] + "A" + LONG[31:],      # one mismatch
        LONG[10:12] + "A" + LONG[13:],      # a mismatch in the second residue: only the first one is ignored
        "MM" + LONG,                        # contains the whole UniProt protein: the other direction is not matched
        "M" + LONG,                         # one residue more than the UniProt protein at the start
        LONG[20:40] + LONG[45:],            # two pieces that are not next to each other
        LONG[10:40],                        # 29 residues after the first one
    ])
    def test_other_proteins_are_not_matched(self, protein):
        assert get_fragment_matches({"P0LNG1": LONG}, {"PIECE": protein}, {"P0LNG1"}) == ({}, {})

    def test_shortest_piece_has_30_residues_after_the_first_one(self):
        fragments, ambiguous = get_fragment_matches({"P0LNG1": LONG}, {"PIECE": LONG[10:41]}, {"P0LNG1"})
        assert fragments == {"PIECE": ("P0LNG1", 10)}

    def test_only_the_main_sequences_are_used(self):
        """The features of an entry are numbered on its main sequence, so a piece of an isoform is not matched."""
        isoform = LONG[:20] + "WWWWWWWWWW" + LONG[20:]
        proteins = {"P0LNG1": LONG, "P0LNG1-2": isoform, "A0A0LNG2": isoform}
        assert get_fragment_matches(proteins, {"PIECE": isoform[5:55]}, {"P0LNG1"}) == ({}, {})

    def test_piece_of_two_proteins_places_nothing(self):
        """Nothing says which of the two UniProt proteins the piece comes from, so it is only listed."""
        proteins = {"P0LNG1": LONG, "P0LNG9": "MKK" + LONG[5:]}
        fragments, ambiguous = get_fragment_matches(proteins, {"PIECE": LONG[10:50], "OTHER": LONG[:40]}, set(proteins))
        assert fragments == {"OTHER": ("P0LNG1", 0)}
        assert ambiguous == {"PIECE": [("P0LNG1", 10), ("P0LNG9", 8)]}


def test_main_uniprot_ids_leave_the_isoforms_out(tmp_path):
    """The additional file of a reference proteome has the isoforms, as P0LNG1-2 or as unreviewed entries."""
    fasta = tmp_path / "uniprot.fasta"
    fasta.write_text(">sp|P0LNG1|LNG_HUMAN Synthetic long OS=Homo sapiens\nMAAA\n"
                     ">tr|A0A0LNG3|A0A0LNG3_HUMAN Synthetic other OS=Homo sapiens\nMCCC\n"
                     ">sp|P0LNG1-2|LNG_HUMAN Isoform of P0LNG1, Isoform 2 of Synthetic long OS=Homo sapiens\nMAA\n"
                     ">tr|A0A0LNG2|A0A0LNG2_HUMAN Isoform of P0LNG1, Synthetic long OS=Homo sapiens\nMA\n")
    assert get_main_uniprot_ids([str(fasta)]) == {"P0LNG1", "A0A0LNG3"}


def run_tiers(run_script, tmp_path, proteins, gtf, parsed=LONG_PARSED, uniprot=LONG_FASTA, anchor=UNIPROT_ANCHOR_DEFAULT):
    """
    Runs the script on Ensembl proteins of the gene of LONG. Returns the log, the rows of the domain file of
    each protein (description, parts of the feature, sequence, and what comes after the protein ID) and the
    match table as {protein: (match, uniprot, residues)}.
    """
    files = {"uniprot.fasta": uniprot, "parsed.txt": parsed, "phosphosite.txt": LONG_PHOSPHOSITE,
             "pep.fa": "".join(f">{protein_id}.1 pep\n{sequence}\n" for protein_id, sequence in proteins.items()),
             "ensembl.gtf": gtf}
    result, rows = run_with_files(run_script, tmp_path, files, "--ensembl_fasta", "pep.fa", "--ensembl_gtf", "ensembl.gtf",
                                  "--anchor", anchor, "--output_match", tmp_path / "match.tsv")
    assert result.returncode == 0, result.stderr
    places = {protein_id: [(row[1], row[6], row[7], row[10], *row[14:]) for row in rows if row[13] == protein_id]
              for protein_id in proteins}
    match_lines = [line.split("\t") for line in (tmp_path / "match.tsv").read_text().splitlines()]
    assert match_lines[0] == ["protein", "match", "uniprot", "uniprot_residues"]
    return result.stderr, places, {line[0]: tuple(line[1:]) for line in match_lines[1:]}


WHOLE_PLACES = [("Phosphoserine", "1022", "1024", "S"), ("Phosphoserine", "1040", "1042", "S"),
                ("Disordered", "1025", "1060", "EEDLNSAVDHPG"), ("Phosphoserine", "1157", "1159", "S"),
                ("phosphothreonine", "1133", "1135", "T", "T45-p")]


def test_piece_gets_the_features_inside_it_with_its_own_id(run_script, tmp_path):
    """
    ENSP00000000202 has the residues 11 to 50 of P0LNG1, with an M in place of the first one. It gets serine 14,
    which is its residue 4, and threonine 45. The region 9-20 is cut by the start of the piece and serine 53 is
    after its end, so they are left out. The rows keep the ID of the protein and say that it is a fragment.
    """
    log, places, matches = run_tiers(run_script, tmp_path, {"ENSP00000000202": "M" + LONG[11:50]},
                                     piece_cds("ENSP00000000202", 11, 50))
    assert places["ENSP00000000202"] == [("Phosphoserine", "1040", "1042", "S", "", "fragment:P0LNG1"),
                                         ("phosphothreonine", "1133", "1135", "T", "T45-p", "fragment:P0LNG1")]
    assert matches == {"ENSP00000000202": ("fragment", "P0LNG1", "11-50")}
    assert "as an exact piece of a UniProt protein: 1" in log


def test_first_residue_of_the_piece_only_gets_a_feature_when_uniprot_has_the_same_one(run_script, tmp_path):
    """Serine 14 is the first residue of both pieces. The one that has an M there does not get its phosphorylation."""
    proteins = {"ENSP00000000203": LONG[13:50], "ENSP00000000204": "M" + LONG[14:50]}
    log, places, matches = run_tiers(run_script, tmp_path, proteins,
                                     piece_cds("ENSP00000000203", 14, 50) + piece_cds("ENSP00000000204", 14, 50))
    assert [place[0] for place in places["ENSP00000000203"]] == ["Phosphoserine", "phosphothreonine"]
    assert [place[0] for place in places["ENSP00000000204"]] == ["phosphothreonine"]


def test_piece_on_the_minus_strand(run_script, tmp_path):
    """Mirror image of the gene: residue i of the piece (from 0) is the codon 1118-3i..1120-3i."""
    log, places, matches = run_tiers(run_script, tmp_path, {"ENSP00000000202": "M" + LONG[11:50]},
                                     '1\ttest\tCDS\t1001\t1120\t.\t-\t0\tgene_id "ENSG00000000201"; protein_id "ENSP00000000202";\n')
    assert places["ENSP00000000202"] == [("Phosphoserine", "1109", "1111", "S", "", "fragment:P0LNG1"),
                                         ("phosphothreonine", "1016", "1018", "T", "T45-p", "fragment:P0LNG1")]


def test_each_tier_only_takes_the_proteins_that_the_one_before_left(run_script, tmp_path):
    """
    P0LNG1 lists ENSP00000000201, which differs from it in one residue (S53A). ENSP00000000205 has the sequence of
    P0LNG1 and no cross-reference, ENSP00000000202 is a piece, and ENSP00000000206 has nothing to do with it.
    """
    linked = LONG[:52] + "A" + LONG[53:]
    proteins = {"ENSP00000000201": linked, "ENSP00000000205": LONG, "ENSP00000000202": "M" + LONG[11:50],
                "ENSP00000000206": "MWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWWW"}
    gtf = (piece_cds("ENSP00000000201", 1, 60) + piece_cds("ENSP00000000205", 1, 60) + piece_cds("ENSP00000000202", 11, 50)
           + piece_cds("ENSP00000000206", 1, 40))
    parsed = "P0LNG1\t9606\tDR\tEnsembl\tENST00000000201.1\tENSP00000000201.1\tENSG00000000201.1\n" + LONG_PARSED
    links_log, links_places, links_matches = run_tiers(run_script, tmp_path, proteins, gtf, parsed, anchor="links")
    log, places, matches = run_tiers(run_script, tmp_path, proteins, gtf, parsed)
    assert matches == {"ENSP00000000201": ("id", "P0LNG1", "NA"), "ENSP00000000205": ("sequence", "P0LNG1", "NA"),
                       "ENSP00000000202": ("fragment", "P0LNG1", "11-50"), "ENSP00000000206": ("none", "NA", "NA")}
    # The protein matched by ID has the rows of --anchor links, and the others had none there
    assert places["ENSP00000000201"] == links_places["ENSP00000000201"] == WHOLE_PLACES
    assert links_places["ENSP00000000205"] == links_places["ENSP00000000202"] == []
    assert places["ENSP00000000205"] == WHOLE_PLACES
    assert [place[0] for place in places["ENSP00000000202"]] == ["Phosphoserine", "phosphothreonine"]
    assert places["ENSP00000000206"] == []
    assert links_matches["ENSP00000000205"] == ("none", "NA", "NA")


def test_protein_matched_by_id_does_not_use_the_sequence_of_another_entry(run_script, tmp_path):
    """
    ENSP00000000201 is listed by P0LNG1 and has exactly the sequence of the unreviewed entry A0A0LNG7, which lists
    no protein. With the match by sequence for every protein it also got the features of A0A0LNG7.
    """
    uniprot = LONG_FASTA + f">tr|A0A0LNG7|A0A0LNG7_HUMAN Synthetic long\n{LONG}\n"
    parsed = ("P0LNG1\t9606\tDR\tEnsembl\tENST00000000201.1\tENSP00000000201.1\tENSG00000000201.1\n" + LONG_PARSED
              + "A0A0LNG7\t9606\tFT\tMOD_RES\t26\t27\tPhosphotyrosine\n")
    log, places, matches = run_tiers(run_script, tmp_path, {"ENSP00000000201": LONG}, piece_cds("ENSP00000000201", 1, 60),
                                     parsed, uniprot)
    assert places["ENSP00000000201"] == WHOLE_PLACES
    assert matches == {"ENSP00000000201": ("id", "P0LNG1", "NA")}


def test_isoform_matched_by_id_does_not_use_a_canonical_protein_matched_by_sequence(run_script, tmp_path):
    """
    The isoform has a cross-reference and no feature with --anchor links, because no protein with a
    cross-reference has the canonical sequence. A canonical protein matched by sequence gets the features and
    does not change the isoform here, which stays in the warning. The table lists the isoform as id_isoform, and
    an ORF with its sequence too: uniprotPhosphosite_annotation.py gives them the features at their position.
    """
    gtf = cds_lines(CANONICAL, [(101, 112), (201, 212), (301, 312)]) + cds_lines(ISOFORM, [(101, 112), (301, 312)])
    files = {"parsed.txt": "\n".join(line for line in PARSED.splitlines() if "[P0ISO1-1]" not in line) + "\n",
             "pep.fa": f">{CANONICAL}.1 pep\nMASKTTTTGSYW\n>{ISOFORM}.1 pep\nMASKGSYW\n", "ensembl.gtf": gtf,
             "orfs.faa": ">PB.1.1 ORF\nMASKGSYW*\n", "orfs.gtf": cds_lines("PB.1.1", [(101, 112), (301, 312)])}
    result, rows = run_with_files(run_script, tmp_path, files, "--ensembl_fasta", "pep.fa", "--ensembl_gtf", "ensembl.gtf",
                                  "--extra_fasta", "orfs.faa", "--extra_gtf", "orfs.gtf",
                                  "--anchor", UNIPROT_ANCHOR_DEFAULT, "--output_match", tmp_path / "match.tsv")
    assert result.returncode == 0, result.stderr
    assert [(row[1], row[4], row[5], row[10]) for row in rows if row[13] == CANONICAL] == CANONICAL_PLACES
    assert [row for row in rows if row[13] in (ISOFORM, "PB.1.1")] == []
    assert "1 proteins match an alternative UniProt isoform" in result.stderr and ISOFORM in result.stderr
    assert "listed as id_isoform" in result.stderr
    matches = dict(line.split("\t")[:2] for line in (tmp_path / "match.tsv").read_text().splitlines())
    assert (matches[CANONICAL], matches[ISOFORM], matches["PB.1.1"]) == ("sequence", "id_isoform", "id_isoform")


def test_isoform_with_a_canonical_protein_matched_by_id_is_not_listed_for_the_position(run_script, tmp_path):
    gtf = cds_lines(CANONICAL, [(101, 112), (201, 212), (301, 312)]) + cds_lines(ISOFORM, [(101, 112), (301, 312)])
    files = {"pep.fa": f">{CANONICAL}.1 pep\nMASKTTTTGSYW\n>{ISOFORM}.1 pep\nMASKGSYW\n", "ensembl.gtf": gtf}
    result, rows = run_with_files(run_script, tmp_path, files, "--ensembl_fasta", "pep.fa", "--ensembl_gtf", "ensembl.gtf",
                                  "--anchor", UNIPROT_ANCHOR_DEFAULT, "--output_match", tmp_path / "match.tsv")
    assert result.returncode == 0, result.stderr
    matches = dict(line.split("\t")[:2] for line in (tmp_path / "match.tsv").read_text().splitlines())
    assert (matches[CANONICAL], matches[ISOFORM]) == ("id", "id")


def test_piece_of_two_uniprot_proteins_is_listed_and_gets_nothing(run_script, tmp_path):
    uniprot = LONG_FASTA + f">sp|P0LNG9|LNG9_HUMAN Synthetic paralog\nMKK{LONG[5:]}\n"
    log, places, matches = run_tiers(run_script, tmp_path, {"ENSP00000000202": "M" + LONG[11:50]},
                                     piece_cds("ENSP00000000202", 11, 50), uniprot=uniprot)
    assert places["ENSP00000000202"] == []
    assert matches == {"ENSP00000000202": ("several_fragments", "P0LNG1,P0LNG9", "11-50,9-48")}
    assert log.count("are an exact piece of several UniProt proteins") == 1
    assert "1 proteins are an exact piece" in log and "They are listed as several_fragments in" in log


def test_orf_with_the_sequence_of_a_protein_matched_by_id_is_matched_by_id(run_script, tmp_path):
    """
    A long-read ORF has no ID that UniProt can list. With the sequence of an Ensembl protein that UniProt lists it
    gets the features placed through that protein, so it is not matched again by its sequence to another entry.
    """
    uniprot = LONG_FASTA + f">tr|A0A0LNG7|A0A0LNG7_HUMAN Isoform of P0LNG1, Synthetic long\n{LONG}\n"
    files = {"uniprot.fasta": uniprot, "phosphosite.txt": LONG_PHOSPHOSITE,
             "parsed.txt": "P0LNG1\t9606\tDR\tEnsembl\tENST00000000201.1\tENSP00000000201.1\tENSG00000000201.1\n" + LONG_PARSED
                           + "A0A0LNG7\t9606\tFT\tMOD_RES\t26\t27\tPhosphotyrosine\n",
             "pep.fa": f">ENSP00000000201.1 pep\n{LONG}\n", "ensembl.gtf": piece_cds("ENSP00000000201", 1, 60),
             "orfs.faa": f">PB.1.1\tPB.1.1.p1\n{LONG}*\n>PB.1.2\tPB.1.2.p1\nM{LONG[11:50]}*\n",
             "orfs.gtf": ('1\tSQANTI3\tCDS\t1001\t1183\t.\t+\t.\ttranscript_id "PB.1.1"; gene_id "G1";\n'
                          '1\tSQANTI3\tCDS\t1031\t1153\t.\t+\t.\ttranscript_id "PB.1.2"; gene_id "G1";\n')}
    result, rows = run_with_files(run_script, tmp_path, files, "--ensembl_fasta", "pep.fa", "--ensembl_gtf", "ensembl.gtf",
                                  "--extra_fasta", "orfs.faa", "--extra_gtf", "orfs.gtf", "--output_match", tmp_path / "match.tsv")
    assert result.returncode == 0, result.stderr
    assert [row for row in rows if row[13] == "PB.1.1"] == []
    assert "Phosphotyrosine" not in [row[1] for row in rows]
    # The ORF that is a piece has its stop codon in the CDS, which is not part of the piece
    assert [(row[1], row[6], row[7], row[15]) for row in rows if row[13] == "PB.1.2"] == [
        ("Phosphoserine", "1040", "1042", "fragment:P0LNG1"), ("phosphothreonine", "1133", "1135", "fragment:P0LNG1")]
    assert (tmp_path / "match.tsv").read_text().splitlines()[1:] == [
        "PB.1.1\tid\tP0LNG1\tNA", "PB.1.2\tfragment\tP0LNG1\t11-50", "ENSP00000000201\tid\tP0LNG1\tNA"]
