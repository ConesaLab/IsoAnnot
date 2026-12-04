import pytest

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


def run_genomic_coordinates(run_script, tmp_path, gtf_text, ensembl_fasta):
    """Runs the script on the synthetic gene and returns its log and the rows of the domain file."""
    files = {"uniprot.fasta": UNIPROT_FASTA, "pep.fa": ensembl_fasta, "parsed.txt": PARSED,
             "phosphosite.txt": PHOSPHOSITE, "ensembl.gtf": gtf_text}
    for name, text in files.items():
        (tmp_path / name).write_text(text)
    result = run_script("uniprotPhosphosite_genomicCoordinates.py", "--uniprot_fasta", tmp_path / "uniprot.fasta",
                        "--ensembl_fasta", tmp_path / "pep.fa", "--uniprot_parsed", tmp_path / "parsed.txt",
                        "--phosphosite_files", tmp_path / "phosphosite.txt", "--ensembl_gtf", tmp_path / "ensembl.gtf",
                        "--biomart_host", "https://www.ensembl.org", "--output_protein", tmp_path / "protein.txt",
                        "--output_domain", tmp_path / "domain.txt")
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


@pytest.mark.parametrize("anchor", ["sequence", "both"])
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
    """The default (links) leaves a protein without a cross-reference out, as before."""
    files = {"parsed.txt": FEATURES_ONLY, "pep.fa": f">{CANONICAL}.1 pep\nMASKTTTTGSYW\n",
             "ensembl.gtf": cds_lines(CANONICAL, [(101, 112), (201, 212), (301, 312)])}
    result, rows = run_with_files(run_script, tmp_path, files, "--ensembl_fasta", "pep.fa", "--ensembl_gtf", "ensembl.gtf")
    assert result.returncode == 0, result.stderr
    assert rows == []


def test_both_keeps_the_features_of_an_isoform_that_differs_in_one_residue(run_script, tmp_path):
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
    for anchor in ("links", "both", "sequence"):
        result, rows = run_with_files(run_script, tmp_path, files, "--ensembl_fasta", "pep.fa", "--ensembl_gtf", "ensembl.gtf",
                                      "--anchor", anchor)
        assert result.returncode == 0, result.stderr
        places[anchor] = sorted(tuple(row) for row in rows)
    assert ("Phosphothreonine", "251", "253", ISOFORM) in [(row[1], row[4], row[5], row[13]) for row in places["links"]]
    assert places["both"] == places["links"]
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


@pytest.mark.parametrize("strand", ["+", "-"])
def test_extra_proteins_are_anchors_by_sequence_without_ensembl_or_refseq(run_script, tmp_path, strand):
    """
    ORFs as SQANTI3 writes them: named after the transcript, with a final "*" and the stop codon in the CDS.
    No Ensembl, RefSeq or chromosome table is given, and the default anchor (links) does not leave them out.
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
    result, rows = run_with_files(run_script, tmp_path, files, "--extra_fasta", "orfs.faa", "--extra_gtf", "orfs.gtf")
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
