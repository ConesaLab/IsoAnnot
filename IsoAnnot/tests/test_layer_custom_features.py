import gzip
import os
import sys

import pytest

main_path = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "scripts"))
sys.path.insert(0, main_path)

from IsoAnnot import is_gene_model_line
from layer_custom_features import genome_blocks, make_structure, protein_span, transcript_span

# Isoforms of the run: ID -> (chromosome, strand, exons, CDS on the transcript). The first two are the
# example of the documentation: one gene on the plus strand of chromosome 22, whose protein starts at
# position 50 of the transcript. PB.12.2 skips the second exon, which codes for 100 amino acids.
ISOFORMS = {
    "PB.12.1": ("22", "+", [(1000, 1200), (2000, 2299), (3000, 3500)], (50, 949)),
    "PB.12.2": ("22", "+", [(1000, 1200), (3000, 3500)], (50, 649)),
    # Single exon on the other strand, over the first exon of PB.12
    "ANTI.1": ("22", "-", [(1050, 1150)], None),
    # Minus strand: M.2 has one more exon and M.3 keeps the intron
    "M.1": ("22", "-", [(5000, 5099), (6000, 6199)], (21, 290)),
    "M.2": ("22", "-", [(5000, 5099), (5500, 5549), (6000, 6199)], None),
    "M.3": ("22", "-", [(5000, 6199)], None),
}

# Gene models of the custom annotation, as GFF3: MYGENE1.t1 has the three exons of PB.12.1 and MGENE.t1
# the two of M.1, with the same CDS. NOCDS.t1 has no CDS.
GENE_MODELS_GFF3 = (
    "22\tmy_annotation\tgene\t1000\t3500\t.\t+\t.\tID=MYGENE1\n"
    "22\tmy_annotation\tmRNA\t1000\t3500\t.\t+\t.\tID=MYGENE1.t1; Parent=MYGENE1\n"
    "22\tmy_annotation\texon\t1000\t1200\t.\t+\t.\tParent=MYGENE1.t1\n"
    "22\tmy_annotation\texon\t2000\t2299\t.\t+\t.\tParent=MYGENE1.t1\n"
    "22\tmy_annotation\texon\t3000\t3500\t.\t+\t.\tParent=MYGENE1.t1\n"
    "22\tmy_annotation\tCDS\t1049\t1200\t.\t+\t0\tParent=MYGENE1.t1\n"
    "22\tmy_annotation\tCDS\t2000\t2299\t.\t+\t1\tParent=MYGENE1.t1\n"
    "22\tmy_annotation\tCDS\t3000\t3447\t.\t+\t1\tParent=MYGENE1.t1\n"
    "22\tmy_annotation\tmRNA\t5000\t6199\t.\t-\t.\tID=MGENE.t1\n"
    "22\tmy_annotation\texon\t5000\t5099\t.\t-\t.\tParent=MGENE.t1\n"
    "22\tmy_annotation\texon\t6000\t6199\t.\t-\t.\tParent=MGENE.t1\n"
    "22\tmy_annotation\tCDS\t5010\t5099\t.\t-\t0\tParent=MGENE.t1\n"
    "22\tmy_annotation\tCDS\t6000\t6179\t.\t-\t0\tParent=MGENE.t1\n"
    "22\tmy_annotation\texon\t1000\t1200\t.\t+\t.\tParent=NOCDS.t1\n"
)

GENE_MODELS_GTF = (
    '22\tmy_annotation\ttranscript\t1000\t3500\t.\t+\t.\tgene_id "MYGENE1"; transcript_id "MYGENE1.t1";\n'
    '22\tmy_annotation\texon\t1000\t1200\t.\t+\t.\tgene_id "MYGENE1"; transcript_id "MYGENE1.t1";\n'
    '22\tmy_annotation\texon\t2000\t2299\t.\t+\t.\tgene_id "MYGENE1"; transcript_id "MYGENE1.t1";\n'
    '22\tmy_annotation\texon\t3000\t3500\t.\t+\t.\tgene_id "MYGENE1"; transcript_id "MYGENE1.t1";\n'
    '22\tmy_annotation\tCDS\t1049\t1200\t.\t+\t0\tgene_id "MYGENE1"; transcript_id "MYGENE1.t1";\n'
    '22\tmy_annotation\tCDS\t2000\t2299\t.\t+\t1\tgene_id "MYGENE1"; transcript_id "MYGENE1.t1";\n'
    '22\tmy_annotation\tCDS\t3000\t3447\t.\t+\t1\tgene_id "MYGENE1"; transcript_id "MYGENE1.t1";\n'
)


def write_isoforms(folder, isoforms=ISOFORMS, chromosome_names=None, cds_type=None):
    """
    genePred and classification files of the isoforms, as rules run_gtftogenepred and run_sqanti write them.
    cds_type adds the CDS_type column of SQANTI3, which referenceSQANTI.py does not write.
    """
    chromosome_names = chromosome_names or {}
    genepred, classification = folder / "genePrediction.txt", folder / "classification.txt"
    with open(genepred, "w") as gp, open(classification, "w") as cl:
        cl.write("isoform\tchrom\tstrand\tlength\tcoding\tCDS_start\tCDS_end" + ("\tCDS_type\n" if cds_type else "\n"))
        for isoform_id, (chrom, strand, exons, cds) in isoforms.items():
            starts = ",".join(str(start - 1) for start, end in exons) + ","
            ends = ",".join(str(end) for start, end in exons) + ","
            gp.write(f"{isoform_id}\t{chromosome_names.get(chrom, chrom)}\t{strand}\t{exons[0][0] - 1}\t{exons[-1][1]}\t"
                     f"{exons[0][0] - 1}\t{exons[-1][1]}\t{len(exons)}\t{starts}\t{ends}\n")
            length = sum(end - start + 1 for start, end in exons)
            coding = f"coding\t{cds[0]}\t{cds[1]}" if cds else "non_coding\tNA\tNA"
            cl.write(f"{isoform_id}\t{chrom}\t{strand}\t{length}\t{coding}" + (f"\t{cds_type if cds else 'NA'}\n" if cds_type else "\n"))
    return genepred, classification


@pytest.fixture
def run_layer(run_script, tmp_path):
    """
    Runs layer_custom_features.py on a GFF3 text and the isoforms above. Returns the CompletedProcess and
    the lines of the transcript layer, the protein layer and the table of left out features.
    A list of texts is given as several files: custom_1.gff3, custom_2.gff3...
    """
    def _run(gff3_text, *extra, filename="custom.gff3", **isoform_options):
        genepred, classification = write_isoforms(tmp_path, **isoform_options)
        custom = [tmp_path / filename]
        if not isinstance(gff3_text, str):
            custom = [tmp_path / f"custom_{number}.gff3" for number in range(1, len(gff3_text) + 1)]
        for custom_file, text in zip(custom, [gff3_text] if isinstance(gff3_text, str) else gff3_text):
            if filename.endswith(".gz"):
                with gzip.open(custom_file, "wt") as handle:
                    handle.write(text)
            else:
                custom_file.write_text(text)
        outputs = [tmp_path / "layer_custom_transcript.gtf", tmp_path / "layer_custom_protein.gtf",
                   tmp_path / "layer_custom_left_out.tsv"]
        result = run_script("layer_custom_features.py", "--custom_annotation", *custom, "--genepred_file", genepred,
                            "--classification_file", classification, "--output_transcript", outputs[0],
                            "--output_protein", outputs[1], "--output_left_out", outputs[2], *extra)
        return (result, *[output.read_text().splitlines() if output.exists() else None for output in outputs])
    return _run


# The three ways of the documentation to say where a feature is, with its gene and its numbers
DOCUMENTATION_EXAMPLE = GENE_MODELS_GFF3 + (
    "##gff-version 3\n"
    "22\tmy_m6A_experiment\tm6A_site\t2100\t2100\t.\t+\t.\tID=m6A_17; PosType=T\n"
    "22\tmy_proteomics\tphosphosite\t3100\t3102\t.\t+\t.\tID=pS_4; PosType=P\n"
    "MYGENE1.t1\tmy_predictor\tbinding_domain\t160\t180\t.\t.\t.\tID=dom_3; PosType=P\n"
    "MYGENE1.t1\tmy_predictor\tbinding_domain\t120\t180\t.\t.\t.\tID=dom_4; PosType=P\n"
    "PB.12.1\tmy_uORF_tool\tuORF\t10\t40\t.\t.\t.\tID=uORF_1; PosType=T\n"
)
DOCUMENTATION_TRANSCRIPT = [
    "PB.12.1\tmy_m6A_experiment\tm6A_site\t302\t302\t.\t.\t.\tID=m6A_17; PosType=T",
    "PB.12.1\tmy_uORF_tool\tuORF\t10\t40\t.\t.\t.\tID=uORF_1; PosType=T",
]
DOCUMENTATION_PROTEIN = [
    "PB.12.1\tmy_predictor\tbinding_domain\t120\t180\t.\t.\t.\tID=dom_4; PosType=P",
    "PB.12.1\tmy_predictor\tbinding_domain\t160\t180\t.\t.\t.\tID=dom_3; PosType=P",
    "PB.12.1\tmy_proteomics\tphosphosite\t185\t185\t.\t.\t.\tID=pS_4; PosType=P",
    "PB.12.2\tmy_predictor\tbinding_domain\t60\t80\t.\t.\t.\tID=dom_3; PosType=P",
    "PB.12.2\tmy_proteomics\tphosphosite\t85\t85\t.\t.\t.\tID=pS_4; PosType=P",
]


@pytest.mark.parametrize("filename", ["custom.gff3", "custom.gff3.gz"])
def test_documentation_example(run_layer, filename):
    """
    The example of the documentation, plain and gzipped. The m6A site is in the exon PB.12.2 skips. The
    codon 3100-3102 is amino acid 185 of one protein and 85 of the other. Residues 160-180 of MYGENE1.t1
    are in the third exon (3025-3087), so both isoforms get them. Residues 120-180 start in the second
    exon, so PB.12.2 gets nothing of that domain. The uORF line is copied.
    """
    result, transcript, protein, left_out = run_layer(DOCUMENTATION_EXAMPLE, filename=filename)
    assert result.returncode == 0, result.stderr
    assert transcript == DOCUMENTATION_TRANSCRIPT
    assert protein == DOCUMENTATION_PROTEIN
    assert left_out == ["line\tID\tcolumn_1\tstart\tend\tPosType\treason"]
    summary = [line for line in result.stderr.splitlines() if line.startswith(("INFO:root:5 features", "WARNING"))]
    assert summary == [f"INFO:root:5 features read from {result.args[3]}: 2 on the genome, 2 on transcripts of the "
                       f"custom annotation and 1 on isoforms of the run. 14 gene model lines are not features.",
                       "INFO:root:5 features were written, as 2 transcript lines and 5 protein lines."]


def test_several_files_give_the_result_of_one(run_layer, tmp_path):
    """
    The custom annotation in three files gives the layers of the same lines in one file. The features of
    the second file are on a transcript whose gene model is in the first, and the mRNA line of MYGENE1.t1
    is in another file than its exons.
    """
    lines = DOCUMENTATION_EXAMPLE.splitlines(keepends=True)
    files = ["".join(lines[2:14]), "".join(lines[14:18]), "".join(lines[:2] + lines[18:])]
    result, transcript, protein, left_out = run_layer(files)
    assert result.returncode == 0, result.stderr
    assert transcript == DOCUMENTATION_TRANSCRIPT
    assert protein == DOCUMENTATION_PROTEIN
    assert left_out == ["line\tID\tcolumn_1\tstart\tend\tPosType\treason"]
    names = ", ".join(str(tmp_path / f"custom_{number}.gff3") for number in (1, 2, 3))
    assert (f"INFO:root:5 features read from {names}: 2 on the genome, 2 on transcripts of the custom annotation and "
            f"1 on isoforms of the run. 14 gene model lines are not features.") in result.stderr


def test_several_files_name_the_file_of_each_line(run_layer):
    """With several files, the table of left out features says which file a line is in."""
    intron = "22\tmy_exp\tpeak\t2500\t2600\t.\t+\t.\tID=intron\n"
    result, transcript, _, left_out = run_layer([GENE_MODELS_GFF3, "# my peaks\n" + intron])
    assert result.returncode == 0, result.stderr
    assert transcript == []
    assert left_out[1:] == ["custom_2.gff3:2\tintron\t22\t2500\t2600\tT\toutside every exon"]


def test_several_files_with_lines_that_cannot_be_used(run_layer, tmp_path):
    """The message that stops the run gives the lines of each file."""
    intron = "22\tmy_exp\tpeak\t2500\t2600\t.\t+\t.\tID=intron\n"
    result, transcript, _, _ = run_layer([intron + "22\tmy_exp\tpeak\t2500\t2600\t.\t+\t.\tName=no_id\n",
                                          intron + "nowhere\tmy_exp\tpeak\t1\t2\t.\t+\t.\tID=x\n" * 2])
    assert result.returncode != 0
    assert (f"ERROR:root:1 lines of {tmp_path}/custom_1.gff3 cannot be used. Correct them and run IsoAnnot again:\n"
            f"- 1 lines have no ID in the attributes (lines 2)\n"
            f"2 lines of {tmp_path}/custom_2.gff3 cannot be used. Correct them and run IsoAnnot again:\n"
            f"- 2 lines have a column 1 that is not a chromosome of the genome, a transcript of the custom annotation, "
            f"a transcript of the Ensembl or RefSeq annotation of the run or an isoform of the run (lines 2, 3)") in result.stderr
    assert transcript is None


# The annotations of the databases of the run, as the pipeline prepares them. The Ensembl transcript has the
# exons and the CDS of MYGENE1.t1 (PB.12.1), and its version apart from its ID. The RefSeq one is MGENE.t1
# (M.1) on the chromosome name of NCBI. A GTF leaves the stop codon out of the CDS.
ENSEMBL_GTF = "".join(
    f'22\thavana\t{feature}\t{start}\t{end}\t.\t+\t{phase}\tgene_id "ENSG00000000101"; gene_version "7"; '
    f'transcript_id "{transcript}"; transcript_version "2"; gene_name "MYGENE1";\n'
    for transcript, lines in [
        ("ENST00000000101", [("transcript", 1000, 3500, "."), ("exon", 1000, 1200, "."), ("exon", 2000, 2299, "."),
                             ("exon", 3000, 3500, "."), ("CDS", 1049, 1200, "0"), ("CDS", 2000, 2299, "1"),
                             ("CDS", 3000, 3444, "1"), ("stop_codon", 3445, 3447, "0")]),
        ("ENST00000000999", [("exon", 1000, 1200, ".")])]
    for feature, start, end, phase in lines)
REFSEQ_GTF = "".join(
    f'NC_000022.11\tBestRefSeq\t{feature}\t{start}\t{end}\t.\t-\t{phase}\tgene_id "MGENE"; transcript_id "NM_000101.3";\n'
    for feature, start, end, phase in [("exon", 5000, 5099, "."), ("exon", 6000, 6199, "."), ("CDS", 5013, 5099, "0"),
                                       ("CDS", 6000, 6179, "0")])


@pytest.fixture
def database_gtfs(tmp_path):
    """--chr_ref and --database_gtfs with the two annotations above."""
    ensembl, refseq, chr_ref = tmp_path / "ensembl.gtf", tmp_path / "refseq.gtf", tmp_path / "chr2acc"
    ensembl.write_text(ENSEMBL_GTF)
    refseq.write_text(REFSEQ_GTF)
    chr_ref.write_text("#Chromosome\tAccession.version\n22\tNC_000022.11\n")
    return ["--chr_ref", chr_ref, "--database_gtfs", ensembl, refseq]


@pytest.mark.parametrize("ensembl_id, refseq_id", [("ENST00000000101", "NM_000101"), ("ENST00000000101.2", "NM_000101.3"),
                                                   ("transcript:ENST00000000101", "NM_000101.3")])
def test_features_on_database_transcripts(run_layer, database_gtfs, ensembl_id, refseq_id):
    """
    Column 1 can be a transcript of the Ensembl or RefSeq annotation of the run, with or without its
    version. The numbers are those of the same features on MYGENE1.t1 and MGENE.t1 (test_documentation_example
    and test_minus_strand): the positions go to the genome through the exons of the transcript, also from
    the chromosome name of NCBI, and then to every isoform that contains them.
    """
    result, transcript, protein, left_out = run_layer(
        f"{ensembl_id}\tmy_predictor\tbinding_domain\t160\t180\t.\t.\t.\tID=dom_3; PosType=P\n"
        f"{ensembl_id}\tmy_predictor\tbinding_domain\t120\t180\t.\t.\t.\tID=dom_4; PosType=P\n"
        f"{refseq_id}\tmy_exp\tmotif\t190\t210\t.\t.\t.\tID=d\n"
        f"{refseq_id}\tmy_exp\tresidue\t27\t27\t.\t.\t.\tID=e; PosType=P\n", *database_gtfs)
    assert result.returncode == 0, result.stderr
    assert transcript == ["M.1\tmy_exp\tmotif\t190\t210\t.\t.\t.\tID=d; PosType=T"]
    assert protein == ["M.1\tmy_exp\tresidue\t27\t27\t.\t.\t.\tID=e; PosType=P"] + DOCUMENTATION_PROTEIN[:2] + [DOCUMENTATION_PROTEIN[3]]
    assert left_out == ["line\tID\tcolumn_1\tstart\tend\tPosType\treason"]
    assert ("0 on transcripts of the custom annotation and 0 on isoforms of the run. 4 on transcripts of the Ensembl or "
            "RefSeq annotation. 0 gene model lines are not features.") in result.stderr
    assert "WARNING" not in result.stderr


def test_database_transcript_follows_the_rules_of_the_custom_annotation(run_layer, database_gtfs):
    """
    A feature on a database transcript is left out for the reasons of one on a transcript of the custom
    annotation: positions outside the transcript or its protein, a protein feature on a transcript without
    CDS, and a piece no isoform has whole. The stop codon is not an amino acid: the protein has 299.
    """
    result, transcript, protein, left_out = run_layer(
        "ENST00000000101\tmy_exp\tresidue\t299\t299\t.\t.\t.\tID=last; PosType=P\n"
        "ENST00000000101\tmy_exp\tresidue\t300\t300\t.\t.\t.\tID=stop; PosType=P\n"
        "ENST00000000101\tmy_exp\tsite\t1000\t1010\t.\t.\t.\tID=after_the_transcript\n"
        "ENST00000000999\tmy_exp\tresidue\t5\t5\t.\t.\t.\tID=no_cds; PosType=P\n"
        "NM_000101.3\tmy_exp\tsite\t1\t300\t.\t.\t.\tID=whole_transcript\n", *database_gtfs,
        isoforms={name: ISOFORMS[name] for name in ("PB.12.1", "M.2", "M.3")})
    assert result.returncode == 0, result.stderr
    assert transcript == []
    assert protein == ["PB.12.1\tmy_exp\tresidue\t299\t299\t.\t.\t.\tID=last; PosType=P"]
    assert left_out[1:] == [
        "2\tstop\tENST00000000101\t300\t300\tP\tpositions outside the transcript of the annotation, or outside its protein",
        "3\tafter_the_transcript\tENST00000000101\t1000\t1010\tT\tpositions outside the transcript of the annotation, or outside its protein",
        "4\tno_cds\tENST00000000999\t5\t5\tP\tprotein feature on a transcript of an annotation that has no CDS",
        "5\twhole_transcript\tNM_000101.3\t1\t300\tT\tno isoform contains the whole feature in one piece"]


def test_database_transcript_of_another_version(run_layer, database_gtfs):
    """A version that is not the one of the annotation is used with one warning, with the number of features and an example."""
    result, _, protein, _ = run_layer(
        "ENST00000000101.1\tmy_predictor\tbinding_domain\t160\t180\t.\t.\t.\tID=dom_3; PosType=P\n"
        "NM_000101.2\tmy_exp\tresidue\t27\t27\t.\t.\t.\tID=e; PosType=P\n"
        "NM_000101.3\tmy_exp\tresidue\t27\t27\t.\t.\t.\tID=f; PosType=P\n", *database_gtfs)
    assert result.returncode == 0, result.stderr
    assert len(protein) == 4
    assert [line for line in result.stderr.splitlines() if line.startswith("WARNING")] == [
        "WARNING:root:2 features are on a version of a transcript that is not the one of the annotation of the run, for "
        "example ENST00000000101.1 (line 1), which is ENST00000000101.2 there. Their positions were read on the transcript "
        "of the annotation: check that they are the same in both versions."]


def test_database_transcript_that_is_not_in_the_annotation_stops_the_run(run_layer, database_gtfs):
    """A transcript that the annotations of the run do not have stops the run, as any unknown column 1. Without databases too."""
    line = "ENST00000249014\tmy_exp\tsite\t5\t5\t.\t.\t.\tID=a\n"
    for extra in (database_gtfs, []):
        result, _, _, _ = run_layer(line, *extra)
        assert result.returncode != 0
        assert ("- 1 lines have a column 1 that is not a chromosome of the genome, a transcript of the custom annotation, a "
                "transcript of the Ensembl or RefSeq annotation of the run or an isoform of the run (lines 1)") in result.stderr


def test_isoform_and_custom_transcript_come_before_the_database(run_layer, database_gtfs, tmp_path):
    """
    In the ensembl and refseq modes the isoforms are the transcripts of the database: a line on one of
    them is copied, as before. A transcript of the custom annotation is also used before the database one.
    """
    isoforms = {"ENST00000000101": ISOFORMS["PB.12.1"], "PB.12.2": ISOFORMS["PB.12.2"]}
    result, transcript, _, _ = run_layer("ENST00000000101\tmy_exp\tsite\t500\t500\t.\t.\t.\tID=a\n", *database_gtfs, isoforms=isoforms)
    assert result.returncode == 0, result.stderr
    assert transcript == ["ENST00000000101\tmy_exp\tsite\t500\t500\t.\t.\t.\tID=a; PosType=T"]
    assert "1 on isoforms of the run. 0 gene model lines" in result.stderr


def test_only_the_named_database_transcripts_are_read(tmp_path):
    """read_transcripts with the IDs wanted skips every other line of a database GTF without parsing it."""
    from custom_gene_models import read_transcripts
    gtf = tmp_path / "ensembl.gtf"
    gtf.write_text(ENSEMBL_GTF + "this line is not a GTF line\n")
    transcripts = read_transcripts(str(gtf), wanted={"ENST00000000999"})
    assert list(transcripts) == ["ENST00000000999"]
    assert transcripts["ENST00000000999"]["exons"] == [(1000, 1200)] and transcripts["ENST00000000999"]["version"] == "2"
    assert read_transcripts(str(gtf), wanted={"NM_000101"}) == {}


def test_gene_models_from_a_gtf(run_layer, tmp_path):
    """The gene models of the custom annotation can come in their own file, here a GTF."""
    gene_models = tmp_path / "my_annotation.gtf"
    gene_models.write_text(GENE_MODELS_GTF)
    result, transcript, protein, _ = run_layer(
        "MYGENE1.t1\tmy_predictor\tbinding_domain\t160\t180\t.\t.\t.\tID=dom_3; PosType=P\n"
        "MYGENE1.t1\tmy_predictor\tmotif\t527\t589\t.\t.\t.\tID=same_bases\n", "--gene_models", gene_models)
    assert result.returncode == 0, result.stderr
    assert protein == ["PB.12.1\tmy_predictor\tbinding_domain\t160\t180\t.\t.\t.\tID=dom_3; PosType=P",
                       "PB.12.2\tmy_predictor\tbinding_domain\t60\t80\t.\t.\t.\tID=dom_3; PosType=P"]
    # Without PosType it is a transcript feature: the same bases, on the transcript of each isoform
    assert transcript == ["PB.12.1\tmy_predictor\tmotif\t527\t589\t.\t.\t.\tID=same_bases; PosType=T",
                          "PB.12.2\tmy_predictor\tmotif\t227\t289\t.\t.\t.\tID=same_bases; PosType=T"]


def test_minus_strand(run_layer):
    """
    On the minus strand the transcript starts at the last base of the genome. M.1, M.2 and M.3 share it,
    so base 6150 is position 50 of the three. The CDS of M.1 starts at position 21: bases 6099-6101 are
    its codon 27, and 6100-6102 touch codons 26 and 27. Positions 190-210 of MGENE.t1 cross its junction
    (5090-5099 and 6000-6010): M.2 has an exon in between and M.3 keeps the intron, so only M.1 has them
    in one piece.
    """
    result, transcript, protein, left_out = run_layer(GENE_MODELS_GFF3 + (
        "22\tmy_exp\tsite\t6150\t6150\t.\t-\t.\tID=a\n"
        "22\tmy_exp\tresidue\t6099\t6101\t.\t-\t.\tID=b; PosType=P\n"
        "22\tmy_exp\tresidue\t6100\t6102\t.\t-\t.\tID=c; PosType=P\n"
        "MGENE.t1\tmy_exp\tmotif\t190\t210\t.\t.\t.\tID=d; Name=My motif; Desc=Crosses the junction\n"
        "MGENE.t1\tmy_exp\tresidue\t27\t27\t.\t.\t.\tPosType=P;ID=e\n"))
    assert result.returncode == 0, result.stderr
    assert transcript == [
        "M.1\tmy_exp\tmotif\t190\t210\t.\t.\t.\tID=d; Name=My motif; Desc=Crosses the junction; PosType=T",
        "M.1\tmy_exp\tsite\t50\t50\t.\t.\t.\tID=a; PosType=T",
        "M.2\tmy_exp\tsite\t50\t50\t.\t.\t.\tID=a; PosType=T",
        "M.3\tmy_exp\tsite\t50\t50\t.\t.\t.\tID=a; PosType=T"]
    assert protein == ["M.1\tmy_exp\tresidue\t26\t27\t.\t.\t.\tID=c; PosType=P",
                       "M.1\tmy_exp\tresidue\t27\t27\t.\t.\t.\tID=b; PosType=P",
                       "M.1\tmy_exp\tresidue\t27\t27\t.\t.\t.\tID=e; PosType=P"]
    assert len(left_out) == 1


def test_strand(run_layer):
    """A feature with a strand goes to the isoforms of that strand only, and one without strand to both."""
    result, transcript, _, left_out = run_layer(
        "22\tmy_exp\tsite\t1100\t1100\t.\t.\t.\tID=no_strand\n"
        "22\tmy_exp\tsite\t1100\t1100\t.\t+\t.\tID=plus\n"
        "22\tmy_exp\tsite\t1100\t1100\t.\t-\t.\tID=minus\n"
        "22\tmy_exp\tsite\t2100\t2100\t.\t-\t.\tID=minus_alone\n")
    assert result.returncode == 0, result.stderr
    assert transcript == ["ANTI.1\tmy_exp\tsite\t51\t51\t.\t.\t.\tID=minus; PosType=T",
                          "ANTI.1\tmy_exp\tsite\t51\t51\t.\t.\t.\tID=no_strand; PosType=T",
                          "PB.12.1\tmy_exp\tsite\t101\t101\t.\t.\t.\tID=no_strand; PosType=T",
                          "PB.12.1\tmy_exp\tsite\t101\t101\t.\t.\t.\tID=plus; PosType=T",
                          "PB.12.2\tmy_exp\tsite\t101\t101\t.\t.\t.\tID=no_strand; PosType=T",
                          "PB.12.2\tmy_exp\tsite\t101\t101\t.\t.\t.\tID=plus; PosType=T"]
    assert left_out[1:] == ["4\tminus_alone\t22\t2100\t2100\tT\tonly isoforms of the other strand have exons there"]


def test_features_left_out(run_layer):
    """
    Features that no isoform can take are counted by reason in one warning and listed in a table, with
    the line of the input file. None of them stops the run.
    """
    result, transcript, protein, left_out = run_layer(GENE_MODELS_GFF3 + (
        "22\tmy_exp\tpeak\t2500\t2600\t.\t+\t.\tID=intron\n"
        "22\tmy_exp\tpeak\t900\t950\t.\t.\t.\tID=promoter\n"
        "22\tmy_exp\tpeak\t1195\t1205\t.\t+\t.\tID=over_the_exon_end\n"
        "22\tmy_exp\tresidue\t1010\t1012\t.\t+\t.\tID=in_the_5UTR; PosType=P\n"
        "22\tmy_exp\tsite\t2100\t2100\t.\t-\t.\tID=other_strand\n"
        "MYGENE1.t1\tmy_exp\tresidue\t400\t400\t.\t.\t.\tID=after_the_protein; PosType=P\n"
        "MYGENE1.t1\tmy_exp\tsite\t1000\t1010\t.\t.\t.\tID=after_the_transcript\n"
        "NOCDS.t1\tmy_exp\tresidue\t5\t5\t.\t.\t.\tID=no_cds; PosType=P\n"
        "PB.12.2\tmy_exp\tsite\t700\t710\t.\t.\t.\tID=after_the_isoform\n"
        "ANTI.1\tmy_exp\tresidue\t1\t5\t.\t.\t.\tID=no_protein; PosType=P\n"
        "22\tmy_exp\tsite\t1100\t1100\t.\t+\t.\tID=written\n"))
    assert result.returncode == 0, result.stderr
    assert transcript == ["PB.12.1\tmy_exp\tsite\t101\t101\t.\t.\t.\tID=written; PosType=T",
                          "PB.12.2\tmy_exp\tsite\t101\t101\t.\t.\t.\tID=written; PosType=T"]
    assert protein == []
    assert left_out == [
        "line\tID\tcolumn_1\tstart\tend\tPosType\treason",
        "15\tintron\t22\t2500\t2600\tT\toutside every exon",
        "16\tpromoter\t22\t900\t950\tT\toutside every exon",
        "17\tover_the_exon_end\t22\t1195\t1205\tT\tno isoform contains the whole feature in one piece",
        "18\tin_the_5UTR\t22\t1010\t1012\tP\tprotein feature inside the exons of an isoform but not inside its CDS",
        "19\tother_strand\t22\t2100\t2100\tT\tonly isoforms of the other strand have exons there",
        "20\tafter_the_protein\tMYGENE1.t1\t400\t400\tP\tpositions outside the transcript of the annotation, or outside its protein",
        "21\tafter_the_transcript\tMYGENE1.t1\t1000\t1010\tT\tpositions outside the transcript of the annotation, or outside its protein",
        "22\tno_cds\tNOCDS.t1\t5\t5\tP\tprotein feature on a transcript of an annotation that has no CDS",
        "23\tafter_the_isoform\tPB.12.2\t700\t710\tT\tpositions outside the isoform, or outside its protein",
        "24\tno_protein\tANTI.1\t1\t5\tP\tpositions outside the isoform, or outside its protein"]
    warnings = [line for line in result.stderr.splitlines() if line.startswith("WARNING")]
    assert warnings == [
        "WARNING:root:10 features were left out (1: protein feature inside the exons of an isoform but not inside "
        "its CDS; 1: no isoform contains the whole feature in one piece; 1: only isoforms of the other strand have "
        "exons there; 2: outside every exon; 1: protein feature on a transcript of an annotation that has no "
        "CDS; 2: positions outside the transcript of the annotation, or outside its protein; 2: positions "
        f"outside the isoform, or outside its protein). They are listed in {result.args[-1]}"]
    assert "INFO:root:1 features were written, as 2 transcript lines and 0 protein lines." in result.stderr


def test_unknown_column_1_stops_the_run(run_layer):
    """A column 1 that is not a chromosome, a transcript of the annotation or an isoform stops the run and names the lines."""
    result, transcript, protein, left_out = run_layer(
        "22\tmy_exp\tsite\t1100\t1100\t.\t+\t.\tID=fine\n"
        "chr22\tmy_exp\tsite\t1100\t1100\t.\t+\t.\tID=other_naming\n"
        "# a comment\n"
        "PB.99.1\tmy_exp\tsite\t5\t5\t.\t.\t.\tID=not_in_the_run\n")
    assert result.returncode != 0
    assert (f"ERROR:root:2 lines of {result.args[3]} cannot be used. Correct them and run IsoAnnot again:\n"
            "- 2 lines have a column 1 that is not a chromosome of the genome, a transcript of the custom annotation, "
            "a transcript of the Ensembl or RefSeq annotation of the run or an isoform of the run (lines 2, 4)") in result.stderr
    assert (transcript, protein, left_out) == (None, None, None)


@pytest.mark.parametrize("line, message", [
    ("22\tmy_exp\tsite\t1100\t1100\t.\t+\t.\tID=m6A 17", "have an ID with spaces, which tappAS does not accept"),
    ("22\tmy_exp\tsite\t1100\t1100\t.\t+\t.\tName=m6A", "have no ID in the attributes"),
    ("22\tmy_exp\tsite\t1100\t1100\t.\t+\t.\tID=v1; PosType=G", "have a PosType that is not T (transcript) or P (protein)"),
    ("22\tmy_exp\tsite\t1200\t1100\t.\t+\t.\tID=x", "have a start or an end that is not a whole number, or a start after the end"),
    ("22\tmy_exp\tsite\t1100\t.\t.\t+\t.\tID=x", "have a start or an end that is not a whole number, or a start after the end"),
    ("22 my_exp site 1100 1100 . + . ID=x", "do not have 9 columns separated by tabs"),
    ("22\ttappAS\tprotein\t1100\t1100\t.\t+\t.\tID=x", "have tappAS as source, which is kept for the lines IsoAnnot writes"),
])
def test_lines_that_cannot_be_used_stop_the_run(run_layer, line, message):
    """tappAS rejects an ID with spaces, so such a file stops the run, as every line that cannot be read does."""
    result, transcript, _, _ = run_layer("22\tmy_exp\tsite\t1100\t1100\t.\t+\t.\tID=fine\n" + line + "\n")
    assert result.returncode != 0
    assert f"- 1 lines {message} (lines 2)" in result.stderr
    assert transcript is None


def test_all_problems_in_one_message(run_layer):
    """Every problem of the file is reported at once, with at most 10 line numbers each."""
    result, _, _, _ = run_layer("22\tmy_exp\tsite\t1100\t1100\t.\t+\t.\tID=a b\n" * 12 +
                                "nowhere\tmy_exp\tsite\t1100\t1100\t.\t+\t.\tID=a\n")
    assert result.returncode != 0
    assert "ERROR:root:13 lines of " in result.stderr
    assert ("- 12 lines have an ID with spaces, which tappAS does not accept "
            "(lines 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, ...)\n- 1 lines have a column 1 that is not") in result.stderr


@pytest.mark.parametrize("text", ["", "##gff-version 3\n# nothing yet\n\n"])
def test_empty_file(run_layer, text):
    """A file without features gives empty layers, which t2goAnnotationFile.py skips."""
    result, transcript, protein, left_out = run_layer(text)
    assert result.returncode == 0, result.stderr
    assert (transcript, protein) == ([], [])
    assert left_out == ["line\tID\tcolumn_1\tstart\tend\tPosType\treason"]
    assert "INFO:root:0 features read" in result.stderr


def test_repeated_feature_is_written_once(run_layer):
    result, transcript, _, _ = run_layer("22\tmy_exp\tsite\t2100\t2100\t.\t+\t.\tID=a\n" * 2)
    assert result.returncode == 0, result.stderr
    assert transcript == ["PB.12.1\tmy_exp\tsite\t302\t302\t.\t.\t.\tID=a; PosType=T"]


def test_chromosome_names_of_the_table(run_layer, tmp_path):
    """
    With the chr2acc table, the isoforms of a RefSeq GTF (NC_000022.11) and features with RefSeq or UCSC
    names are all taken to the names of the genome.
    """
    chr_ref = tmp_path / "chr2acc"
    chr_ref.write_text("#Chromosome\tAccession.version\n22\tNC_000022.11\n")
    result, transcript, _, _ = run_layer(
        "22\tmy_exp\tsite\t2100\t2100\t.\t+\t.\tID=ensembl\n"
        "NC_000022.11\tmy_exp\tsite\t2100\t2100\t.\t+\t.\tID=refseq\n"
        "chr22\tmy_exp\tsite\t2100\t2100\t.\t+\t.\tID=ucsc\n",
        "--chr_ref", chr_ref, chromosome_names={"22": "NC_000022.11"})
    assert result.returncode == 0, result.stderr
    assert transcript == [f"PB.12.1\tmy_exp\tsite\t302\t302\t.\t.\t.\tID={name}; PosType=T"
                          for name in ("ensembl", "refseq", "ucsc")]


def test_chromosome_without_isoforms(run_layer, tmp_path):
    """
    A chromosome of the genome with no isoform is still a chromosome: its features are left out, not an
    error. Without the genome FASTA only the chromosomes of the isoforms are known.
    """
    genome = tmp_path / "genome.fa"
    genome.write_text(">22 dna:chromosome\nACGT\n>MT dna:chromosome\nACGT\n")
    feature = "MT\tmy_exp\tsite\t100\t100\t.\t+\t.\tID=mt\n"
    result, transcript, _, left_out = run_layer(feature, "--genome_fasta", genome)
    assert result.returncode == 0, result.stderr
    assert transcript == []
    assert left_out[1:] == ["1\tmt\tMT\t100\t100\tT\toutside every exon"]

    result, _, _, _ = run_layer(feature)
    assert result.returncode != 0
    assert "- 1 lines have a column 1 that is not a chromosome of the genome" in result.stderr


def test_isoform_line_is_copied(run_layer):
    """A line on an isoform of the run keeps its columns; only the attributes are written in the order of the layers."""
    result, transcript, protein, _ = run_layer(
        "PB.12.1\tmy_uORF_tool\tuORF\t10\t40\t0.9\t+\t.\tName=upstream ORF;ID=uORF_1;Note=dropped\n"
        "PB.12.2\tmy_predictor\tdomain\t190\t200\t.\t.\t.\tID=dom; PosType=P\n")
    assert result.returncode == 0, result.stderr
    assert transcript == ["PB.12.1\tmy_uORF_tool\tuORF\t10\t40\t0.9\t+\t.\tID=uORF_1; Name=upstream ORF; PosType=T"]
    assert protein == ["PB.12.2\tmy_predictor\tdomain\t190\t200\t.\t.\t.\tID=dom; PosType=P"]


def test_ensembl_gff3_gene_models_are_not_features(run_layer):
    """
    The gene models of an Ensembl GFF3: lnc_RNA, ncRNA_gene and pseudogenic_transcript lines are not read
    as features, the chromosome line is not read, and a feature can name its transcript with or without
    the transcript: prefix.
    """
    result, transcript, protein, left_out = run_layer(
        "22\tGRCh38\tchromosome\t1\t50818468\t.\t.\t.\tID=chromosome:22\n"
        "22\thavana\tncRNA_gene\t1000\t3500\t.\t+\t.\tID=gene:ENSG01;Name=LNC1\n"
        "22\thavana\tlnc_RNA\t1000\t3500\t.\t+\t.\tID=transcript:ENST01;Parent=gene:ENSG01\n"
        "22\thavana\texon\t1000\t1200\t.\t+\t.\tParent=transcript:ENST01\n"
        "22\thavana\texon\t3000\t3500\t.\t+\t.\tParent=transcript:ENST01\n"
        "22\thavana\tpseudogene\t5000\t6199\t.\t-\t.\tID=gene:ENSG02\n"
        "22\thavana\tpseudogenic_transcript\t5000\t6199\t.\t-\t.\tID=transcript:ENST02;Parent=gene:ENSG02\n"
        "22\thavana\texon\t5000\t6199\t.\t-\t.\tParent=transcript:ENST02\n"
        "transcript:ENST01\tmy_exp\tsite\t210\t210\t.\t.\t.\tID=with_prefix\n"
        "ENST01\tmy_exp\tsite\t211\t211\t.\t.\t.\tID=without_prefix\n")
    assert result.returncode == 0, result.stderr
    assert transcript == ["PB.12.1\tmy_exp\tsite\t510\t510\t.\t.\t.\tID=with_prefix; PosType=T",
                          "PB.12.1\tmy_exp\tsite\t511\t511\t.\t.\t.\tID=without_prefix; PosType=T",
                          "PB.12.2\tmy_exp\tsite\t210\t210\t.\t.\t.\tID=with_prefix; PosType=T",
                          "PB.12.2\tmy_exp\tsite\t211\t211\t.\t.\t.\tID=without_prefix; PosType=T"]
    assert ("2 features read from" in result.stderr and "7 gene model lines are not features. 1 lines that describe a "
            "chromosome or a region were not read." in result.stderr)


def test_transcript_with_cds_but_no_exon_lines(run_layer):
    """A transcript of the custom annotation given only by its CDS lines can carry features."""
    result, transcript, protein, left_out = run_layer(
        "".join(line + "\n" for line in GENE_MODELS_GFF3.splitlines() if "\texon\t" not in line) +
        "MYGENE1.t1\tmy_predictor\tbinding_domain\t160\t180\t.\t.\t.\tID=dom_3; PosType=P\n")
    assert result.returncode == 0, result.stderr
    assert protein == ["PB.12.1\tmy_predictor\tbinding_domain\t160\t180\t.\t.\t.\tID=dom_3; PosType=P",
                       "PB.12.2\tmy_predictor\tbinding_domain\t60\t80\t.\t.\t.\tID=dom_3; PosType=P"]


def test_protein_feature_of_the_annotation_needs_the_same_frame(run_layer):
    """
    Residues of a transcript of the custom annotation are only written on the isoforms that read those
    bases in the same frame. FRAME.1 has the exons of PB.12.1 and a CDS that starts one base later.
    A codon given on the genome has no frame of its own and goes to both.
    """
    isoforms = {"PB.12.1": ISOFORMS["PB.12.1"], "FRAME.1": ("22", "+", ISOFORMS["PB.12.1"][2], (51, 950))}
    result, transcript, protein, left_out = run_layer(GENE_MODELS_GFF3 + (
        "MYGENE1.t1\tmy_predictor\tbinding_domain\t160\t180\t.\t.\t.\tID=dom_3; PosType=P\n"
        "22\tmy_proteomics\tphosphosite\t3100\t3102\t.\t+\t.\tID=pS_4; PosType=P\n"), isoforms=isoforms)
    assert result.returncode == 0, result.stderr
    assert protein == ["FRAME.1\tmy_proteomics\tphosphosite\t184\t185\t.\t.\t.\tID=pS_4; PosType=P",
                       "PB.12.1\tmy_predictor\tbinding_domain\t160\t180\t.\t.\t.\tID=dom_3; PosType=P",
                       "PB.12.1\tmy_proteomics\tphosphosite\t185\t185\t.\t.\t.\tID=pS_4; PosType=P"]
    assert left_out == ["line\tID\tcolumn_1\tstart\tend\tPosType\treason"]

    result, transcript, protein, left_out = run_layer(GENE_MODELS_GFF3 + (
        "MYGENE1.t1\tmy_predictor\tbinding_domain\t160\t180\t.\t.\t.\tID=dom_3; PosType=P\n"), isoforms={"FRAME.1": isoforms["FRAME.1"]})
    assert result.returncode == 0, result.stderr
    assert protein == []
    assert left_out[1:] == ["15\tdom_3\tMYGENE1.t1\t160\t180\tP\tprotein feature of a transcript of an annotation "
                            "that the isoforms read in another frame"]


def test_stop_codon_is_not_an_amino_acid(run_layer):
    """
    SQANTI3 ends the CDS of an ORF with its stop codon (CDS_type complete). PB.12.1 has 300 amino acids
    and its stop codon is at 3448-3450: a protein feature there is left out, instead of being written
    as amino acid 301.
    """
    isoforms = {"PB.12.1": ("22", "+", ISOFORMS["PB.12.1"][2], (50, 952))}
    result, transcript, protein, left_out = run_layer(
        "22\tmy_proteomics\tsite\t3445\t3447\t.\t+\t.\tID=last_residue; PosType=P\n"
        "22\tmy_proteomics\tsite\t3448\t3450\t.\t+\t.\tID=stop_codon; PosType=P\n"
        "PB.12.1\tmy_predictor\tsite\t300\t300\t.\t.\t.\tID=residue_300; PosType=P\n"
        "PB.12.1\tmy_predictor\tsite\t301\t301\t.\t.\t.\tID=residue_301; PosType=P\n", isoforms=isoforms, cds_type="complete")
    assert result.returncode == 0, result.stderr
    assert protein == ["PB.12.1\tmy_predictor\tsite\t300\t300\t.\t.\t.\tID=residue_300; PosType=P",
                       "PB.12.1\tmy_proteomics\tsite\t300\t300\t.\t.\t.\tID=last_residue; PosType=P"]
    assert [line.split("\t")[1] for line in left_out[1:]] == ["stop_codon", "residue_301"]


@pytest.mark.parametrize("feature_type, expected", [
    ("gene", True), ("mRNA", True), ("transcript", True), ("exon", True), ("CDS", True),
    ("five_prime_UTR", True), ("three_prime_UTR", True), ("UTR", True), ("start_codon", True),
    ("m6A_site", False), ("uORF", False), ("binding_domain", False), ("protein", False)])
def test_is_gene_model_line(feature_type, expected):
    assert is_gene_model_line(feature_type) == expected


class TestProjection:
    """Test suite for transcript_span, protein_span and genome_blocks."""

    plus = make_structure("22", "+", [(1000, 1200), (2000, 2299), (3000, 3500)], cds=(50, 949))
    minus = make_structure("22", "-", [(5000, 5099), (6000, 6199)], cds=(21, 290))

    @pytest.mark.parametrize("blocks, expected", [
        ([(1000, 1000)], (1, 1)), ([(1200, 1200)], (201, 201)), ([(2000, 2000)], (202, 202)),
        ([(3500, 3500)], (1002, 1002)), ([(2205, 2299), (3000, 3087)], (407, 589)),
        # In an intron, over an exon end, and two blocks with an exon between them
        ([(1500, 1500)], None), ([(1195, 1205)], None), ([(1190, 1200), (3000, 3010)], None),
        ([(999, 1000)], None)])
    def test_transcript_span_plus(self, blocks, expected):
        assert transcript_span(self.plus, blocks) == expected

    @pytest.mark.parametrize("blocks, expected", [
        ([(6199, 6199)], (1, 1)), ([(6000, 6000)], (200, 200)), ([(5099, 5099)], (201, 201)),
        ([(5000, 5000)], (300, 300)), ([(5090, 5099), (6000, 6010)], (190, 210))])
    def test_transcript_span_minus(self, blocks, expected):
        assert transcript_span(self.minus, blocks) == expected

    @pytest.mark.parametrize("span, expected", [
        ((50, 52), (1, 1)), ((52, 53), (1, 2)), ((602, 604), (185, 185)), ((947, 949), (300, 300)),
        ((49, 52), None), ((948, 950), None)])
    def test_protein_span(self, span, expected):
        assert protein_span(self.plus, span) == expected

    def test_protein_span_without_cds(self):
        assert protein_span(make_structure("22", "+", [(1, 100)]), (10, 12)) is None

    @pytest.mark.parametrize("transcript, first, last, expected", [
        ("plus", 527, 589, [(3025, 3087)]), ("plus", 407, 589, [(2205, 2299), (3000, 3087)]),
        ("plus", 1, 1002, [(1000, 1200), (2000, 2299), (3000, 3500)]), ("plus", 1000, 1003, None),
        ("minus", 190, 210, [(5090, 5099), (6000, 6010)]), ("minus", 1, 1, [(6199, 6199)]), ("minus", 0, 5, None)])
    def test_genome_blocks(self, transcript, first, last, expected):
        assert genome_blocks(getattr(self, transcript), first, last) == expected
