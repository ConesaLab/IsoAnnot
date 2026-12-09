import os
import re
import sys

import pytest

main_path = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "scripts"))
sys.path.insert(0, main_path)

from IsoAnnot import has_feature_lines, is_gene_model_line, read_gene_model_parents
from custom_gene_models import merge_blocks, read_transcripts, translate_cds


def read_fasta(path):
    sequences, name = {}, None
    for line in open(path):
        if line.startswith(">"):
            name = line[1:].split()[0]
            sequences[name] = ""
        else:
            sequences[name] += line.strip()
    return sequences


def ensembl_gff3(gtf_file, stop_in_cds=True):
    """
    The synthetic Ensembl GTF written the way Ensembl writes its GFF3: ID=gene:..., ID=transcript:...,
    Parent, and its own names for the kinds of genes and transcripts. In a GFF3 the CDS includes the
    stop codon.
    """
    lines, stops = ["##gff-version 3\n", "1\tSYNTH1\tchromosome\t1\t20000\t.\t.\t.\tID=chromosome:1\n"], {}
    gtf = [line.rstrip("\n").split("\t") for line in open(gtf_file) if not line.startswith("#")]
    for fields in gtf:
        if fields[2] == "stop_codon":
            stops[re.search(r'transcript_id "([^"]+)"', fields[8]).group(1)] = (int(fields[3]), int(fields[4]))
    for fields in gtf:
        gene_id = re.search(r'gene_id "([^"]+)"', fields[8]).group(1)
        transcript = re.search(r'transcript_id "([^"]+)"', fields[8])
        coding = 'gene_biotype "protein_coding"' in fields[8]
        if fields[2] == "gene":
            fields[2] = "gene" if coding else "ncRNA_gene"
            fields[8] = f"ID=gene:{gene_id};Name={re.search(r'gene_name .([^;]+).;', fields[8]).group(1)};biotype=x"
        elif fields[2] == "transcript":
            fields[2] = "mRNA" if coding else "lnc_RNA"
            fields[8] = f"ID=transcript:{transcript.group(1)};Parent=gene:{gene_id}"
        elif fields[2] in ("exon", "CDS", "five_prime_utr", "three_prime_utr"):
            if fields[2] == "CDS":
                protein_id = re.search(r'protein_id "([^"]+)"', fields[8]).group(1)
                stop = stops.get(transcript.group(1))
                if stop_in_cds and stop and int(fields[4]) + 1 == stop[0]:
                    fields[4] = str(stop[1])
                elif stop_in_cds and stop and int(fields[3]) - 1 == stop[1]:
                    fields[3] = str(stop[0])
                fields[8] = f"ID=CDS:{protein_id};Parent=transcript:{transcript.group(1)};protein_id={protein_id}"
            else:
                fields[8] = f"Parent=transcript:{transcript.group(1)}"
            fields[2] = {"five_prime_utr": "five_prime_UTR", "three_prime_utr": "three_prime_UTR"}.get(fields[2], fields[2])
        else:
            continue
        lines.append("\t".join(fields) + "\n")
    return "".join(lines)


@pytest.fixture
def run_gene_models(run_script, tmp_path):
    def _run(annotation, genome, *extra):
        gtf, proteins = tmp_path / "custom_gene_models.gtf", tmp_path / "custom_proteins.faa"
        annotations = [annotation] if isinstance(annotation, (str, os.PathLike)) else annotation
        result = run_script("custom_gene_models.py", "--custom_annotation", *annotations, "--genome_fasta", genome,
                            "--output_gtf", gtf, "--output_proteins", proteins, *extra)
        return result, gtf, proteins
    return _run


def gtf_lines(path, feature):
    """(chromosome, start, end, strand, transcript) of the lines of a feature type."""
    return sorted((fields[0], int(fields[3]), int(fields[4]), fields[6], re.search(r'transcript_id "([^"]+)"', fields[8]).group(1))
                  for fields in (line.rstrip("\n").split("\t") for line in open(path) if not line.startswith("#"))
                  if fields[2] == feature)


def test_gene_models_of_a_gtf(run_gene_models, synthetic_dir):
    """
    The Ensembl GTF of the synthetic dataset as a custom annotation: the GTF written has its exon and CDS
    lines, and the proteins translated from the genome are the Ensembl ones.
    """
    result, gtf, proteins = run_gene_models(synthetic_dir / "ensembl.gtf", synthetic_dir / "genome.fa")
    assert result.returncode == 0, result.stderr
    for feature in ("exon", "CDS"):
        assert gtf_lines(gtf, feature) == gtf_lines(synthetic_dir / "ensembl.gtf", feature)
    assert {fields[2] for fields in (line.split("\t") for line in open(gtf))} == {"exon", "CDS"}
    ensembl = {protein_id.split(".")[0]: seq for protein_id, seq in read_fasta(synthetic_dir / "ensembl_pep.fa").items()}
    assert read_fasta(proteins) == ensembl
    first_cds = next(line for line in open(gtf) if "\tCDS\t" in line)
    assert first_cds.rstrip("\n").split("\t")[8] == ('gene_id "ENSG00000000001"; transcript_id "ENST00000000001"; '
                                                     'gene_name "SYNA"; protein_id "ENSP00000000001";')
    assert "6 transcripts of 4 genes written" in result.stderr
    assert "5 proteins" in result.stderr


@pytest.mark.parametrize("stop_in_cds", [True, False])
def test_gene_models_of_an_ensembl_gff3(run_gene_models, synthetic_dir, tmp_path, stop_in_cds):
    """
    An Ensembl-style GFF3 gives the same gene models and proteins as the GTF: the IDs lose their
    transcript: and gene: prefixes, lnc_RNA and ncRNA_gene lines are gene models, and a CDS with the stop
    codon gives the same protein.
    """
    gff3 = tmp_path / "ensembl.gff3"
    gff3.write_text(ensembl_gff3(synthetic_dir / "ensembl.gtf", stop_in_cds))
    result, gtf, proteins = run_gene_models(gff3, synthetic_dir / "genome.fa")
    assert result.returncode == 0, result.stderr
    assert gtf_lines(gtf, "exon") == gtf_lines(synthetic_dir / "ensembl.gtf", "exon")
    ensembl = {protein_id.split(".")[0]: seq for protein_id, seq in read_fasta(synthetic_dir / "ensembl_pep.fa").items()}
    assert read_fasta(proteins) == ensembl
    attributes = {line.rstrip("\n").split("\t")[8] for line in open(gtf) if "\texon\t" in line}
    assert 'gene_id "ENSG00000000001"; transcript_id "ENST00000000001"; gene_name "SYNA";' in attributes
    assert not any("transcript:" in attribute or "gene:" in attribute for attribute in attributes)


def test_transcript_with_cds_but_no_exons(run_gene_models, synthetic_dir, tmp_path):
    """A transcript given only by its CDS and UTR lines gets its exons from them: blocks that touch are one exon."""
    lines = [line for line in ensembl_gff3(synthetic_dir / "ensembl.gtf").splitlines(keepends=True) if "\texon\t" not in line]
    gff3 = tmp_path / "no_exons.gff3"
    gff3.write_text("".join(lines))
    result, gtf, proteins = run_gene_models(gff3, synthetic_dir / "genome.fa")
    assert result.returncode == 0, result.stderr
    coding = {transcript for *_, transcript in gtf_lines(gtf, "CDS")}
    assert len(coding) == 5
    expected = [exon for exon in gtf_lines(synthetic_dir / "ensembl.gtf", "exon") if exon[4] in coding]
    assert gtf_lines(gtf, "exon") == expected
    assert "5 transcripts have no exon lines: their exons are their CDS and UTR lines" in result.stderr


def test_chromosome_names_of_the_table(run_gene_models, synthetic_dir, tmp_path):
    """An annotation with chr1 or the NCBI name is written with the name of the genome, through the chromosome table."""
    for name in ("chr1", "NC_000001.11"):
        annotation = tmp_path / "renamed.gtf"
        annotation.write_text("".join(re.sub(r"^1\t", f"{name}\t", line) for line in open(synthetic_dir / "ensembl.gtf")))
        result, gtf, proteins = run_gene_models(annotation, synthetic_dir / "genome.fa", "--chr_ref", synthetic_dir / "chr2acc")
        assert result.returncode == 0, result.stderr
        assert gtf_lines(gtf, "exon") == gtf_lines(synthetic_dir / "ensembl.gtf", "exon")
        assert len(read_fasta(proteins)) == 5


def test_chromosomes_that_are_not_in_the_genome_stop_the_run(run_gene_models, synthetic_dir, tmp_path):
    annotation = tmp_path / "other_names.gtf"
    annotation.write_text("".join(re.sub(r"^1\t", "chrI\t", line) for line in open(synthetic_dir / "ensembl.gtf")))
    result, gtf, proteins = run_gene_models(annotation, synthetic_dir / "genome.fa")
    assert result.returncode != 0
    assert "6 of the 6 transcripts" in result.stderr
    assert "are on chromosomes that are not in the genome" in result.stderr
    assert "(chrI)" in result.stderr
    assert not gtf.exists() and not proteins.exists()


def test_file_with_features_only(run_gene_models, synthetic_dir, tmp_path):
    """A custom annotation with features only gives empty files. A run with no database stops instead."""
    features = tmp_path / "features.gff3"
    features.write_text("1\tmy_exp\tm6A_site\t1100\t1100\t.\t+\t.\tID=m6A_1\n")
    result, gtf, proteins = run_gene_models(features, synthetic_dir / "genome.fa")
    assert result.returncode == 0, result.stderr
    assert gtf.read_text() == "" and proteins.read_text() == ""
    result, gtf, proteins = run_gene_models(features, synthetic_dir / "genome.fa", "--require_gene_models")
    assert result.returncode != 0
    assert "has no gene models" in result.stderr


def split_by_gene(gtf_file, tmp_path):
    """The synthetic Ensembl GTF in two files: the first gene, and the others."""
    lines = [line for line in open(gtf_file) if not line.startswith("#")]
    first, others = tmp_path / "first_gene.gtf", tmp_path / "other_genes.gtf"
    first.write_text("".join(line for line in lines if 'gene_id "ENSG00000000001"' in line))
    others.write_text("".join(line for line in lines if 'gene_id "ENSG00000000001"' not in line))
    return first, others


def test_several_files_give_the_gene_models_of_one(run_gene_models, synthetic_dir, tmp_path):
    """The annotation in two files, one of them an Ensembl-style GFF3, gives the GTF and the proteins of the whole file."""
    first, others = split_by_gene(synthetic_dir / "ensembl.gtf", tmp_path)
    others_gff3 = tmp_path / "other_genes.gff3"
    others_gff3.write_text(ensembl_gff3(others))
    result, gtf, proteins = run_gene_models([first, others_gff3], synthetic_dir / "genome.fa")
    assert result.returncode == 0, result.stderr
    assert gtf_lines(gtf, "exon") == gtf_lines(synthetic_dir / "ensembl.gtf", "exon")
    ensembl = {protein_id.split(".")[0]: seq for protein_id, seq in read_fasta(synthetic_dir / "ensembl_pep.fa").items()}
    assert read_fasta(proteins) == ensembl
    assert "6 transcripts of 4 genes written" in result.stderr


def test_transcript_in_two_files_stops_the_run(run_gene_models, synthetic_dir, tmp_path):
    """A transcript with lines in two files would get the exons of both, so the run stops and names it."""
    first, others = split_by_gene(synthetic_dir / "ensembl.gtf", tmp_path)
    whole_gff3 = tmp_path / "whole.gff3"
    whole_gff3.write_text(ensembl_gff3(synthetic_dir / "ensembl.gtf"))
    result, gtf, proteins = run_gene_models([first, whole_gff3], synthetic_dir / "genome.fa")
    assert result.returncode != 0
    first_gene = sorted({transcript for *_, transcript in gtf_lines(first, "exon")})
    assert (f"ERROR:root:{len(first_gene)} transcript IDs are in more than one file of the custom annotation, for example "
            f"{', '.join(first_gene)} (in {first} and {whole_gff3}). A transcript has to be in one file only: remove it "
            f"from the other files, or rename it when they are different transcripts.") in result.stderr
    assert not gtf.exists() and not proteins.exists()


def test_merge_blocks():
    assert merge_blocks([(301, 400), (100, 200), (201, 300), (500, 600)]) == [(100, 400), (500, 600)]


def cds_model(cds, exons, strand="+", start_codon=False):
    return {"strand": strand, "cds": cds, "exons": exons, "start_codon": start_codon}


def test_translate_cds_phase_and_stop():
    """
    A CDS that starts inside a codon is translated from its first whole codon, and the incomplete one is
    written as X, as Ensembl and UniProt do. A stop codon inside gives no protein.
    """
    genome = "ATGGCCAAATAGTT"
    assert translate_cds(cds_model([(1, 12, "0")], [(1, 14)]), genome) == "MAK"
    assert translate_cds(cds_model([(2, 9, "2")], [(2, 14)]), genome) == "XAK"
    assert translate_cds(cds_model([(3, 9, "1")], [(3, 14)]), genome) == "XAK"
    assert translate_cds(cds_model([(1, 12, "0")], [(1, 12)]), "ATGTAGGCCAAA") is None
    # Minus strand: reverse complement of CTATTTGGCCAT
    assert translate_cds(cds_model([(1, 12, "0")], [(1, 12)], strand="-"), "CTATTTGGCCAT") == "MAK"


@pytest.mark.parametrize("strand, genome", [("+", "CCCTGGCCAAATAGTT"), ("-", "AACTATTTGGCCAGGG")])
def test_translate_cds_start_codon_other_than_atg(strand, genome):
    """
    A CDS that starts with CTG is published with M when the start is complete: the transcript has a 5' UTR
    or a start_codon line. A CDS that begins with its transcript can be incomplete, so it keeps its L.
    """
    cds = [(3, 14, "0")]
    assert translate_cds(cds_model(cds, [(1, 16)], strand), genome) == "MAK"
    no_utr = [(3, 16)] if strand == "+" else [(1, 14)]
    assert translate_cds(cds_model(cds, no_utr, strand), genome) == "LAK"
    assert translate_cds(cds_model(cds, no_utr, strand, start_codon=True), genome) == "MAK"
    # The 3' UTR says nothing about the start
    assert translate_cds(cds_model(cds, [(3, 14)], strand), genome) == "LAK"


def test_proteins_with_other_starts_than_atg(run_gene_models, tmp_path):
    """The first residue of the proteins of a GTF: M with a 5' UTR or a start_codon line, L without them, X for a phase."""
    genome = tmp_path / "genome.fa"
    genome.write_text(">1\nCCCTGGCCAAATAGTT\n")
    gtf = tmp_path / "annotation.gtf"
    lines = []
    for transcript, exon_start, cds_start, phase in [("T1", 1, 3, "0"), ("T2", 3, 3, "0"), ("T3", 3, 3, "0"), ("T4", 4, 4, "2")]:
        attributes = f'gene_id "G1"; transcript_id "{transcript}";'
        lines.append(f"1\tx\texon\t{exon_start}\t16\t.\t+\t.\t{attributes}\n")
        lines.append(f"1\tx\tCDS\t{cds_start}\t11\t.\t+\t{phase}\t{attributes}\n")
    lines.append('1\tx\tstart_codon\t3\t5\t.\t+\t0\tgene_id "G1"; transcript_id "T2";\n')
    gtf.write_text("".join(lines))
    result, output_gtf, proteins = run_gene_models(gtf, genome)
    assert result.returncode == 0, result.stderr
    assert read_fasta(proteins) == {"T1": "MAK", "T2": "MAK", "T3": "LAK", "T4": "XAK"}
    assert "4 transcripts of 1 genes written" in result.stderr
    assert {fields[2] for fields in (line.split("\t") for line in open(output_gtf))} == {"exon", "CDS"}


@pytest.mark.parametrize("feature_type, attributes, expected", [
    ("lnc_RNA", "ID=transcript:ENST1;Parent=gene:ENSG1", True),
    ("ncRNA_gene", "ID=gene:ENSG1", True),
    ("pseudogenic_transcript", "ID=transcript:ENST2;Parent=gene:ENSG2", True),
    # Not a known name, but exon lines point to it, and its gene
    ("guide_RNA", "ID=T9;Parent=G9", True),
    ("some_gene_kind", "ID=G9", True),
    # A GTF line of any type
    ("Selenocysteine", 'gene_id "G1"; transcript_id "T1";', True),
    ("m6A_site", "ID=m6A_1; PosType=T", False),
    ("binding_domain", "ID=dom_1; Parent=T9", False),
    ("chromosome", "ID=chromosome:1", False)])
def test_gene_model_lines_of_a_gff3(tmp_path, feature_type, attributes, expected):
    gff3 = tmp_path / "annotation.gff3"
    gff3.write_text("1\tx\tsome_gene_kind\t1\t100\t.\t+\t.\tID=G9\n"
                    "1\tx\tguide_RNA\t1\t100\t.\t+\t.\tID=T9;Parent=G9\n"
                    "1\tx\texon\t1\t100\t.\t+\t.\tParent=T9\n")
    parent_ids = read_gene_model_parents(str(gff3))
    assert parent_ids == {"T9", "G9"}
    assert is_gene_model_line(feature_type, attributes, parent_ids) == expected


def test_read_transcripts_of_a_gff3_without_gene_lines(tmp_path):
    """A transcript without a gene line is its own gene. A CDS without protein_id is named after its transcript."""
    gff3 = tmp_path / "annotation.gff3"
    gff3.write_text("1\tx\tmRNA\t1\t100\t.\t+\t.\tID=T1\n"
                    "1\tx\texon\t1\t100\t.\t+\t.\tParent=T1,T2\n"
                    "1\tx\tCDS\t10\t90\t.\t+\t0\tParent=T1\n")
    transcripts = read_transcripts(str(gff3))
    assert list(transcripts) == ["T1", "T2"]
    assert transcripts["T1"]["gene"] == "T1" and transcripts["T1"]["protein"] is None
    assert transcripts["T1"]["cds"] == [(10, 90, "0")]
    assert transcripts["T2"]["exons"] == [(1, 100)] and transcripts["T2"]["cds"] == []


@pytest.mark.parametrize("text, expected", [
    ("", False),
    ("##gff-version 3\n# nothing yet\n\n", False),
    ("1\tSYNTH1\tchromosome\t1\t20000\t.\t.\t.\tID=chromosome:1\n", False),
    ('1\tmy\texon\t100\t200\t.\t+\t.\tgene_id "G"; transcript_id "T";\n', False),
    ("1\tmy\tmy_kind_of_rna\t100\t200\t.\t+\t.\tID=T\n1\tmy\texon\t100\t200\t.\t+\t.\tParent=T\n", False),
    ("1\tmy\texon\t100\t200\t.\t+\t.\tParent=T\n1\tmy_exp\tm6A_site\t150\t150\t.\t+\t.\tID=m6A_1\n", True),
    # A line that cannot be read counts, so that the layer runs and reports it
    ("1 my_exp m6A_site 150 150 . + . ID=m6A_1\n", True),
    ("1\tmy_exp\tm6A_site\t150\t150\t.\t+\t.\tID=m6A_1\n##FASTA\n>1\nACGT\n", True),
    ("##FASTA\n1\tmy_exp\tm6A_site\t150\t150\t.\t+\t.\tID=m6A_1\n", False),
])
def test_has_feature_lines(tmp_path, text, expected):
    """The features layer is planned only when a line of the custom annotation is not part of a gene model."""
    annotation = tmp_path / "annotation.gff3"
    annotation.write_text(text)
    assert has_feature_lines(str(annotation)) == expected


def test_has_feature_lines_in_several_files(tmp_path, synthetic_dir):
    """One file with features is enough, and the parent of a line can be in another file."""
    transcript, exon, feature = tmp_path / "transcript.gff3", tmp_path / "exon.gff3", tmp_path / "feature.gff3"
    transcript.write_text("1\tmy\tmy_kind_of_rna\t100\t200\t.\t+\t.\tID=T\n")
    exon.write_text("1\tmy\texon\t100\t200\t.\t+\t.\tParent=T\n")
    feature.write_text("1\tmy_exp\tm6A_site\t150\t150\t.\t+\t.\tID=m6A_1\n")
    assert has_feature_lines([transcript, exon, synthetic_dir / "ensembl.gtf"]) is False
    assert has_feature_lines(str(transcript)) is True
    assert has_feature_lines([transcript, exon, feature]) is True
