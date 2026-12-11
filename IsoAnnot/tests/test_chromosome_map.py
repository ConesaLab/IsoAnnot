import os
import sys
import tempfile
import pytest

# Add scripts directory to path
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "scripts")))

from IsoAnnot import ChromosomeMap, read_chr_ref_acc, chr_attribute


@pytest.fixture
def sample_chr2acc_file():
    content = (
        "# Sample Chromosome to Accession Mapping Table\n"
        "1\tNC_000001.11\n"
        "2\tNC_000002.12\n"
        "X\tNC_000023.11\n"
        "scaffold_1.1\tNW_001.1\n"
        "scaffold_1.2\tNW_002.1\n"
    )
    with tempfile.NamedTemporaryFile("w+", delete=False, suffix=".tsv") as tf:
        tf.write(content)
        tf_path = tf.name
    yield tf_path
    if os.path.exists(tf_path):
        os.remove(tf_path)


def test_ensembl_target(sample_chr2acc_file):
    chr_map = ChromosomeMap(mapping_file=sample_chr2acc_file, target_db="ensembl")

    # Tier 1: RefSeq -> Ensembl
    assert chr_map.get("NC_000001.11") == "1"
    assert chr_map.get("NC_000002.12") == "2"
    assert chr_map.get("NC_000023.11") == "X"

    # Tier 2: Case & Prefix normalization (Chr1, chr1 -> 1)
    assert chr_map.get("chr1") == "1"
    assert chr_map.get("Chr1") == "1"
    assert chr_map.get("CHR1") == "1"

    # Tier 3: Version-stripped RefSeq accession lookup (NC_000001 -> 1)
    assert chr_map.get("NC_000001") == "1"


def test_refseq_target(sample_chr2acc_file):
    chr_map = ChromosomeMap(mapping_file=sample_chr2acc_file, target_db="refseq")

    # Tier 1: Ensembl -> RefSeq
    assert chr_map.get("1") == "NC_000001.11"
    assert chr_map.get("2") == "NC_000002.12"
    assert chr_map.get("X") == "NC_000023.11"

    # Tier 2: Normalized Ensembl name (chr1 -> NC_000001.11)
    assert chr_map.get("chr1") == "NC_000001.11"
    assert chr_map.get("Chr1") == "NC_000001.11"


def test_refseq_gtf_names_translate_to_the_ensembl_genome(sample_chr2acc_file):
    """API check for target_db="ensembl": the RefSeq chromosome bug was in the callers, see test_referenceSQANTI.py."""
    genome_names = ["1", "2", "X", "MT"]
    chr_map = read_chr_ref_acc(sample_chr2acc_file, target_db="ensembl", target_names=genome_names)
    assert [chr_map.get(c) for c in ["NC_000001.11", "NC_000002.12", "NC_000023.11"]] == ["1", "2", "X"]
    assert "NC_000001.11" in chr_map
    assert chr_map["NC_000001.11"] == "1"
    assert chr_map.unmapped_log == set()


def test_translation_missing_from_the_genome_is_unmapped(sample_chr2acc_file):
    """A name that maps but is not in the genome FASTA counts as unmapped, so the 50% abort can fire."""
    chr_map = read_chr_ref_acc(sample_chr2acc_file, target_db="ensembl", target_names=["chr1", "chr2"])
    assert chr_map.get("NC_000001.11") == "NC_000001.11"
    assert "NC_000001.11" not in chr_map
    assert chr_map.unmapped_log == {"NC_000001.11"}


def test_custom_scaffold_no_version_collision(sample_chr2acc_file):
    chr_map = ChromosomeMap(mapping_file=sample_chr2acc_file, target_db="ensembl")

    # Tier 1 exact match prevents collision between scaffold_1.1 and scaffold_1.2
    assert chr_map.get("NW_001.1") == "scaffold_1.1"
    assert chr_map.get("NW_002.1") == "scaffold_1.2"


def test_unmapped_contig_fallback_and_tracking(sample_chr2acc_file):
    chr_map = ChromosomeMap(mapping_file=sample_chr2acc_file, target_db="ensembl")

    # Unknown contig should return original string
    assert chr_map.get("unknown_contig_999") == "unknown_contig_999"
    assert "unknown_contig_999" in chr_map.unmapped_log
    assert chr_map.total_queries == 1


def test_len_bool_iter(sample_chr2acc_file):
    empty_map = ChromosomeMap()
    assert len(empty_map) == 0
    assert not bool(empty_map)

    chr_map = ChromosomeMap(mapping_file=sample_chr2acc_file, target_db="ensembl")
    assert len(chr_map) > 0
    assert bool(chr_map)
    assert set(chr_map) == chr_map.keys()


def test_getitem_raises_keyerror_for_unmapped_names(sample_chr2acc_file):
    """chr_map[name] raises KeyError like a dict instead of returning the name unchanged."""
    chr_map = ChromosomeMap(mapping_file=sample_chr2acc_file, target_db="ensembl")
    assert chr_map["NC_000002.12"] == "2"
    with pytest.raises(KeyError):
        chr_map["unknown_contig_999"]


def test_contains_is_counted(sample_chr2acc_file):
    """"in" checks count in the failure stats; the chr_map[name] that follows them does not count twice."""
    chr_map = ChromosomeMap(mapping_file=sample_chr2acc_file, target_db="ensembl")
    for name in ["NC_000001.11", "MT", "MT"]:
        if name in chr_map:
            chr_map[name]
    assert (chr_map.total_queries, chr_map.unmapped_queries, chr_map.unmapped_log) == (3, 2, {"MT"})


def test_check_unmapped_counts_lookups_not_names(sample_chr2acc_file):
    """Three lookups of one unmapped name out of four is 75%, not 1/4 distinct names: the abort fires."""
    chr_map = ChromosomeMap(mapping_file=sample_chr2acc_file, target_db="ensembl")
    for name in ["NC_000001.11", "MT", "MT", "MT"]:
        chr_map.get(name, name)
    with pytest.raises(RuntimeError, match=r"test.py: 3/4 chromosome lookups failed .*unmapped names: MT\)"):
        chr_map.check_unmapped("test.py")


def test_check_unmapped_accepts_a_few_unmapped_names(sample_chr2acc_file):
    """MT and scaffolds missing from chr2acc are normal: half or less of the lookups does not stop the run."""
    chr_map = ChromosomeMap(mapping_file=sample_chr2acc_file, target_db="ensembl")
    for name in ["NC_000001.11", "MT"]:
        chr_map.get(name, name)
    chr_map.check_unmapped("test.py")
    assert (chr_map.total_queries, chr_map.unmapped_queries) == (2, 1)



def test_add_target_names_translates_ucsc_names_to_the_genome(sample_chr2acc_file):
    """
    add_target_names also takes chr1, CHR1 and chrM to the names of the genome (1, MT), which the table of
    NCBI does not have for the mitochondrion. A sequence that the genome does not have stays unmapped.
    """
    chrom_map = read_chr_ref_acc(sample_chr2acc_file, target_db="ensembl", target_names={"1", "2", "MT", "KI270734.1"})
    assert "chrM" not in chrom_map
    chrom_map.add_target_names()
    assert [chrom_map[name] for name in ("chr1", "CHR1", "1", "NC_000001.11", "chrM", "chrMT", "M", "MT", "ki270734.1")] == [
        "1", "1", "1", "1", "MT", "MT", "MT", "MT", "KI270734.1"]
    for name in ("SIRV1", "chr22_KI270734v1_random", "chrUn_GL000195v1"):
        assert name not in chrom_map


def test_add_target_names_without_a_table_and_with_chr_names():
    """Without a mapping file, and with a genome that has the chr names: every name goes to the one of the genome."""
    chrom_map = read_chr_ref_acc(None, target_names={"chr1", "chrM"})
    chrom_map.add_target_names()
    assert [chrom_map[name] for name in ("1", "chr1", "MT", "M", "chrM")] == ["chr1", "chr1", "chrM", "chrM", "chrM"]
    assert "2" not in chrom_map


def test_target_names_alone_do_not_translate(sample_chr2acc_file):
    """The other callers do not ask for it, so their lookups are the ones of the table, as before."""
    chrom_map = read_chr_ref_acc(sample_chr2acc_file, target_db="ensembl", target_names={"1", "MT"})
    assert "MT" not in chrom_map and "chrM" not in chrom_map


def test_table_of_a_run_has_the_genome_name_first_and_any_number_of_other_names(tmp_path):
    """The table that chromosome_names.py writes: every name of a row is translated to the first one."""
    table = tmp_path / "chromosome_names.tsv"
    table.write_text("#genome\tother_names\nChr01\t1\tNC_000001.11\tgroupA\nmito\tMT\tNC_012920.1\tM\nscaffold_9\n")
    chrom_map = read_chr_ref_acc(str(table), target_db="ensembl")
    for name in ["Chr01", "1", "chr1", "NC_000001.11", "NC_000001", "groupA"]:
        assert chrom_map.get(name) == "Chr01"
    for name in ["mito", "MT", "chrM", "M", "NC_012920.1"]:
        assert chrom_map.get(name) == "mito"
    # A row with the name of the genome alone: its other ways of writing are known
    assert chrom_map.get("Scaffold_9") == "scaffold_9"
    assert chrom_map.unmapped_queries == 0
    assert chrom_map.get("SIRV1", "SIRV1") == "SIRV1" and chrom_map.unmapped_queries == 1


@pytest.mark.parametrize("chrom, expected", [("1", "chr1"), ("MT", "chrMT"), ("2L", "chr2L"), ("chr1", "chr1"), ("Chr01", "Chr01")])
def test_chr_attribute_does_not_repeat_chr(chrom, expected):
    assert chr_attribute(chrom) == expected


@pytest.mark.parametrize("chrom", ["NC_000022.11", "NT_033779.5", "NW_003315950.1", "GL000195.1", "KI270728.1", "CM000684.2",
                                   "JAHLSM010000012.1", "NC_000022"])
def test_chr_attribute_writes_an_accession_as_it_is(chrom):
    """An accession is the real name of the sequence, so it gets no chr in front."""
    assert chr_attribute(chrom) == chrom


@pytest.mark.parametrize("chrom", ["Chr22_mine", "scaffold_9", "SIRV1", "X", "LG12", "contig00012"])
def test_chr_attribute_names_that_are_not_accessions(chrom):
    assert chr_attribute(chrom) == ("chr" + chrom if not chrom.lower().startswith("chr") else chrom)
