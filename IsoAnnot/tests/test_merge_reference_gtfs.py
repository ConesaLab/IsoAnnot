import re


def test_merge_keeps_the_lines_of_both_annotations(run_script, synthetic_dir, tmp_path):
    """The reference of SQANTI3 with a custom annotation on top of a database: the lines of both, comments left out."""
    custom = tmp_path / "custom.gtf"
    custom.write_text('1\tmy_annotation\texon\t17000\t17500\t.\t+\t.\tgene_id "MYGENE1"; transcript_id "MYGENE1.t1";\n')
    merged = tmp_path / "reference.gtf"
    result = run_script("merge_reference_gtfs.py", "--gtfs", synthetic_dir / "ensembl.gtf", custom, "--output", merged)
    assert result.returncode == 0, result.stderr
    ensembl = [line for line in open(synthetic_dir / "ensembl.gtf") if not line.startswith("#")]
    assert merged.read_text() == "".join(ensembl) + custom.read_text()
    assert f"6 transcripts from {synthetic_dir / 'ensembl.gtf'}" in result.stderr
    assert f"1 transcripts from {custom}" in result.stderr


def test_merge_stops_on_a_transcript_id_of_both_annotations(run_script, synthetic_dir, tmp_path):
    custom = tmp_path / "custom.gtf"
    custom.write_text('1\tmy_annotation\texon\t17000\t17500\t.\t+\t.\tgene_id "MYGENE1"; transcript_id "ENST00000000003";\n'
                      '1\tmy_annotation\texon\t18000\t18500\t.\t+\t.\tgene_id "MYGENE2"; transcript_id "MYGENE2.t1";\n')
    merged = tmp_path / "reference.gtf"
    result = run_script("merge_reference_gtfs.py", "--gtfs", synthetic_dir / "ensembl.gtf", custom, "--output", merged)
    assert result.returncode != 0
    assert "1 transcript IDs are in more than one of the reference annotations" in result.stderr
    assert "for example ENST00000000003." in result.stderr
    assert not merged.exists() and not (tmp_path / "reference.gtf.tmp").exists()


def test_merge_writes_the_chromosome_names_of_the_genome(run_script, synthetic_dir, tmp_path):
    """A RefSeq GTF as the reference: its NCBI chromosome names become the ones of the genome."""
    merged = tmp_path / "reference.gtf"
    result = run_script("merge_reference_gtfs.py", "--gtfs", synthetic_dir / "refseq.gtf", "--chr_ref",
                        synthetic_dir / "chr2acc", "--output", merged)
    assert result.returncode == 0, result.stderr
    refseq = [line for line in open(synthetic_dir / "refseq.gtf") if not line.startswith("#")]
    assert {line.split("\t")[0] for line in refseq} == {"NC_000001.11"}
    assert merged.read_text() == "".join(re.sub(r"^NC_000001\.11\t", "1\t", line) for line in refseq)
