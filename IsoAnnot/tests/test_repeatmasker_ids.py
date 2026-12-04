import os
import shutil
import subprocess
import sys

import pytest

main_path = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "scripts"))
sys.path.insert(0, main_path)

from repeatmasker_ids import shorten_fasta_ids, restore_out_ids

ISOANNOT_DIR = os.path.dirname(main_path)
# ISOANNOT_SNAKEMAKE, or snakemake on PATH
SNAKEMAKE = os.environ.get("ISOANNOT_SNAKEMAKE") or shutil.which("snakemake")

LONG_ID = "PB.1.1|chr1:1000-5000(+)|transcript/1234|full_length_coverage=10|length=4000"
SHORT_ID = "ENST00000000001.4"

# Stand-in for RepeatMasker: it stops on IDs longer than 50 characters, as the real one does, and writes
# one .out hit per sequence, with the 3 header lines and the column layout of a real .out file. It also
# prints the folder it runs in and its options, which end in the log of the rule. It leaves a temporary file
# and a cached library behind, as the real one does.
FAKE_REPEATMASKER = f"""#!{sys.executable}
import os, sys
fasta = sys.argv[1]
out_dir = sys.argv[sys.argv.index("-dir") + 1]
print("cwd: " + os.getcwd())
print("options: " + " ".join(sys.argv[2:]))
open(os.path.join(out_dir, "RM_batch.tmp"), "w").write("temporary")
cache_dir = sys.argv[sys.argv.index("-cache_dir") + 1]
os.makedirs(cache_dir, exist_ok=True)
open(os.path.join(cache_dir, "homo_sapiens.lib"), "a").write("changed\\n")
os.makedirs(os.path.join(cache_dir, "CONS-Dfam_4.0", "general"), exist_ok=True)
open(os.path.join(cache_dir, "CONS-Dfam_4.0", "general", "new.lib"), "w").write("library\\n")
ids = [line[1:].split()[0] for line in open(fasta) if line.startswith(">")]
if any(len(i) > 50 for i in ids):
    sys.exit("FastaDB::_cleanIDs: Fasta file contains a sequence identifier which is too long ( max id length = 50 )")
with open(os.path.join(out_dir, os.path.basename(fasta) + ".out"), "w") as out:
    out.write("   SW   perc perc perc  query      position in query    matching  repeat        position in repeat\\n")
    out.write("score   div. del. ins.  sequence   begin  end  (left)   repeat    class/family  begin  end (left)  ID\\n")
    out.write("\\n")
    for n, i in enumerate(ids, 1):
        out.write(f"  239   29.4  1.9  1.0  {{i}}  11  160  (840) +  AluY  SINE/Alu  1  148  (163)  {{n}}\\n")
"""

OUT_HEADER = ("   SW   perc perc perc  query      position in query    matching  repeat        position in repeat\n"
              "score   div. del. ins.  sequence   begin  end  (left)   repeat    class/family  begin  end (left)  ID\n"
              "\n")


def fake_out_line(seq_id, n):
    return f"  239   29.4  1.9  1.0  {seq_id}  11  160  (840) +  AluY  SINE/Alu  1  148  (163)  {n}\n"


def test_round_trip(tmp_path):
    """IDs over 50 characters are hashed for RepeatMasker and restored in its .out file."""
    id_50 = "X" * 50
    fasta = tmp_path / "cdna.fa"
    fasta.write_text(f">{SHORT_ID} cdna\nACGT\n>{LONG_ID} extra words\nGGCC\nTTAA\n>{id_50}\nCCCC\n")
    hashed, mapping = tmp_path / "tmp_hashed.fasta", tmp_path / "id_mapping.tsv"

    assert shorten_fasta_ids(str(fasta), str(hashed), str(mapping)) == 1
    short_id = "dced6ef2571fd5ad37a77374b1ba204a"  # MD5 of LONG_ID
    assert mapping.read_text() == f"{short_id}\t{LONG_ID}\n"
    assert hashed.read_text() == f">{SHORT_ID} cdna\nACGT\n>{short_id}\nGGCC\nTTAA\n>{id_50}\nCCCC\n"

    rm_out = tmp_path / "tmp_hashed.fasta.out"
    rm_out.write_text(OUT_HEADER + fake_out_line(SHORT_ID, 1) + fake_out_line(short_id, 2) + fake_out_line(id_50, 3))
    restored = tmp_path / "cdna.fa.out"
    assert restore_out_ids(str(rm_out), str(mapping), str(restored)) == 1
    assert restored.read_text() == OUT_HEADER + fake_out_line(SHORT_ID, 1) + fake_out_line(LONG_ID, 2) + fake_out_line(id_50, 3)
    assert not os.path.exists(f"{restored}.tmp")


def test_restored_out_parsed_by_layer(tmp_path):
    """layer_repeatmasker.py reads the restored .out with the original ID in the transcript column."""
    from layer_repeatmasker import get_repeatmasker_info
    mapping = tmp_path / "id_mapping.tsv"
    mapping.write_text(f"0123456789abcdef0123456789abcdef\t{LONG_ID}\n")
    rm_out = tmp_path / "tmp_hashed.fasta.out"
    rm_out.write_text(OUT_HEADER + fake_out_line("0123456789abcdef0123456789abcdef", 1))
    restored = tmp_path / "cdna.fa.out"
    restore_out_ids(str(rm_out), str(mapping), str(restored))

    assert list(get_repeatmasker_info(str(restored))) == [
        {"identifier": "SINE/Alu", "transcript": LONG_ID, "start": 11, "end": 160, "desc": "AluY"}]


def test_short_ids_and_no_repeats(tmp_path, synthetic_dir):
    """With no long IDs the FASTA is copied unchanged, and a .out without hits is copied as is."""
    hashed, mapping = tmp_path / "tmp_hashed.fasta", tmp_path / "id_mapping.tsv"
    assert shorten_fasta_ids(str(synthetic_dir / "ensembl_cdna.fa"), str(hashed), str(mapping)) == 0
    assert hashed.read_text() == (synthetic_dir / "ensembl_cdna.fa").read_text()
    assert mapping.read_text() == ""

    rm_out = tmp_path / "tmp_hashed.fasta.out"
    rm_out.write_text("There were no repetitive sequences detected in tmp_hashed.fasta\n")
    restored = tmp_path / "cdna.fa.out"
    assert restore_out_ids(str(rm_out), str(mapping), str(restored)) == 0
    assert restored.read_text() == rm_out.read_text()


def test_run_repeatmasker_rule(tmp_path):
    """
    run_repeatmasker runs end to end and the .out file keeps the original long IDs. RepeatMasker works in a
    folder of its own inside scratch_dir, which is removed at the end: the output folder only gets the .out
    file and the cached libraries, because RepeatMasker's temporary files blocked a shared filesystem.
    """
    if not SNAKEMAKE or not os.path.isfile(SNAKEMAKE):
        pytest.skip("Snakemake not found (set ISOANNOT_SNAKEMAKE or put snakemake on PATH)")

    out_dir = tmp_path / "out"
    cdna = out_dir / "data" / "Hsapiens" / "config" / "ensembl" / "Homo_sapiens.GRCh38.cdna.all.fa"
    cdna.parent.mkdir(parents=True)
    cdna.write_text(f">{SHORT_ID} cdna\nACGTACGT\n>{LONG_ID}\nGGGGCCCC\n")
    # Already downloaded and installed, so get_dfam and install_repeatmasker do not run
    dfam_dir = out_dir / "data" / "global" / "dfam"
    dfam_dir.mkdir(parents=True)
    for dfam_file in ["dfam40.0.h5", "dfam40.curated.consensus.0.h5"]:
        (dfam_dir / dfam_file).write_text("")
    repeatmasker = out_dir / "data" / "global" / "repeatmasker" / "RepeatMasker"
    repeatmasker.parent.mkdir(parents=True)
    repeatmasker.write_text(FAKE_REPEATMASKER)
    repeatmasker.chmod(0o755)
    scratch_dir = tmp_path / "scratch"
    # A library cached by an earlier run is given to RepeatMasker and kept
    (dfam_dir / "cache").mkdir()
    (dfam_dir / "cache" / "homo_sapiens.lib").write_text("earlier run\n")
    env = dict(os.environ, PATH=f"{os.path.dirname(sys.executable)}:{os.environ['PATH']}")

    config_dir = os.path.join(ISOANNOT_DIR, "config", "ensembl", "hsapiens")
    target = out_dir / "data" / "Hsapiens" / "output" / "ensembl" / "repeat_masker" / f"{cdna.name}.out"
    cmd = [SNAKEMAKE, "--snakefile", os.path.join(config_dir, "Snakefile.smk"),
           "--configfile", os.path.join(config_dir, "config.yaml"),
           "--config", "db=ensembl", f"path_output={out_dir}", f"scratch_dir={scratch_dir}",
           "--directory", str(tmp_path), "--cores", "1", "--nolock", str(target)]
    result = subprocess.run(cmd, capture_output=True, text=True, env=env)
    log = out_dir / "logs" / "Hsapiens" / "ensembl" / "run_repeatmasker.log"
    assert result.returncode == 0, result.stderr + (log.read_text() if log.exists() else "")

    rows = [line.split() for line in target.read_text().splitlines()[3:]]
    assert [row[4] for row in rows] == [SHORT_ID, LONG_ID]
    log_lines = log.read_text().splitlines()
    work_dir = next(line for line in log_lines if line.startswith("cwd: "))[len("cwd: "):]
    assert os.path.dirname(work_dir) == str(scratch_dir)
    assert f"options: -species Homo sapiens -famdb_data_dir {dfam_dir} -cache_dir cache -pa 1 -dir ." in log_lines
    # Nothing is left in the scratch folder, and no temporary file reaches the output folder
    assert os.listdir(scratch_dir) == []
    assert os.listdir(target.parent) == [target.name]
    # The new library is kept. The one of the earlier run is left as it was: other runs may be reading it
    assert (dfam_dir / "cache" / "CONS-Dfam_4.0" / "general" / "new.lib").read_text() == "library\n"
    assert (dfam_dir / "cache" / "homo_sapiens.lib").read_text() == "earlier run\n"
    assert sorted(os.listdir(dfam_dir / "cache")) == ["CONS-Dfam_4.0", "homo_sapiens.lib"]
