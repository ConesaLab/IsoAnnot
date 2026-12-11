import hashlib
import os
import re
import subprocess
import tarfile

import pytest

ISOANNOT_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
INSTALLER = os.path.join(ISOANNOT_DIR, "InterproScan_install.sh")

# The files IsoAnnot needs from the InterProScan release. The real release (6.6 GB) is never downloaded in the tests.
RELEASE_FILES = ["interproscan.sh", "interproscan-5.jar", "interproscan.properties", "setup.py", "bin/ncoils/2.2.1/ncoils",
                 "bin/mobidb/idrpred-cli.py", "bin/hmmer/hmmer3/3.3/hmmsearch", "bin/signalp/4.1/lib/FASTA.pm",
                 "data/pfam/38.2/pfam_a.hmm", "data/pfam/38.2/pfam_a.hmm.h3m", "data/pfam/38.2/pfam_a.dat"]
SIGNALP_FILES = {"signalp": "#!/usr/bin/perl\nBEGIN {\n    $ENV{SIGNALP} = '/usr/cbs/bio/src/signalp-4.1';\n}\n",
                 "bin/nnhowplayer.Linux_x86_64": "x", "lib/FASTA.pm": "x"}
TMHMM_FILES = {"bin/decodeanhmm.Linux_x86_64": "x", "lib/TMHMM2.0.model": "x"}


def make_tarball(path, top, files):
    """A .tar.gz with the given files under one top folder, as the release and the licensed packages have."""
    source = path.parent / f"{path.name}_content" / top
    for name, text in files.items():
        (source / name).parent.mkdir(parents=True, exist_ok=True)
        (source / name).write_text(text)
    with tarfile.open(path, "w:gz") as tar:
        tar.add(source, arcname=top)
    return path


@pytest.fixture
def packages(tmp_path):
    """A small fake release and the two licensed packages, and a copy of the installer that expects the MD5 of the fake release."""
    release = make_tarball(tmp_path / "interproscan.tar.gz", "interproscan-5.78-109.0",
                           {name: "x" for name in RELEASE_FILES} | {"setup.py": "", "interproscan.properties": "bin.directory=bin\n"})
    signalp = make_tarball(tmp_path / "signalp-4.1g.Linux.tar.gz", "signalp-4.1", SIGNALP_FILES)
    tmhmm = make_tarball(tmp_path / "tmhmm-2.0c.Linux.tar.gz", "tmhmm-2.0c", TMHMM_FILES)
    md5 = hashlib.md5(release.read_bytes()).hexdigest()
    installer = tmp_path / "InterproScan_install.sh"
    text, n = re.subn(r'INTERPROSCAN_MD5="\w+"', f'INTERPROSCAN_MD5="{md5}"', open(INSTALLER).read())
    assert n == 1
    installer.write_text(text)
    return {"release": release, "signalp": signalp, "tmhmm": tmhmm, "installer": installer}


def run(installer, *args):
    return subprocess.run(["bash", str(installer), *[str(a) for a in args]], capture_output=True, text=True)


def test_install_with_the_licensed_packages(packages, tmp_path):
    """SignalP and TMHMM go where interproscan.properties says, and SignalP gets the path of its new folder."""
    target = tmp_path / "software" / "interproscan"
    result = run(packages["installer"], "--dir", target, "--tarball", packages["release"],
                 "--signalp", packages["signalp"], "--tmhmm", packages["tmhmm"])
    assert result.returncode == 0, result.stdout + result.stderr
    assert f"$ENV{{SIGNALP}} = '{target}/bin/signalp/4.1';" in (target / "bin/signalp/4.1/signalp").read_text()
    assert (target / "bin/tmhmm/2.0c/decodeanhmm.Linux_x86_64").exists()
    assert (target / "data/tmhmm/2.0c/TMHMM2.0.model").exists()
    properties = (target / "interproscan.properties").read_text()
    assert "binary.signalp.path=bin/signalp/4.1/signalp\n" in properties
    assert "binary.tmhmm.path=bin/tmhmm/2.0c/decodeanhmm.Linux_x86_64\n" in properties
    assert "tmhmm.model.path=data/tmhmm/2.0c/TMHMM2.0.model\n" in properties
    assert not (tmp_path / "software" / "interproscan.partial").exists()
    # The release file given by the user is kept
    assert packages["release"].exists()


def test_update_takes_the_licensed_programs_from_the_old_install(packages, tmp_path):
    """--licensed-from copies SignalP and TMHMM from another install, which is left as it was."""
    old = tmp_path / "old"
    assert run(packages["installer"], "--dir", old, "--tarball", packages["release"],
               "--signalp", packages["signalp"], "--tmhmm", packages["tmhmm"]).returncode == 0
    old_signalp = (old / "bin/signalp/4.1/signalp").read_text()
    new = tmp_path / "new"
    result = run(packages["installer"], "--dir", new, "--tarball", packages["release"], "--licensed-from", old)
    assert result.returncode == 0, result.stdout + result.stderr
    assert f"$ENV{{SIGNALP}} = '{new}/bin/signalp/4.1';" in (new / "bin/signalp/4.1/signalp").read_text()
    assert (old / "bin/signalp/4.1/signalp").read_text() == old_signalp
    assert run(packages["installer"], "--check", "--dir", new).returncode == 0


def test_an_existing_folder_is_never_overwritten(packages, tmp_path):
    target = tmp_path / "interproscan"
    target.mkdir()
    (target / "interproscan.sh").write_text("old install")
    result = run(packages["installer"], "--dir", target, "--tarball", packages["release"],
                 "--signalp", packages["signalp"], "--tmhmm", packages["tmhmm"])
    assert result.returncode == 1
    assert "already exists" in result.stderr
    assert (target / "interproscan.sh").read_text() == "old install"


def test_a_release_file_with_another_checksum_is_refused(packages, tmp_path):
    """The real installer expects the MD5 of the release 5.78-109.0, so the fake release is refused and nothing is installed."""
    target = tmp_path / "interproscan"
    result = run(INSTALLER, "--dir", target, "--tarball", packages["release"],
                 "--signalp", packages["signalp"], "--tmhmm", packages["tmhmm"])
    assert result.returncode == 1
    assert "and not 3bb9a0794e9d69a0418a5298cdb04445" in result.stderr
    assert not target.exists()


def test_the_licensed_programs_are_asked_for_before_the_download(tmp_path):
    result = run(INSTALLER, "--dir", tmp_path / "interproscan")
    assert result.returncode == 1
    assert "SignalP and TMHMM are needed" in result.stderr
    assert os.listdir(tmp_path) == []


def test_check_lists_everything_that_is_missing(packages, tmp_path):
    """An install without the licensed programs, as the release comes, is reported as incomplete with every missing file."""
    target = tmp_path / "interproscan"
    target.mkdir()
    with tarfile.open(packages["release"]) as tar:
        tar.extractall(tmp_path / "plain")
    os.rename(tmp_path / "plain" / "interproscan-5.78-109.0", target / "x")
    result = run(INSTALLER, "--check", "--dir", target / "x")
    assert result.returncode == 1
    for line in ["Missing from SignalP 4.1: bin/signalp/4.1/signalp", "Missing from TMHMM 2.0c: bin/tmhmm/2.0c/decodeanhmm.Linux_x86_64",
                 "Missing from TMHMM 2.0c: data/tmhmm/2.0c/TMHMM2.0.model", "Missing from interproscan.properties: binary.tmhmm.path"]:
        assert line in result.stderr
    assert "is incomplete" in result.stderr


def test_fix_paths_after_moving_the_install(packages, tmp_path):
    """SignalP has its own absolute path inside, so a moved install fails the check until --fix-paths is run."""
    target = tmp_path / "interproscan"
    assert run(packages["installer"], "--dir", target, "--tarball", packages["release"],
               "--signalp", packages["signalp"], "--tmhmm", packages["tmhmm"]).returncode == 0
    moved = tmp_path / "moved"
    os.rename(target, moved)
    result = run(INSTALLER, "--check", "--dir", moved)
    assert result.returncode == 1
    assert "SignalP has the path of another folder" in result.stderr
    assert run(INSTALLER, "--fix-paths", "--dir", moved).returncode == 0
    assert f"$ENV{{SIGNALP}} = '{moved}/bin/signalp/4.1';" in (moved / "bin/signalp/4.1/signalp").read_text()
