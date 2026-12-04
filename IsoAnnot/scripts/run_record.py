"""
Writes the record of a run: the settings it was made with and the reference files it used.
It is imported by config/generic/Snakefile.smk, so it only needs the standard library and PyYAML.
"""
import datetime
import hashlib
import os
import re

import yaml


def isoannot_version(install_dir):
    """The version is kept in one place, scripts/IsoAnnot.py. It is read as text: importing it needs pandas."""
    with open(os.path.join(install_dir, "scripts", "IsoAnnot.py")) as handle:
        match = re.search(r'^__version__ = "(.*)"$', handle.read(), re.MULTILINE)
    return match.group(1) if match else "unknown"


def file_md5(path):
    md5 = hashlib.md5()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            md5.update(block)
    return md5.hexdigest()


def describe_references(references):
    """
    One entry per reference file that is in place. The files of a layer that is off were never downloaded,
    so they are left out. A folder (a tool, such as RepeatMasker) gets no size or checksum.

    :param references: list of (name, source, path)
    """
    described = []
    for name, source, path in references:
        if not path or not os.path.exists(path):
            continue
        entry = {"name": name, "source": str(source), "path": os.path.abspath(path)}
        if os.path.isfile(path):
            entry["file_date"] = datetime.datetime.fromtimestamp(os.path.getmtime(path)).strftime("%Y-%m-%d")
            entry["size"] = os.path.getsize(path)
            entry["md5"] = file_md5(path)
        described.append(entry)
    return described


def write_run_record(out_file, install_dir, settings, references, status, command=None):
    """
    :param settings: the configuration of the run, after the defaults, the species config and --config
    :param status: running, finished or failed. A killed run stays as running
    :param command: the isoannot.sh command, when the run was started with the launcher
    """
    record = {
        "isoannot_version": isoannot_version(install_dir),
        "status": status,
        "written": datetime.datetime.now().strftime("%Y-%m-%d %H:%M"),
        "command": command or "not started with isoannot.sh",
        "install_folder": os.path.abspath(install_dir),
        "settings": dict(settings),
        "references": describe_references(references),
    }
    os.makedirs(os.path.dirname(os.path.abspath(out_file)), exist_ok=True)
    # Written under another name and renamed, so a killed run never leaves half a record
    with open(f"{out_file}.tmp", "w") as out:
        out.write("# Written by IsoAnnot when a run starts and again when it ends. It says how the run was made and which reference files it used.\n")
        yaml.safe_dump(record, out, sort_keys=False, default_flow_style=False, width=1000)
    os.replace(f"{out_file}.tmp", out_file)
