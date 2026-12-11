import os
import re
import sys

import pytest

main_path = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "scripts"))
sys.path.insert(0, main_path)

# One protein with a COILS hit, as InterProScan 5.62 writes it (cut from a real gold-panel run)
INTERPROSCAN_XML = """<?xml version="1.0" encoding="UTF-8"?><protein-matches xmlns="http://www.ebi.ac.uk/interpro/resources/schemas/interproscan5" interproscan-version="5.62-94.0">
<protein>
    <sequence md5="x">MAAA</sequence>
    <xref id="ENSP00000390630.1" name="ENSP00000390630.1 pep"/>
    <matches>
      <coils-match>
        <signature ac="Coil" name="Coil">
          <signature-library-release library="COILS" version="2.2.1"/>
        </signature>
        <model-ac>Coil</model-ac>
        <locations>
          <coils-location start="657" end="677">
            <location-fragments>
              <coils-location-fragment start="657" end="677" dc-status="CONTINUOUS"/>
            </location-fragments>
          </coils-location>
        </locations>
      </coils-match>
    </matches>
</protein>
</protein-matches>
"""


def test_coils_id_has_no_space(run_script, tmp_path):
    """The COILS ID is the signature accession, Coil: tappAS refused to load 'Coiled coil', with a space."""
    xml = tmp_path / "proteins.fa.xml"
    xml.write_text(INTERPROSCAN_XML)
    output = tmp_path / "interproResultsPfam.tsv"
    result = run_script("parseInterproscanXml.py", "--interproscan_files", xml, "--output", output)
    assert result.returncode == 0, result.stderr
    assert output.read_text().splitlines() == ["ENSP00000390630.1\tCOILS\tDOMAIN\tCoil\tCoil\tCoiled coil\t657\t677\tNA\tNA"]


def coils_xml(sequence, locations):
    """One protein with the given COILS locations."""
    coils = "".join(f'<coils-location start="{start}" end="{end}"/>' for start, end in locations)
    return f"""<?xml version="1.0" encoding="UTF-8"?><protein-matches xmlns="http://www.ebi.ac.uk/interpro/resources/schemas/interproscan5" interproscan-version="5.62-94.0">
<protein>
    <sequence md5="x">{sequence}</sequence>
    <xref id="NP_001374632.1" name="NP_001374632.1"/>
    <matches>
      <coils-match>
        <signature ac="Coil" name="Coil">
          <signature-library-release library="COILS" version="2.2.1"/>
        </signature>
        <locations>{coils}</locations>
      </coils-match>
    </matches>
</protein>
</protein-matches>
"""


def test_short_coils_at_the_protein_end_are_left_out(run_script, tmp_path):
    """
    The ncoils of InterProScan 5.62 reads past the end of each protein, so it writes false coils at the last
    residues. They are shorter than its window of 21 residues. A coil of 21 at the end and a short one
    inside the protein are kept.
    """
    xml = tmp_path / "proteins.fa.xml"
    xml.write_text(coils_xml("M" * 100, [(10, 40), (50, 60), (80, 100), (87, 100), (100, 100)]))
    output = tmp_path / "interproResultsPfam.tsv"
    result = run_script("parseInterproscanXml.py", "--interproscan_files", xml, "--output", output)
    assert result.returncode == 0, result.stderr
    assert [line.split("\t")[6:8] for line in output.read_text().splitlines()] == [["10", "40"], ["50", "60"], ["80", "100"]]
    assert "2 COILS matches shorter than 21 residues" in result.stdout


# One protein with the five analyses of run_interproscan, in the XML format of InterProScan 5.78-109.0. No example file of
# this version is published, so it is written from its schema, interproscan-model-4.8.xsd
# (https://ftp.ebi.ac.uk/pub/software/unix/iprscan/5/schemas/), and checked against it with xmllint. It differs from the
# 5.62 format in the namespace (changed in 5.63) and in the "representative" attribute of the locations; the matches are
# the ones of a real 5.62 run, with the library versions of 5.78.
NEW_NAMESPACE = "https://ftp.ebi.ac.uk/pub/software/unix/iprscan/5/schemas"
OLD_NAMESPACE = "http://www.ebi.ac.uk/interpro/resources/schemas/interproscan5"
INTERPROSCAN_578_XML = """<?xml version="1.0" encoding="UTF-8"?><protein-matches xmlns="https://ftp.ebi.ac.uk/pub/software/unix/iprscan/5/schemas" interproscan-version="5.78-109.0">
  <protein>
    <sequence md5="x">SEQUENCE</sequence>
    <xref id="ENSP00000000001.1" name="ENSP00000000001.1 pep"/>
    <matches>
      <coils-match>
        <signature ac="Coil" name="Coil">
          <signature-library-release library="COILS" version="2.2.1"/>
        </signature>
        <model-ac>Coil</model-ac>
        <locations>
          <coils-location start="130" end="150" representative="false">
            <location-fragments>
              <coils-location-fragment start="130" end="150" dc-status="CONTINUOUS"/>
            </location-fragments>
          </coils-location>
        </locations>
      </coils-match>
      <hmmer3-match evalue="4.3E-23" score="80.9">
        <signature ac="PF07653" desc="Variant SH3 domain" name="SH3_2">
          <entry ac="IPR001452" desc="SH3 domain" name="SH3_domain" type="DOMAIN"/>
          <signature-library-release library="PFAM" version="38.2"/>
        </signature>
        <model-ac>PF07653</model-ac>
        <locations>
          <hmmer3-location env-end="62" env-start="9" post-processed="true" score="27.2" evalue="2.5E-6" hmm-start="11" hmm-end="53" hmm-length="57" hmm-bounds="INCOMPLETE" start="20" end="60" representative="true">
            <location-fragments>
              <hmmer3-location-fragment start="20" end="60" dc-status="CONTINUOUS"/>
            </location-fragments>
          </hmmer3-location>
        </locations>
      </hmmer3-match>
      <mobidblite-match>
        <signature ac="mobidb-lite" desc="consensus disorder prediction" name="disorder_prediction">
          <signature-library-release library="MOBIDB_LITE" version="4.0"/>
        </signature>
        <model-ac>mobidb-lite</model-ac>
        <locations>
          <mobidblite-location sequence-feature="" start="70" end="99" representative="false">
            <location-fragments>
              <mobidblite-location-fragment start="70" end="99" dc-status="CONTINUOUS"/>
            </location-fragments>
          </mobidblite-location>
        </locations>
      </mobidblite-match>
      <signalp-match>
        <signature ac="SignalP-noTM" name="SignalP-noTM">
          <signature-library-release library="SIGNALP_EUK" version="4.1"/>
        </signature>
        <model-ac>SignalP-noTM</model-ac>
        <locations>
          <signalp-location score="0.763" start="1" end="20" representative="false">
            <location-fragments>
              <signalp-location-fragment start="1" end="20" dc-status="CONTINUOUS"/>
            </location-fragments>
          </signalp-location>
        </locations>
      </signalp-match>
      <tmhmm-match>
        <signature ac="TMhelix" desc="Region of a membrane-bound protein predicted to be embedded in the membrane.">
          <signature-library-release library="TMHMM" version="2.0c"/>
        </signature>
        <model-ac>TMhelix</model-ac>
        <locations>
          <tmhmm-location start="100" end="122" representative="false">
            <location-fragments>
              <tmhmm-location-fragment start="100" end="122" dc-status="CONTINUOUS"/>
            </location-fragments>
          </tmhmm-location>
        </locations>
      </tmhmm-match>
    </matches>
  </protein>
</protein-matches>
""".replace("SEQUENCE", "M" * 150)

FIVE_ANALYSES = [
    "ENSP00000000001.1\tCOILS\tDOMAIN\tCoil\tCoil\tCoiled coil\t130\t150\tNA\tNA",
    "ENSP00000000001.1\tPFAM\tDOMAIN\tPF07653\tSH3_2\tVariant SH3 domain\t20\t60\t2.5E-6\t27.2",
    "ENSP00000000001.1\tMOBIDB_LITE\tDOMAIN\tmobidb-lite\tdisorder_prediction\tconsensus disorder prediction\t70\t99\tNA\tNA",
    "ENSP00000000001.1\tSIGNALP_EUK\tDOMAIN\tSignalP-noTM\tSignalP-noTM\tSignal Peptide\t1\t20\tNA\t0.763",
    "ENSP00000000001.1\tTMHMM\tDOMAIN\tTMhelix\tTransmembrane Helix\tRegion of a membrane-bound protein predicted to be embedded in the membrane.\t100\t122\tNA\tNA",
]


def parse(run_script, tmp_path, text):
    xml = tmp_path / "proteins.fa.xml"
    xml.write_text(text)
    output = tmp_path / "interproResultsPfam.tsv"
    result = run_script("parseInterproscanXml.py", "--interproscan_files", xml, "--output", output)
    return result, output


@pytest.mark.parametrize("namespace", [NEW_NAMESPACE, OLD_NAMESPACE])
def test_both_xml_namespaces_are_read(run_script, tmp_path, namespace):
    """
    InterProScan 5.63 changed the namespace of its XML. With the 5.62 one fixed in the parser, the XML of a newer
    version gave an empty table and no error, so the namespace is read from the file.
    """
    result, output = parse(run_script, tmp_path, INTERPROSCAN_578_XML.replace(NEW_NAMESPACE, namespace))
    assert result.returncode == 0, result.stderr
    assert output.read_text().splitlines() == FIVE_ANALYSES
    assert "1 proteins read. Matches written: PFAM 1, TMHMM 1, SIGNALP_EUK 1, MOBIDB_LITE 1, COILS 1" in result.stdout
    assert "WARNING" not in result.stdout


@pytest.mark.parametrize("version, warned", [("5.62-94.0", True), ("5.69-101.0", True), ("5.70-102.0", False), ("5.78-109.0", False)])
def test_warning_for_the_mobidb_lite_that_needs_python2(run_script, tmp_path, version, warned):
    """Before InterProScan 5.70, MobiDB-lite gives other regions on a computer without python2, and says nothing."""
    result, output = parse(run_script, tmp_path, INTERPROSCAN_578_XML.replace("5.78-109.0", version))
    assert result.returncode == 0, result.stderr
    assert (f"was written by InterProScan {version}. Before 5.70" in result.stdout) == warned
    assert output.read_text().splitlines() == FIVE_ANALYSES


def test_a_file_that_is_not_an_interproscan_xml_stops(run_script, tmp_path):
    result, output = parse(run_script, tmp_path, '<?xml version="1.0"?><nucleotide-sequence-matches xmlns="x"/>')
    assert result.returncode != 0
    assert "is not an InterProScan XML of proteins" in result.stderr


@pytest.mark.parametrize("version, kept", [("5.62-94.0", [["10", "40"]]),
                                           ("5.64-96.0", [["10", "40"]]),
                                           ("5.65-97.0", [["10", "40"], ["87", "100"]]),
                                           ("5.78-109.0", [["10", "40"], ["87", "100"]])])
def test_short_coils_are_left_out_only_before_the_corrected_ncoils(run_script, tmp_path, version, kept):
    """From InterProScan 5.65 on ncoils stops at the end of each protein, so a short coil at the last residues is a real result."""
    result, output = parse(run_script, tmp_path, coils_xml("M" * 100, [(10, 40), (87, 100)]).replace("5.62-94.0", version))
    assert result.returncode == 0, result.stderr
    assert [line.split("\t")[6:8] for line in output.read_text().splitlines()] == kept


def many_proteins_without(xml, element, n_proteins):
    """The same protein n_proteins times, without the matches of one analysis."""
    start, end = xml.index("  <protein>"), xml.index("</protein-matches>")
    protein = re.sub(rf" *<{element}>.*?</{element}>\n", "", xml[start:end], flags=re.S)
    return xml[:start] + protein * n_proteins + xml[end:]


def test_an_analysis_without_matches_stops_a_large_run(run_script, tmp_path):
    """
    The MobiDB-lite of InterProScan 5.78 gives no result for a protein when one of its predictors cannot start, and
    InterProScan ends without error. A proteome without a single disordered region is taken as that failure.
    """
    result, output = parse(run_script, tmp_path, many_proteins_without(INTERPROSCAN_578_XML, "mobidblite-match", 1000))
    assert result.returncode == 1
    assert "ERROR: No match of MOBIDB_LITE in 1000 proteins." in result.stdout


def test_an_analysis_without_matches_is_a_warning_in_a_small_run(run_script, tmp_path):
    """A few proteins may have no transmembrane helix or signal peptide at all: the table is written and the log says it."""
    result, output = parse(run_script, tmp_path, many_proteins_without(INTERPROSCAN_578_XML, "tmhmm-match", 3))
    assert result.returncode == 0, result.stderr
    assert "WARNING: No match of TMHMM in 3 proteins." in result.stdout
    assert len(output.read_text().splitlines()) == 12
