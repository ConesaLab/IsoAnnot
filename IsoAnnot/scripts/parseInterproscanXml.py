#!/usr/bin/env python3
# -*- coding: utf-8 -*-
""" 
Written by H. del Risco
hdelrisco@ufl.edu
Modified by Carlos Martínez and Alessandra Martínez
"""

from __future__ import division
from __future__ import print_function

import os, argparse, re
import xml.etree.ElementTree as ET


# COILS scores windows of 21 residues, so a real coiled coil is never shorter
COILS_WINDOW = 21
# First InterProScan release with the corrected ncoils (its binary and source change at the tag 5.65-97.0)
FIXED_COILS_VERSION = (5, 65)
# First release whose MobiDB-lite runs on Python 3 alone. The earlier one starts two predictors with python2 and, on a
# computer without it, takes the consensus over the predictors left, so its regions change with the computer
FIXED_MOBIDB_VERSION = (5, 70)
# The analyses that run_interproscan asks for
LIBRARIES = ["PFAM", "TMHMM", "SIGNALP_EUK", "MOBIDB_LITE", "COILS"]
# From this number of proteins on, an analysis without a single match is taken as a failed analysis
MIN_PROTEINS_FOR_CHECK = 1000


def get_namespace(root, fpath):
	"""
	The namespace of the XML is read from its root: InterProScan 5.63 changed it (from
	http://www.ebi.ac.uk/interpro/resources/schemas/interproscan5 to https://ftp.ebi.ac.uk/pub/software/unix/iprscan/5/schemas),
	and with a fixed one the file of the other version is read as empty.
	"""
	match = re.match(r"\{(.*)\}protein-matches$", root.tag)
	if match is None:
		raise ValueError(f"{fpath} is not an InterProScan XML of proteins: its root is {root.tag} and not protein-matches.")
	return match.group(1)


def get_version(root):
	"""(5, 78) for interproscan-version="5.78-109.0". Without a version, the file is taken as older than any correction."""
	match = re.match(r"(\d+)\.(\d+)", root.get("interproscan-version", ""))
	return (int(match.group(1)), int(match.group(2))) if match else (0, 0)


def genip(files, outFilepath):

	if os.path.isfile(outFilepath):
		os.remove(outFilepath)

	# loop through all files
	totalfiles = 0
	short_coils = 0
	n_proteins = 0
	n_matches = {library: 0 for library in LIBRARIES}
	fout = open(outFilepath, 'w')

	for fpath in files:
		totalfiles += 1
		fnddata = False
		tree = ET.parse(fpath)
		root = tree.getroot()
		namespaces = {'ipro' : get_namespace(root, fpath)}
		version = get_version(root)
		ncoils_bug = version < FIXED_COILS_VERSION
		if version < FIXED_MOBIDB_VERSION and fpath == files[0]:
			print(f"WARNING: {fpath} was written by InterProScan {root.get('interproscan-version', 'of an unknown version')}. Before 5.70, "
			      "the disordered regions (MOBIDB_LITE) change with the computer: they are computed with fewer predictors where python2 "
			      "is missing. Please update InterProScan with InterproScan_install.sh.")
		n = 0
		for protein in root.findall('ipro:protein', namespaces):
			n_proteins += 1
			xrefs = protein.findall('ipro:xref', namespaces)
			protein_length = len(protein.find('ipro:sequence', namespaces).text.strip())
			if xrefs != None:
				for xref in xrefs: 
					idvalue = xref.get('id')
					for matches in protein.findall('ipro:matches', namespaces):
						for match in matches:
							for signature in match.findall('ipro:signature', namespaces):
								lib = signature.find('ipro:signature-library-release', namespaces)
								if lib != None:
									library = lib.get('library')
									if library in LIBRARIES:
										for locations in match.findall('ipro:locations', namespaces):
											for location in locations:
												n +=1
												if library == "PFAM":
													strpos = location.get('start')
													score = location.get('score')
													evalue = location.get('evalue')
													endpos = location.get('end')
													name = signature.get('name')
													desc = signature.get('desc')
													ac = signature.get('ac')
												elif library == "TMHMM":
													strpos = location.get('start')
													score = 'NA'
													evalue = 'NA'
													endpos = location.get('end')
													name = 'Transmembrane Helix'
													desc = signature.get('desc')
													ac = signature.get('ac')
												elif library == "SIGNALP_EUK":
													strpos = location.get('start')
													score = location.get('score')
													evalue = 'NA'
													endpos = location.get('end')
													name = signature.get('name')
													desc = 'Signal Peptide'
													ac = signature.get('ac')
												elif library == "MOBIDB_LITE":
													strpos = location.get('start')
													score = 'NA'
													evalue = 'NA'
													endpos = location.get('end')
													name = signature.get('name')
													desc = signature.get('desc')
													ac = signature.get('ac')
												elif library == "COILS":
													strpos = location.get('start')
													score = 'NA'
													evalue = 'NA'
													endpos = location.get('end')
													name = signature.get('name')
													desc = 'Coiled coil'
													# The ncoils of InterProScan 5.62 reads past the end of each protein, into what is left of
													# earlier proteins. It writes false coils at the last residues, always shorter than the
													# window, and which proteins get them changes with the rest of the input.
													# From 5.65 on ncoils is corrected, and a short coil at the end of a protein is kept
													if ncoils_bug and int(endpos) == protein_length and int(endpos) - int(strpos) + 1 < COILS_WINDOW:
														short_coils += 1
														continue
													# The signature accession (Coil): tappAS refuses IDs with spaces, as in 'Coiled coil'
													ac = signature.get('ac')
												
												n_matches[library] += 1
												fout.write(idvalue+"\t"+library+"\t"+"DOMAIN"+"\t"+ac+"\t"+name+"\t"+desc+"\t"+strpos+"\t"+endpos+"\t"+evalue+"\t"+score+"\n")
	if short_coils > 0:
		print(f"{short_coils} COILS matches shorter than {COILS_WINDOW} residues at the end of their protein were left out: they are an artefact of InterProScan.")
	fout.close()

	print(f"{n_proteins} proteins read. Matches written: " + ", ".join(f"{library} {n_matches[library]}" for library in LIBRARIES))
	# An analysis whose program cannot start on the node gives no matches and no error: the MobiDB-lite of InterProScan 5.78
	# leaves out every protein when one of its predictors fails, and InterProScan still ends well
	empty = [library for library in LIBRARIES if n_matches[library] == 0]
	if empty:
		message = (f"No match of {', '.join(empty)} in {n_proteins} proteins. Please check that the analysis ran: look for errors in "
		           "run_interproscan.log and run InterProScan on a few proteins on the same node.")
		if n_proteins >= MIN_PROTEINS_FOR_CHECK:
			print(f"ERROR: {message} Abort!")
			return True
		print(f"WARNING: {message} With so few proteins it may also be the real result.")
	return False

def main():
	parser = argparse.ArgumentParser(description="parseInterproScan")
	parser.add_argument('--output', required=True)
	parser.add_argument('--interproscan_files', nargs='+', required=True)

	args = parser.parse_args()

	errflg = genip(args.interproscan_files, args.output)
	if errflg:
		raise SystemExit(1)

if __name__ == "__main__":
   main()

