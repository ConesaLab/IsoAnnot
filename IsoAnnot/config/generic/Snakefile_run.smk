# The Snakefile of a run. What is annotated decides the mode, and each mode has its file of select_* functions,
# which includes Snakefile.smk with every rule:
#   mytranscripts  the isoforms of the user (--isoforms)
#   ensembl        the transcripts of Ensembl, when it is the first database of --databases and there are no isoforms
#   refseq         the same for RefSeq
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(str(workflow.current_basedir))), "scripts"))
from run_settings import run_mode

include: f"Snakefile_{run_mode(config)}.smk"
