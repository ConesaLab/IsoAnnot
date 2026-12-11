"""
IsoAnnot functions
Modified by Alessandra Martinez
"""
import gzip, itertools, logging, os, re
from collections import Counter, defaultdict
from operator import itemgetter

# isoannot.sh reads the version from this line: keep it as __version__ = "x.y.z"
__version__ = "0.9.3"

# Values of uniprot_anchor (config) and of --anchor (uniprotPhosphosite_genomicCoordinates.py). The first one
# is the default: the match by ID first, and the later tiers for the proteins left without a match. The
# Snakefile, the script and the tests take the name from here
UNIPROT_ANCHOR_DEFAULT = "id_first"
UNIPROT_ANCHORS = (UNIPROT_ANCHOR_DEFAULT, "links", "sequence")

strand_table = {
    '+': +1,
    '-': -1,
}

def argparse_nullable(arg_value):
    """
    Return arguments when exist.

    Args:
        arg_value: argument value

    Returns:
        arg_value if exists, None if it doesn't
    """
    if not arg_value or not len(arg_value):
        return None
    return arg_value


def openfile(filename, mode='r'):
    """
    Open files compressed (gz) or not.

    Args:
        filename (str): name of file.
        mode (str): opening mode. Read as default.

    Returns:
        open file
    """
    if filename.endswith('.gz'):
        return gzip.open(filename, mode)
        #return gzip.open(filename, mode, encoding="utf-8")
    else:
        return open(filename, mode)


# Ensembl (ENST00000000233.5), FlyBase (FBtr0070000.1) and RefSeq (NM_000005.3) accessions end in a version.
# In other IDs the last number is part of the ID: PacBio (PB.1.1), StringTie (STRG.9.1) or TAIR (AT1G01010.1).
VERSIONED_ID_REGEX = re.compile(r"^(ENS[A-Z]*\d+|FB[a-z]{2}\d+|[A-Z]{2}_\d+)\.\d+$")


def normalize_id(identifier):
    """
    Removes the version from Ensembl, FlyBase and RefSeq accessions (ENSP00000495982.2 -> ENSP00000495982).
    Any other ID is returned unchanged, so PB.1.1 does not become PB.
    """
    match = VERSIONED_ID_REGEX.match(identifier)
    return match.group(1) if match else identifier


# Feature types (column 3) of the lines that describe gene models in a GFF3 or a GTF. In the user's custom
# annotation every other line is a feature to add to the isoforms (layer_custom_features.py).
# The first set are the parts of a transcript. The second are the names Ensembl, NCBI and the Sequence
# Ontology give to genes and transcripts; a gene or transcript with another name is still found by
# read_gene_model_parents, because exon or CDS lines point to it.
GENE_MODEL_PART_TYPES = {"exon", "cds", "utr", "five_prime_utr", "three_prime_utr", "5utr", "3utr",
                         "start_codon", "stop_codon", "selenocysteine"}
GENE_MODEL_TYPES = GENE_MODEL_PART_TYPES | {
    "gene", "mrna", "transcript", "ncrna_gene", "pseudogene", "transposable_element_gene", "primary_transcript",
    "pseudogenic_transcript", "lnc_rna", "ncrna", "rrna", "trna", "snrna", "snorna", "scrna", "mirna",
    "unconfirmed_transcript", "v_gene_segment", "d_gene_segment", "j_gene_segment", "c_gene_segment"}
# Lines of a database GFF3 that say what a sequence is. They are not gene models and not features of the user
LANDMARK_TYPES = {"chromosome", "scaffold", "supercontig", "contig", "region", "biological_region"}

GTF_ATTRIBUTE_REGEX = re.compile(r'(\w+) "([^"]*)"')
# Ensembl writes the kind of the feature before the ID in its GFF3 (ID=transcript:ENST00000456328)
GFF3_ID_PREFIXES = ("transcript:", "gene:", "CDS:")


def parse_annotation_attributes(attributes):
    """
    Column 9 of a GTF (gene_id "X"; transcript_id "Y";) or of a GFF3 (ID=Y; Parent=X) as a dictionary.

    :return: the attributes and True when the line is written as a GTF
    """
    if 'gene_id "' in attributes or 'transcript_id "' in attributes:
        return dict(GTF_ATTRIBUTE_REGEX.findall(attributes)), True
    parsed = {}
    for part in attributes.strip().split(";"):
        if "=" in part:
            key, value = part.split("=", 1)
            parsed[key.strip()] = value.strip()
    return parsed, False


def clean_gff3_id(identifier):
    """ID of a gene, transcript or protein without the prefix of an Ensembl GFF3."""
    for prefix in GFF3_ID_PREFIXES:
        if identifier.startswith(prefix):
            return identifier[len(prefix):]
    return identifier


def annotation_files(annotation_filenames):
    """The custom annotation is one file or several. Returns them as a list."""
    if isinstance(annotation_filenames, (str, os.PathLike)):
        return [str(annotation_filenames)]
    return [str(filename) for filename in annotation_filenames]


def read_gene_model_parents(annotation_filenames):
    """
    IDs of the GFF3 lines that are the parent of exon, CDS, UTR or codon lines (transcripts), and of the
    parents of those (genes). Such a line is part of a gene model whatever its feature type is.
    Several files are read as one, so a parent can be in another file than its exons.
    """
    transcript_ids, parents = set(), {}
    for annotation_filename in annotation_files(annotation_filenames):
        with openfile(annotation_filename, "rt") as read_handler:
            for line in read_handler:
                if line.startswith("##FASTA"):
                    break
                # Checked on the whole line first: a GTF has no Parent, and a whole annotation has millions of lines
                if "Parent" not in line:
                    continue
                fields = line.rstrip("\r\n").split("\t")
                if line.startswith("#") or len(fields) != 9:
                    continue
                attributes, is_gtf = parse_annotation_attributes(fields[8])
                if is_gtf or "Parent" not in attributes:
                    continue
                line_parents = [parent.strip() for parent in attributes["Parent"].split(",")]
                if fields[2].strip().lower() in GENE_MODEL_PART_TYPES:
                    transcript_ids.update(line_parents)
                elif "ID" in attributes:
                    parents[attributes["ID"]] = line_parents
    gene_ids = {gene_id for transcript_id in transcript_ids for gene_id in parents.get(transcript_id, [])}
    return transcript_ids | gene_ids


def is_gene_model_line(feature_type, attributes="", parent_ids=()):
    """
    True when a GFF3 or GTF line is part of a gene model: its feature type (column 3) is one of a gene
    model, it is written as a GTF, or it is the parent of exon or CDS lines.

    :param attributes: column 9 of the line
    :param parent_ids: the IDs of read_gene_model_parents
    """
    if feature_type.strip().lower() in GENE_MODEL_TYPES:
        return True
    parsed, is_gtf = parse_annotation_attributes(attributes)
    return is_gtf or parsed.get("ID") in parent_ids


def classify_annotation_lines(annotation_filenames):
    """
    The lines of the custom annotation (one file or several) with what each one is: "gene_model", "landmark"
    (a line that describes a chromosome or a region) or "feature" (any other line, also one that does not
    have 9 columns). Comments and empty lines are skipped.

    :return: generator of (file, line number, columns, kind)
    """
    parent_ids = read_gene_model_parents(annotation_filenames)
    for annotation_filename in annotation_files(annotation_filenames):
        with openfile(annotation_filename, "rt") as read_handler:
            for line_number, line in enumerate(read_handler, 1):
                if line.startswith("##FASTA"):
                    break
                if line.startswith("#") or not line.strip():
                    continue
                fields = line.rstrip("\r\n").split("\t")
                if len(fields) != 9:
                    kind = "feature"
                elif is_gene_model_line(fields[2], fields[8], parent_ids):
                    kind = "gene_model"
                elif fields[2].strip().lower() in LANDMARK_TYPES:
                    kind = "landmark"
                else:
                    kind = "feature"
                yield annotation_filename, line_number, fields, kind


def has_feature_lines(annotation_filenames):
    """True when the custom annotation has features of the user: lines that are not part of a gene model."""
    return any(kind == "feature" for *line, kind in classify_annotation_lines(annotation_filenames))


# TransDecoder ORF types that end in a stop codon. SQANTI3 counts the stop in protein_length and in CDS_end.
ORF_TYPES_WITH_STOP = ("complete", "5prime_partial")


TRAILING_NUMBER_REGEX = re.compile(r"\.\d+$")
GTF_PROTEIN_ID_REGEX = re.compile(r'protein_id "([^"]+)"')


def read_gtf_protein_ids(gtf_file):
    """Protein IDs of the CDS lines of a GTF, as the annotation writes them."""
    protein_ids = set()
    with openfile(gtf_file, "rt") as read_handler:
        for line in read_handler:
            if "\tCDS\t" in line:
                match = GTF_PROTEIN_ID_REGEX.search(line)
                if match:
                    protein_ids.add(match.group(1))
    return protein_ids


def annotation_id_forms(fasta_ids, annotation_ids, database):
    """
    Returns {protein FASTA ID: ID as the annotation of its database writes it}, so every protein ID of the
    GFF3 has the form its database publishes: Ensembl GTFs drop the version (ENSP00000000233.5 ->
    ENSP00000000233), RefSeq ones keep it (NP_000005.3) and in TAIR the number is the isoform (AT1G01010.1).
    The form is read from the annotation and not from ID patterns. normalize_id() is for lookups only.

    IDs that are not in the annotation (human Ensembl proteins on scaffolds, which the .chr GTF leaves
    out) follow what the IDs of the same database do: they lose the number only when every ID found in
    the annotation does, and only if no two IDs become the same one.
    """
    same = {fasta_id for fasta_id in fasta_ids if fasta_id in annotation_ids}
    without_number = {fasta_id: TRAILING_NUMBER_REGEX.sub("", fasta_id) for fasta_id in fasta_ids if fasta_id not in same}
    cut = {fasta_id: short_id for fasta_id, short_id in without_number.items() if short_id in annotation_ids}
    unmatched = [fasta_id for fasta_id in without_number if fasta_id not in cut]

    forms = {fasta_id: fasta_id for fasta_id in fasta_ids}
    forms.update(cut)

    n_kept_whole = 0
    if cut and not same:
        times_used = Counter(TRAILING_NUMBER_REGEX.sub("", fasta_id) for fasta_id in fasta_ids)
        for fasta_id in unmatched:
            if times_used[without_number[fasta_id]] == 1:
                forms[fasta_id] = without_number[fasta_id]
            else:
                n_kept_whole += 1

    logging.info(f"{database}: {len(same)} protein IDs are written as in the annotation, {len(cut)} without their "
                 f"final number, as the annotation has them, and {len(unmatched)} are not in the annotation.")
    if unmatched and ((same and cut) or not (same or cut)):
        logging.warning(f"{database}: the annotation and the protein FASTA do not share one form of protein ID "
                        f"({len(same)} IDs are the same, {len(cut)} differ in the final number). The {len(unmatched)} "
                        f"protein IDs that are not in the annotation are written as in the protein FASTA.")
    if n_kept_whole:
        logging.warning(f"{database}: {n_kept_whole} protein IDs that are not in the annotation keep their final "
                        f"number, because without it they are the same ID as another protein.")
    return forms


# A stop codon more than 50 nt before the last exon-exon junction marks the transcript for nonsense-mediated
# decay. Same number as predicted_NMD of SQANTI3.
NMD_MIN_DISTANCE = 50


def bases_to_last_junction(exons, cds_last, strand):
    """
    Number of bases of the spliced transcript between the last base of the CDS and the last exon-exon
    junction. None when the CDS ends in the last exon or the transcript has one exon.

    :param exons: (start, end) of every exon on the genome, both included
    :param cds_last: genomic position of the last CDS base in the sense of the transcript
    :param strand: "+" or "-"
    """
    ordered_exons = sorted(exons, reverse=(strand == "-"))
    distance = None
    for start, end in ordered_exons[:-1]:
        if distance is not None:
            distance += end - start + 1
        elif start <= cds_last <= end:
            distance = end - cds_last if strand == "+" else cds_last - start
    return distance


def predict_nmd(exons, cds_last, strand, stop_in_cds):
    """
    NMD or nonNMD with the 50 nt rule. The distance is measured on the spliced transcript, which is what
    the ribosome reads. The distance on the genome counts the introns between the stop and the last
    junction, so a stop two exons back was always NMD, also when only a few bases of exon separate it
    from the junction (NRAS, NM_002524.5: 43 nt on the transcript, more than 380 on the genome).

    :param stop_in_cds: True when the CDS includes the stop codon (SQANTI3 ORFs). Ensembl and RefSeq CDS
                        lines end before it, so its 3 bases are not part of the distance.
    """
    distance = bases_to_last_junction(exons, cds_last, strand)
    if distance is None:
        return "nonNMD"
    if not stop_in_cds:
        distance -= 3
    return "NMD" if distance > NMD_MIN_DISTANCE else "nonNMD"


class ChromosomeMap:
    """
    Bi-directional, case-insensitive, version-safe chromosome mapper.
    Every name is translated to the naming of target_db ("ensembl" or "refseq"), which must be the naming of
    the genome FASTA the output is compared with. The pipeline always uses the Ensembl genome
    (prepare_ensembl_reference), also in refseq mode. target_names, when given, is the set of names
    that genome has: a translation that is not in it counts as unmapped, so the callers' 50% abort fires
    instead of writing an empty output.
    """
    NCBI_ACCESSION_PREFIXES = ("NC_", "NW_", "NT_", "AC_", "NZ_")
    # The mitochondrion is M in UCSC and GENCODE genomes (chrM) and MT in Ensembl
    MITOCHONDRION_KEYS = ("m", "mt")

    def __init__(self, mapping_file=None, target_db="ensembl", target_names=None):
        self.target_db = (target_db or "ensembl").lower()
        self.target_names = set(target_names) if target_names is not None else None
        self.forward_map = {}  # Ensembl -> RefSeq
        self.reverse_map = {}  # RefSeq -> Ensembl
        self.norm_map = {}     # normalized_key -> target_canonical
        self.unmapped_log = set()
        self.total_queries = 0
        self.unmapped_queries = 0
        self.mapping_file = mapping_file

        if mapping_file:
            self._load_mapping_file(mapping_file)

    def _normalize_key(self, key):
        if not key:
            return ""
        k = str(key).strip().lower()
        if k.startswith("chr"):
            k = k[3:]
        return k

    def _strip_version(self, key):
        if any(key.startswith(prefix) for prefix in self.NCBI_ACCESSION_PREFIXES):
            return key.split(".")[0]
        return key

    def _load_mapping_file(self, filepath):
        with open(filepath, 'r') as f:
            for line in f:
                if line.startswith("#") or not line.strip():
                    continue
                # NCBI's chr2acc has two columns. The table of a run (chromosome_names.py) has the name of the
                # genome first and then every other name of the sequence, as many as it has, or none
                parts = [part.strip() for part in line.strip().split("\t") if part.strip()]
                if len(parts) >= 2:
                    ensembl, refseq = parts[0], parts[1]

                    self.forward_map[ensembl] = refseq
                    for other in parts[1:]:
                        self.reverse_map[other] = ensembl

                    target = refseq if self.target_db == "refseq" else ensembl

                    for val in parts:
                        self.norm_map[self._normalize_key(val)] = target
                        self.norm_map[self._normalize_key(self._strip_version(val))] = target
                elif parts and self.target_db != "refseq":
                    self.norm_map[self._normalize_key(parts[0])] = parts[0]

    def add_target_names(self):
        """
        Also translates the other ways of writing the names of the genome (target_names): chr1 for 1, or 1 for
        chr1, in any case, and chrM, M or MT for the mitochondrion. It is for an input made on another copy of
        the same genome, such as isoforms built on a UCSC or GENCODE genome in a run on the Ensembl one. The
        names of the genome replace those of the mapping file, because they are the ones the output needs.
        """
        for name in self.target_names or ():
            key = self._normalize_key(name)
            for other_key in self.MITOCHONDRION_KEYS if key in self.MITOCHONDRION_KEYS else (key,):
                self.norm_map[other_key] = name

    def get(self, query_chr, default=None):
        """Behaves like a dict.get() for seamless drop-in compatibility."""
        if query_chr is None:
            return default

        q = str(query_chr).strip()
        res = self._count(q)
        if res is not None:
            return res

        # Unmapped contig fallback
        return default if default is not None else q

    def _count(self, q):
        """Looks q up and records the result in the failure stats that check_unmapped uses."""
        res = self._lookup(q)
        self.total_queries += 1
        if res is None:
            self.unmapped_queries += 1
            self.unmapped_log.add(q)
        return res

    def _lookup(self, q):
        """Returns the target name of q, or None if it has none."""
        norm_q = self._normalize_key(q)
        # Tier 1: Direct directional lookup
        if self.target_db == "refseq" and q in self.forward_map:
            res = self.forward_map[q]
        elif self.target_db == "ensembl" and q in self.reverse_map:
            res = self.reverse_map[q]
        # Tier 2: Normalized lookup
        elif norm_q in self.norm_map:
            res = self.norm_map[norm_q]
        # Tier 3: Version-stripped normalized lookup
        else:
            res = self.norm_map.get(self._normalize_key(self._strip_version(q)))

        # A name the genome FASTA does not have is as good as unmapped
        if self.target_names is not None and res not in self.target_names:
            return None
        return res

    def __getitem__(self, key):
        # Not counted: callers check "in" first, and that lookup was counted already
        res = self._lookup(str(key).strip())
        if res is None:
            raise KeyError(key)
        return res

    def __contains__(self, key):
        if not key:
            return False
        return self._count(str(key).strip()) is not None

    def check_unmapped(self, caller, max_rate=0.5):
        """
        Stops the run when more than max_rate of the lookups found no name: the chromosome names of the input,
        the mapping table and the genome do not match, and the output would be empty or nearly so.
        Every lookup counts, not every distinct name, so one unmapped chromosome on most lines stops it.
        """
        if self.total_queries and self.unmapped_queries / self.total_queries > max_rate:
            raise RuntimeError(
                f"Critical Error in {caller}: {self.unmapped_queries}/{self.total_queries} chromosome lookups failed "
                f"using mapping file '{self.mapping_file}' (unmapped names: {', '.join(sorted(self.unmapped_log)[:10])}). "
                f"Halting execution to prevent silent data loss. If the input names the chromosomes in its own way, "
                f"give a table with the names of the genome and the other names of each chromosome: --chromosome_names table.tsv"
            )

    def __len__(self):
        return len(self.norm_map)

    def __bool__(self):
        return bool(self.norm_map)

    def __iter__(self):
        return iter(self.keys())

    def values(self):
        """Returns all mapped target chromosome names."""
        return set(self.forward_map.values()) | set(self.reverse_map.values()) | set(self.norm_map.values())

    def keys(self):
        """Returns all recognized source chromosome names."""
        return set(self.norm_map.keys())

    def items(self):
        """Returns (source_chrom, target_chrom) pairs."""
        return [(k, self.get(k)) for k in self.keys()]


# Sequence accessions of RefSeq (NC_000022.11, NW_003315950.1) and of GenBank (CM000684.2, KI270728.1)
ACCESSION_REGEX = re.compile(r"^([A-Z]{2}_[0-9]+|[A-Z]{1,2}[0-9]{5,6}|[A-Z]{4,6}[0-9]{8,})(\.[0-9]+)?$")


def chr_attribute(chrom):
    """
    The Chr= value of the GFF3: the chromosome with chr in front, as tappAS shows it (1 is chr1). A genome
    that already writes chr1 keeps its name, instead of chrchr1. An accession is the real name of the
    sequence and is written as it is (NC_000022.11, not chrNC_000022.11).
    """
    chrom = str(chrom)
    if chrom.lower().startswith("chr") or ACCESSION_REGEX.match(chrom):
        return chrom
    return f"chr{chrom}"


def read_chr_ref_acc(filename, target_db="ensembl", target_names=None):
    """
    Reads a file containing Refseq chromosome accessions and Ensembl identifiers.
    Returns a ChromosomeMap that translates names to the naming of target_db.
    """
    if not filename:
        return ChromosomeMap(target_db=target_db, target_names=target_names)
    return ChromosomeMap(mapping_file=filename, target_db=target_db, target_names=target_names)


def query_biomart_with_retry(dataset, attributes, layer_name="biomart", max_retries=5, initial_delay=5, disable_hint=True):
    """
    Queries pybiomart Dataset with up to max_retries attempts using exponential backoff.
    If all attempts fail, raises RuntimeError with explicit instructions on how to disable the layer,
    or a saved table can be used instead.

    :param disable_hint: add the advice on turning the layer off; False when the caller is not a layer.
    """
    import time
    import logging

    for attempt in range(1, max_retries + 1):
        try:
            logging.info(f"[{layer_name}] Querying BioMart (Attempt {attempt}/{max_retries})...")
            result = dataset.query(attributes=attributes)
            # When Ensembl is down, pybiomart reads its "Service unavailable" HTML page as a one-column
            # table instead of raising. Check the columns so that page is retried like any error.
            if result.shape[1] != len(attributes):
                raise ValueError(f"BioMart answered with {result.shape[1]} column(s) instead of {len(attributes)}, "
                                 f"probably an error page: {str(result.columns[0])[:80]}")
            return result
        except Exception as err:
            if attempt == max_retries:
                # The Reactome layer is turned off with the reactome key; layer_reactome=no has no effect
                config_key = "reactome" if layer_name == "layer_reactome" else layer_name
                message = f"Fatal Error in '{layer_name}': BioMart query failed after {max_retries} attempts due to server/network error ({err})."
                if disable_hint:
                    message += (f" To run IsoAnnot without BioMart, deactivate this layer by passing '--config {config_key}=no' to isoannot.sh, "
                                f"or set '{config_key}: no' in your species config.yaml.")
                raise RuntimeError(message)
            delay = initial_delay * (2 ** (attempt - 1))
            logging.warning(f"[{layer_name}] BioMart attempt {attempt}/{max_retries} failed ({err}). Retrying in {delay}s...")
            time.sleep(delay)


# BioMart attributes saved by save_biomart_tables.py, and the column names BioMart gives them.
# layer_go uses the GO columns and layer_reactome the gene ID and name pairs.
BIOMART_TABLE_ATTRIBUTES = ["ensembl_gene_id", "external_gene_name", "go_id", "name_1006", "namespace_1003"]
BIOMART_TABLE_COLUMNS = ["Gene stable ID", "Gene name", "GO term accession", "GO term name", "GO domain"]


# The columns where the gene of an isoform is looked for (--gene_column of layer_go.py and layer_reactome.py)
BIOMART_GENE_COLUMNS = {"id": ["Gene stable ID"], "name": ["Gene name"], "any": ["Gene stable ID", "Gene name"]}


def read_biomart_table(filename, layer_name="biomart", columns=BIOMART_TABLE_COLUMNS):
    """
    Reads a table written by save_biomart_tables.py: the one the get_biomart_table rule downloads, or the
    one of the biomart_table config key. Empty cells become NA, as in a BioMart answer.

    :param columns: the columns the caller reads. A table of the user only needs these.
    """
    import logging
    import pandas as pd

    table = pd.read_csv(filename, sep="\t", dtype=str, keep_default_na=False, na_values=[""])
    missing = [col for col in columns if col not in table.columns]
    if missing:
        raise ValueError(f"{filename} is not a saved BioMart table: columns {', '.join(missing)} are missing. "
                         f"{layer_name} reads a tab-separated table with the columns {', '.join(columns)}, named so "
                         f"in its first line. scripts/save_biomart_tables.py writes the one of a species of Ensembl.")
    logging.info(f"[{layer_name}] Using the saved BioMart table {filename} ({len(table)} rows)")
    return table


def biomart_gene_columns(db, gene_column=None):
    """
    The columns where the gene of an isoform is looked for, in order. Without --gene_column it is the column of
    the mode: SQANTI3 gives the Ensembl gene ID to the isoforms of a long-read run, and the reference modes
    write the gene name.
    """
    return BIOMART_GENE_COLUMNS[gene_column or ("id" if db == "mytranscripts" else "name")]


def rows_of_gene(tables, gene, without_version=False):
    """
    The rows of a gene in the first table that has it. tables is a list of (gene column, table).

    :param without_version: also look for the gene without its version (ENSG00000100345.22), for annotations
                            that write it, such as GENCODE
    """
    names = [gene]
    if without_version and normalize_id(gene) != gene:
        names.append(normalize_id(gene))
    for name in names:
        for column, table in tables:
            rows = table.loc[table[column] == name]
            if not rows.empty:
                return rows
    return rows


def log_genes_found(layer_name, n_found, genes, columns, table_file):
    """One line with the number of genes of the classification that got lines in the layer, and one warning when none did."""
    import logging

    where = f"the column {' or '.join(columns)} of {table_file}"
    logging.info(f"[{layer_name}] {n_found} of the {len(genes)} genes of the classification got lines in the layer. "
                 f"They were looked for in {where}")
    if genes and not n_found:
        logging.warning(f"[{layer_name}] The layer is empty: no gene of the classification was found in {where}. "
                        f"The table has to name the genes as the annotation of the run does, for example "
                        f"{', '.join(sorted(genes)[:3])}.")


def merge_fasta_dicts(fasta_files):
    """
    Merges several fasta containing dictionaries.

    Args: 
        fasta_files (dict): dictionary of dictionaries containing fasta files
            {tag of fasta_file:{fasta_key:fasta:_value, fasta_key:fasta_value}}

    Returns: merged_fasta (dict): dictionary containing merged fasta files
    """
    merged_fasta = defaultdict(lambda: defaultdict(list))
    for tag, fasta_file in fasta_files.items():
        for fasta_key, fasta_value in fasta_file.items():
            merged_fasta[fasta_key][tag].extend(fasta_value)
    return merged_fasta


def natural_key(text):
    """
    Sort key that compares the numbers inside an ID as numbers: Q9HBE1-2 < Q9HBE1-10, PB.2.1 < PB.10.1.
    Used to pick protein IDs in a fixed order (GitHub #10).
    """
    return [int(part) if part.isdigit() else part for part in re.split(r"(\d+)", text)]


def get_consecutive_parts(position_list):
    """
    From a list of positions, it returns a list of consecutive positions
    (eg. CDS consecutive positions). Each element of the list contains a list 
    with the start and end positions of the consecutive part.
    Args: 
        position_list (list): list of positions.

    Returns: 
        loc_range (list): 
    
    """
    # TODO: sort always?
    for k, g in itertools.groupby(enumerate(sorted(position_list)), lambda t: t[0] - t[1]):
        loc_range = list(map(itemgetter(1), g))
        yield loc_range


def get_summary_parts(position_list):
    """
    Generates a dictionary with the start, end and length of each 
    consecutive part.
    Args: 
        position_list (list): list of positions.

    Returns: 
        output dict (dict): containing start, end and length of each
        consecutive part.
    """
    output_dict = {
        "start": [],
        "end": [],
        "len": 0
    }

    for loc_range in get_consecutive_parts(position_list):
        output_dict["start"].append(loc_range[0])
        output_dict["end"].append(loc_range[-1])
        output_dict["len"] += loc_range[-1] - loc_range[0] + 1

    return output_dict


# Function is no longer needed, we are using refseq and ensembl GTF (only needed when using GFF)
# def _remove_stop_codon(df_group):  
#     """
    
#     """
#     # For positive strands remove 3 positions from latest end position
#     if "+" in df_group["Strand"].values:
#         df_group.loc[df_group["End"].idxmax(), "End"] -= 3
#     # For negative strands increase 3 positions from the first start position
#     elif "-" in df_group["Strand"].values:
#         df_group.loc[df_group["Start"].idxmin(), "Start"] += 3

#     return df_group

# def read_feature_from_gtf(gtf_file:str, feature:str, attribute:str, chr_ref=None, match_prefix=""):
#     """
#     Gets info from GTF file

#     Args: 
#         gtf_file (str): name of gtf file
#         feature (str): feature you want to retrieve
#         attribute (str):
#         chr_ref ():
#         match_prefix(str):
#         correct_stop_codon (boolean):
    
#     Returns:
#         gtf_contents (dict): dictionary with gtf content
#     """
#     Returns pyranges as dataframe
#     gtf_contents = pyranges.read_gtf(gtf_file, as_df=True, duplicate_attr=True)
#     Keep 1-based as original GTF
#     gtf_contents['Start'] = gtf_contents['Start'].apply(lambda x: x + 1)

#     Keep gtf_contents only if it contains the feature we are searching for and has attributes
#     gtf_contents = gtf_contents[(gtf_contents["Feature"] == feature) & (gtf_contents[attribute].notna())]

#     if chr_ref:
#         dict_table = pd.read_csv(chr_ref, sep="\t", comment="#", header=None)
#         Append prefix
#         dict_table.iloc[:,0] = match_prefix + dict_table.iloc[:,0].astype(str)
#         replace_dict = dict(zip(dict_table.iloc[:,1], dict_table.iloc[:,0]))
#         gtf_contents["Chromosome"] = gtf_contents["Chromosome"].map(replace_dict) 

#     return gtf_contents
