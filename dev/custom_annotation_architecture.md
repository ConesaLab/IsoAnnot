# IsoAnnot - Decoupled Architecture & Custom GFF Specification

> **Branch**: `dev-custom_gtf`  
> **Core Architecture Directive**: Treat `custom` as a **first-class independent database pipeline path** (alongside `ensembl` and `refseq`). Do NOT pre-merge GTFs. Each database path executes independently and merges at final layer integration.

---

## 1. Decoupled Command-Line & Configuration Architecture

### Complete Input & Reference Matrix

```mermaid
matrix
    title IsoAnnot Decoupled Input & Reference Matrix
    --input_type mytranscripts + --database custom : Standalone Offline Mode (Custom GFF3/GTF + Genome, 0 DB queries)
    --input_type mytranscripts + --database both : User Transcripts annotated with Ensembl AND RefSeq (+ Custom DB path if GFF3 given)
    --input_type mytranscripts + --database ensembl_only : User Transcripts annotated with Ensembl Only (+ Custom DB path if GFF3 given)
    --input_type mytranscripts + --database refseq_only : User Transcripts annotated with RefSeq Only (+ Custom DB path if GFF3 given)
    --input_type ensembl + --database ensembl_only : Native Ensembl Species Pipeline
    --input_type refseq + --database refseq_only : Native RefSeq Species Pipeline
```

### Parameter Matrix Definition

#### 1. `--input_type <mode>` (Transcript Data Origin)
* **`ensembl`**: Automatically downloads species GTF/cDNA from Ensembl servers.
* **`refseq`**: Automatically downloads species GTF/cDNA from NCBI RefSeq servers.
* **`mytranscripts`**: Uses user-supplied cDNA FASTA, GTF, or GFF3 annotation files (`--config gff_cdna=...` or `gtf_cdna=...`).

#### 2. `--database <mode>` (Reference Feature Annotation Sources)
* **`ensembl_only`**: Executes the Ensembl database layer path (`ensembl`).
* **`refseq_only`**: Executes the RefSeq database layer path (`refseq`).
* **`both`**: Executes parallel Ensembl and RefSeq layer paths and merges them at the end.
* **`custom`**: **Standalone offline mode.** Executes the Custom GFF database layer path (`custom`). Bypasses Ensembl/RefSeq network queries entirely; relies strictly on user GFF3/GTF, genome FASTA, UTRScan, RepeatMasker, InterProScan domains, NLS signals, and InterPro-derived GO terms.

#### 3. Custom GFF as a First-Class Independent Database Path
* **No Pre-Merging of Reference GTFs**: A user-provided Custom GFF3/GTF is **NEVER** merged into Ensembl or RefSeq GTFs prior to analysis.
* **Isolated Pipeline Path**: Custom GFF is converted to a standardized custom GTF and processed along its **own isolated database path** (`data/custom/` or `data/mytranscripts/`).
* **Multi-Database Execution**: If a user runs `--database both` AND supplies a custom GFF3, IsoAnnot executes **3 independent parallel paths** (`ensembl`, `refseq`, `custom`) and merges all feature layers at final output synthesis in [`renameFeatures.py`](file:///home/pabloati/Programs/IsoAnnot/IsoAnnot/scripts/renameFeatures.py).

---

## 2. Comprehensive Architectural Overhaul

### A. Total Revamp of CLI & Entry Point ([`isoannot.sh`](file:///home/pabloati/Programs/IsoAnnot/IsoAnnot/isoannot.sh))
`isoannot.sh` supports explicit decoupled arguments:
```bash
./isoannot.sh --input-type mytranscripts --database custom --gff my_species.gff3 --fasta my_genome.fasta --species my_plant
```

---

### B. Independent Layer Path Resolution ([`Snakefile.smk`](file:///home/pabloati/Programs/IsoAnnot/IsoAnnot/config/generic/Snakefile.smk))

Snakemake dynamically resolves active database layer paths as independent wildcard targets (`{db}` = `ensembl` | `refseq` | `custom`):

```python
def get_active_db_paths(wildcards):
    """
    Returns list of active independent database paths:
    - mode 'custom': ['custom']
    - mode 'ensembl_only': ['ensembl'] + (['custom'] if custom GFF provided)
    - mode 'refseq_only': ['refseq'] + (['custom'] if custom GFF provided)
    - mode 'both': ['ensembl', 'refseq'] + (['custom'] if custom GFF provided)
    """
    mode = config.get("database", "custom")
    has_custom_gff = bool(config.get("gff_cdna") or config.get("gtf_cdna"))
    
    paths = []
    if mode == "custom":
        if not has_custom_gff:
            sys.exit("FATAL ERROR: In '--database custom' mode, a custom reference annotation (--gff or --gtf) is MANDATORY.")
        paths.append("custom")
    elif mode == "ensembl_only":
        paths.append("ensembl")
    elif mode == "refseq_only":
        paths.append("refseq")
    elif mode == "both":
        paths.extend(["ensembl", "refseq"])

    if mode != "custom" and has_custom_gff:
        paths.append("custom")

    return paths
```

---

### C. Strict Chromosome Name Validation in Custom Mode

When running in `--database custom --input_type mytranscripts`:
* `ChromosomeMap` compares contig/chromosome names in the query transcript file against the custom reference GFF3 / genome FASTA.
* **Strict Error Assertion**: If **0 chromosome names match** (e.g. transcript file uses `chr1` but reference GFF uses `NC_000001` or `Seq_1`), `ChromosomeMap` raises an immediate fatal `RuntimeError` halting execution before running alignment or SQANTI rules.

---

## 3. Micro-Atomic Order of Implementation (9 Small Steps)

To guarantee zero hallucinations and flawless execution, implementation is deconstructed into 9 small, test-verified steps:

```mermaid
flowchart TD
    S1["Step 1: GFF3-to-GTF Parser Script (gff3_to_gtf.py)"] --> S2["Step 2: GFF3 Converter Unit Tests (test_gff3_parser.py)"]
    S2 --> S3["Step 3: ChromosomeMap Pass-Through & Contig Mismatch Guard"]
    S3 --> S4["Step 4: Chromosome Mismatch Unit Tests (test_chromosome_map.py)"]
    S4 --> S5["Step 5: Revamp CLI Entry Point (isoannot.sh)"]
    S5 --> S6["Step 6: Snakemake Rule Dispatcher & Custom DB Path Resolution"]
    S6 --> S7["Step 7: InterPro-to-GO Term Extraction (parseInterproscanXml.py)"]
    S7 --> S8["Step 8: End-to-End Matrix Integration & Master Layer Merging"]
    S8 --> S9["Step 9: Complete Documentation & User Manual Update"]
```

### Micro-Step Breakdown:

* **Step 1**: Write [`IsoAnnot/scripts/gff3_to_gtf.py`](file:///home/pabloati/Programs/IsoAnnot/IsoAnnot/scripts/gff3_to_gtf.py) to convert GFF3 attributes (`ID=`, `Parent=`, `Name=`) to GTF (`gene_id`, `transcript_id`).
* **Step 2**: Write [`IsoAnnot/tests/test_gff3_parser.py`](file:///home/pabloati/Programs/IsoAnnot/IsoAnnot/tests/test_gff3_parser.py) testing Ensembl, RefSeq, and custom GFF3 conversions. Run `pytest`.
* **Step 3**: Add Pass-Through mode and contig mismatch error assertion (`matched_contigs == 0` $\rightarrow$ `RuntimeError`) to `ChromosomeMap` in [`IsoAnnot.py`](file:///home/pabloati/Programs/IsoAnnot/IsoAnnot/scripts/IsoAnnot.py).
* **Step 4**: Update [`IsoAnnot/tests/test_chromosome_map.py`](file:///home/pabloati/Programs/IsoAnnot/IsoAnnot/tests/test_chromosome_map.py) to test mismatch assertions. Run `pytest`.
* **Step 5**: Overhaul [`isoannot.sh`](file:///home/pabloati/Programs/IsoAnnot/IsoAnnot/isoannot.sh) to parse `--input-type` and `--database` flags with `--gff`/`--gtf`/`--fasta` aliases.
* **Step 6**: Update [`Snakefile.smk`](file:///home/pabloati/Programs/IsoAnnot/IsoAnnot/config/generic/Snakefile.smk) and `Snakefile_mytranscripts.smk` to register `custom` as an independent `{db}` path via `get_active_db_paths()`.
* **Step 7**: Update [`IsoAnnot/scripts/parseInterproscanXml.py`](file:///home/pabloati/Programs/IsoAnnot/IsoAnnot/scripts/parseInterproscanXml.py) to extract `<go-xref id="GO:...">` directly from InterProScan XML.
* **Step 8**: Update [`renameFeatures.py`](file:///home/pabloati/Programs/IsoAnnot/IsoAnnot/scripts/renameFeatures.py) to merge `custom` database path layers alongside `ensembl` and `refseq` in master output synthesis.
* **Step 9**: Document complete implementation details in [`dev/error_fixing_log.md`](file:///home/pabloati/Programs/IsoAnnot/dev/error_fixing_log.md), and update [`README.md`](file:///home/pabloati/Programs/IsoAnnot/README.md) and [`GEMINI.md`](file:///home/pabloati/Programs/IsoAnnot/GEMINI.md) with custom mode user CLI examples.
