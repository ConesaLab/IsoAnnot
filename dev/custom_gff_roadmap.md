# IsoAnnot - Custom GFF Database Support Roadmap (`mytranscripts` mode)

> **Branch**: `dev-custom_gtf`  
> **Target Feature**: Enable users to supply custom GFF/GFF3 reference files (`--config gff_cdna=file.gff3` / `--gff`) in `mytranscripts` mode alongside GTF/FASTA inputs.

---

## 1. Objectives & Challenge Analysis

### The Challenge
Existing tools in IsoAnnot (SQANTI3, `referenceSQANTI.py`, `layer_exons.py`, `transcript2reference.py`) expect standard **GTF format** (where column 9 contains `gene_id "GENE1"; transcript_id "TX1";`).

**GFF3 format** differs significantly:
* Uses key-value pairs joined by equals signs: `ID=transcript:TX1;Parent=gene:GENE1;Name=FOO`.
* Feature types use `mRNA`, `transcript`, `exon`, `CDS`.
* Attributes frequently contain prefixes like `gene:`, `transcript:`, `rna-`.

### Objectives
1. **Seamless GFF/GFF3 Input**: Allow users to pass custom `.gff` or `.gff3` files via `--config gff_cdna=myannotation.gff3` or CLI flags in `isoannot.sh`.
2. **Format Detection & Transparent Conversion**: Auto-detect GFF3 format (`##gff-version 3` or `=` attribute syntax) and convert it to standardized GTF format.
3. **Prefix Cleaning & Attribute Normalization**: Strip prefixes (`gene:`, `transcript:`, `rna-`) and extract canonical `gene_id` and `transcript_id`.
4. **Comprehensive Unit Testing**: Provide a dedicated test suite (`IsoAnnot/tests/test_gff3_parser.py`) verifying conversion accuracy across Ensembl GFF3, NCBI RefSeq GFF3, and custom de novo GFF3 files.

---

## 2. Implementation Roadmap

```mermaid
flowchart TD
    A["User Inputs Custom GFF3 (--config gff_cdna=custom.gff3)"] --> B["1. Format Auto-Detection (Header / Col 9 inspection)"]
    B --> C["2. GFF3 to Standardized GTF Normalization (gff3_to_gtf.py)"]
    C --> D["3. Snakemake Integration (Snakefile_mytranscripts.smk)"]
    D --> E["4. Downstream Pipeline Execution (SQANTI, Layering, Reference Mapping)"]
    E --> F["5. Unit Test Suite Verification (test_gff3_parser.py)"]
```

---

### Step 1: Format Detection & Conversion Module ([`IsoAnnot/scripts/gff3_to_gtf.py`](file:///home/pabloati/Programs/IsoAnnot/IsoAnnot/scripts/gff3_to_gtf.py))

Create a dedicated Python script `gff3_to_gtf.py` and `GFF3Parser` class in [`IsoAnnot/scripts/IsoAnnot.py`](file:///home/pabloati/Programs/IsoAnnot/IsoAnnot/scripts/IsoAnnot.py):

* **Attribute Normalization**:
  * Extract `ID` or `transcript_id` $\rightarrow$ GTF `transcript_id "..."`.
  * Extract `Parent` or `gene_id` $\rightarrow$ GTF `gene_id "..."`.
  * Extract `Name` or `gene_name` $\rightarrow$ GTF `gene_name "..."`.
* **Prefix Stripping**: Clean `gene:AT1G01010` $\rightarrow$ `AT1G01010`, `transcript:AT1G01010.1` $\rightarrow$ `AT1G01010.1`, `rna-NM_001` $\rightarrow$ `NM_001`.
* **Feature Remapping**: Map `mRNA` / `biological_region` $\rightarrow$ `transcript`.

---

### Step 2: Update CLI & Snakemake Configuration

1. **`isoannot.sh`**:
   * Add support for `--gff <file.gff3>` parameter.
2. **`IsoAnnot/config/generic/Snakefile_mytranscripts.smk`**:
   * Update `select_user_cdna` to recognize `.gff` / `.gff3` extensions and `gff_cdna` configuration keys.
   * Add a rule `convert_custom_gff_to_gtf`:
     ```python
     rule convert_custom_gff_to_gtf:
         input:
             gff = select_user_gff
         output:
             gtf = os.path.join(path_output, "data", prefix, "config", "custom_converted.gtf")
         shell:
             "scripts/gff3_to_gtf.py --input_gff {input.gff} --output_gtf {output.gtf}"
     ```

---

### Step 3: Unit Testing & Fixture Development ([`IsoAnnot/tests/test_gff3_parser.py`](file:///home/pabloati/Programs/IsoAnnot/IsoAnnot/tests/test_gff3_parser.py))

Implement unit tests with synthetic GFF3 samples testing:
1. Standard Ensembl GFF3 attributes (`ID=transcript:...;Parent=gene:...`).
2. NCBI RefSeq GFF3 attributes (`ID=rna-...;Parent=gene-...`).
3. Custom de novo GFF3 attributes without prefixes (`ID=tx1;Parent=gene1`).
4. Output GTF validity (parsing result with `gffread` / Python GTF parsers).

---

### Step 4: Documentation Update ([`dev/error_fixing_log.md`](file:///home/pabloati/Programs/IsoAnnot/dev/error_fixing_log.md))

Document the GFF3 conversion logic, Snakemake rule additions, and user instructions for custom GFF usage in `mytranscripts` mode.
