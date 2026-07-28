# IsoAnnot - Codebase Deep Mapping & Contract Registry Plan

> **Goal**: Conduct a rigorous, sequential audit of every script, Snakemake rule, and data contract in IsoAnnot. Store the findings in a persistent reference file ([`dev/codebase_map_and_contract_registry.md`](file:///home/pabloati/Programs/IsoAnnot/dev/codebase_map_and_contract_registry.md)) to prevent hidden hardcoded bugs and contract breaks during future refactoring.

---

## 1. Why This Is Necessary (Honest Assessment)

IsoAnnot contains 27+ Python scripts and 30+ Snakemake rules built over time with implicit assumptions (e.g. expecting `ensembl` file paths, hardcoding `leading_db="ensembl"`, or assuming specific GTF column schemas).

Without a complete registry:
* Ad-hoc edits in one rule break downstream scripts without immediate syntax errors.
* Implicit defaults (like hardcoded Ensembl database names) hide until non-standard modes (`refseq`, `custom`, novel plant species) are executed.
* Refactoring parameter names in a script leaves outdated CLI flags in Snakemake rules.

---

## 2. Sequential Analysis Strategy (5 Phases)

We will analyze the codebase in 5 sequential phases. For every single script and rule, we will inspect the actual source code and document:

1. **CLI Flag & Parameter Schema**: Exact arguments accepted, defaults, and type hints.
2. **Implicit Assumptions / Hardcoded Fallbacks**: Hardcoded strings, default paths, database names, or species assumptions.
3. **Data Inputs & Formats**: Expected file formats (GTF, GFF3, FASTA, TSV, JSON) and column structures.
4. **Data Outputs & Contracts**: Exact files produced, header lines, key attribute names.
5. **Caller & Consumer Mapping**: Which Snakemake rule invokes the script and which downstream scripts consume its output.

```mermaid
flowchart TD
    P1["Phase 1: Entry Points & Snakemake Rule Graph (isoannot.sh, Snakefile.smk)"] --> P2["Phase 2: Core Utility Modules (IsoAnnot.py, gff3_to_gtf.py, check_chromosomes.py)"]
    P2 --> P3["Phase 3: Core Pipeline & SQANTI Interface (referenceSQANTI, transcript2reference, parse_protein_db)"]
    P3 --> P4["Phase 4: Feature Layer Scripts (layer_exons, layer_go, layer_reactome, layer_interpro, layer_nls)"]
    P4 --> P5["Phase 5: Master Integration & Renaming (renameFeatures, parseInterproscanXml)"]
    P5 --> REGISTRY["Persistent Output: dev/codebase_map_and_contract_registry.md"]
```

---

## 3. Detailed Scope of Each Phase

### Phase 1: Entry Points & Workflow Orchestration
* [`IsoAnnot/isoannot.sh`](file:///home/pabloati/Programs/IsoAnnot/IsoAnnot/isoannot.sh) (CLI argument parsing, path resolution, legacy backward compatibility)
* [`IsoAnnot/config/generic/Snakefile.smk`](file:///home/pabloati/Programs/IsoAnnot/IsoAnnot/config/generic/Snakefile.smk) (Master rule dependency graph, helper functions, input selectors)
* [`IsoAnnot/config/generic/Snakefile_mytranscripts.smk`](file:///home/pabloati/Programs/IsoAnnot/IsoAnnot/config/generic/Snakefile_mytranscripts.smk) (Custom mode dispatcher and rule overrides)

### Phase 2: Core Utility Modules
* [`IsoAnnot/scripts/IsoAnnot.py`](file:///home/pabloati/Programs/IsoAnnot/IsoAnnot/scripts/IsoAnnot.py) (`ChromosomeMap`, `query_biomart_with_retry`, `merge_fasta_dicts`)
* [`IsoAnnot/scripts/gff3_to_gtf.py`](file:///home/pabloati/Programs/IsoAnnot/IsoAnnot/scripts/gff3_to_gtf.py) (Attribute parsing, prefix stripping)
* [`IsoAnnot/scripts/check_chromosomes.py`](file:///home/pabloati/Programs/IsoAnnot/IsoAnnot/scripts/check_chromosomes.py) (Header checking & contig cross-validation)
* [`IsoAnnot/scripts/t2goAnnotationFile.py`](file:///home/pabloati/Programs/IsoAnnot/IsoAnnot/scripts/t2goAnnotationFile.py) (Transcript-to-GO mapping)

### Phase 3: Primary Processing & SQANTI Integration
* [`IsoAnnot/scripts/referenceSQANTI.py`](file:///home/pabloati/Programs/IsoAnnot/IsoAnnot/scripts/referenceSQANTI.py)
* [`IsoAnnot/scripts/transcript2reference.py`](file:///home/pabloati/Programs/IsoAnnot/IsoAnnot/scripts/transcript2reference.py)
* [`IsoAnnot/scripts/parse_protein_databases.py`](file:///home/pabloati/Programs/IsoAnnot/IsoAnnot/scripts/parse_protein_databases.py)
* [`IsoAnnot/scripts/uniprotPhosphosite_genomicCoordinates.py`](file:///home/pabloati/Programs/IsoAnnot/IsoAnnot/scripts/uniprotPhosphosite_genomicCoordinates.py)
* [`IsoAnnot/scripts/uniprotPhosphosite_annotation.py`](file:///home/pabloati/Programs/IsoAnnot/IsoAnnot/scripts/uniprotPhosphosite_annotation.py)

### Phase 4: Feature Layer Generation Scripts
* `layer_exons.py`, `layer_junctions.py`
* `layer_go.py`, `layer_reactome.py`
* `layer_utrscan.py`, `layer_repeatmasker.py`
* `layer_interproscan.py`, `layer_nls.py`, `layer_nmd.py`
* `filter_mirna_bs.py`, `mirna_bs_genomic_coord.py`, `get_mirna_bs_annotation.py`

### Phase 5: Master Layer Merging & Formatting
* [`IsoAnnot/scripts/renameFeatures.py`](file:///home/pabloati/Programs/IsoAnnot/IsoAnnot/scripts/renameFeatures.py) (Feature relabeling & `PosType` assignment)
* [`IsoAnnot/scripts/parseInterproscanXml.py`](file:///home/pabloati/Programs/IsoAnnot/IsoAnnot/scripts/parseInterproscanXml.py)
* `nls_filter.py`, `parse_nls.py`, `expand_nls_annotation.py`

---

## 4. Persistent Registry Schema ([`dev/codebase_map_and_contract_registry.md`](file:///home/pabloati/Programs/IsoAnnot/dev/codebase_map_and_contract_registry.md))

The persistent registry file will contain a structured entry for every script/rule formatted as follows:

```markdown
### Script: `IsoAnnot/scripts/example_script.py`
* **Purpose**: Summary of script responsibility.
* **Invoked By (Rule)**: `rule example_rule` in `Snakefile.smk`
* **CLI Parameters**:
  - `--input` (required): Input GTF file path
  - `--leading_db` (default: "ensembl"): Leading database for chromosome mapping
* **Inputs & Expected Formats**: Input GTF with 9-column standard attributes.
* **Outputs & Format**: Output TSV with columns `[transcript_id, feature, start, end]`.
* **Consumers (Downstream Rules)**: `rule downstream_rule` via output `{path_output}/...`
* **Hardcoded Assumptions / Risk Audit**:
  - [x] Checks `leading_db` dynamically.
  - [!] Assumes `gene_id` attribute exists in column 9 (handled by `gff3_to_gtf.py`).
```

---

## 5. Mandatory Operating Rule for Future Development

Once [`dev/codebase_map_and_contract_registry.md`](file:///home/pabloati/Programs/IsoAnnot/dev/codebase_map_and_contract_registry.md) is compiled:
> **Strict Directive**: Prior to modifying any rule or script in the future, the agent MUST read `dev/codebase_map_and_contract_registry.md` to trace all upstream producers and downstream consumers of the target component.
