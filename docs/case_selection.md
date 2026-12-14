# Case selection

Only two cases are used in this project; the full datasets are not in this repository.
This file explains briefly why these cases were chosen. Detailed case information for the EGA data is in the project report.
Reproduce the checks with `modules/select_cases.py` (run from the project root, see below).
Versions and limitations of the data are in `data_inventory.md`.

## 1. Phenopacket Store (public) - parser and first ranking test

* **Selected:** `PMID_37947183_Family_F4_individual_P5` (gene: CRELD1)
* **How it was chosen:** as a practical test case, not as a unique one. We wanted a patient with **two causal variants in one gene** (e.g. compound heterozygous), so that the parser and the ranking are tested with more than one causal variant.
* **What was verified:** `modules/select_cases.py` was run on the full archive (10,377 cases).
  * 9,300 cases report 1 variant, 1,077 cases report 2 variants, no case reports more.
  * The selected case is one of the 1,077 two-variant cases. In the printed list, each of these cases names a single gene.
* **Limitation:** many other cases would have been equally suitable (17 cases from the same publication alone, PMID 37947183, all CRELD1). Results on one case do not show general performance.
* **Command:**
  ```bash
  python -m modules.select_cases store data/raw/all_phenopackets.zip
  ```

## 2. EGA (controlled access, NOT in this repository) - real file format, variant-level check

* **Dataset:** `EGAD00001008392`, a **synthetic** dataset: public HapMap / Illumina Platinum background with real causative variants spiked in to match each case's phenotype (dataset documentation).
* **Selected:** one index case.
* **Answer key:** the dataset documentation names the spiked-in causative variant of each case. It is saved locally as `data/processed/ega/reported_variants.csv` (never committed).

### Why this case

1. **A variant-level answer key exists.** The exact causative variant is documented and was verified in the data, so the ranking can later be evaluated as "at which rank is the spiked-in variant?".
2. **Simple target:** a single homozygous variant, a clear first evaluation.
3. **Phenotype available:** the index-case Phenopacket has HPO terms, needed for the phenotype-based scoring.

### Phenopacket / documentation discrepancy

The gene listed in the Phenopacket differs from the gene in the dataset documentation, and the documentation does not explain the difference. We checked the data instead of choosing by assumption: the documented variant is present in the gVCF with the expected genotype, and the parser reads it correctly. The documentation is therefore used as the answer key, and the Phenopacket gene list is only kept for reference (`known_genes.csv`). Details are in the report.

### Scope of the checks

* The index-case Phenopackets were read. Parent Phenopackets were not systematically checked; the `ega` command below also lists them, so this can be done with EGA access.
* Variant analysis: one index case, one chromosome.Parent gVCFs are available but not used in this project.
* **Command (only for people with EGA access):**
  ```bash
  python -m modules.select_cases ega data/raw/ega
  ```

pyEGA3 saves each file in its own folder under `data/raw/ega/`. `main.py` finds the files by name, so folder names do not matter.
