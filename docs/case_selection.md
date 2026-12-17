# Case selection

Only two datasets are used in this project: one public test patient and three EGA index cases. The full datasets are not in this repository.
This file explains briefly why these cases were chosen. Detailed case information for the EGA data is in the project report.
Reproduce the checks with `modules/select_cases.py` (run from the project root, see below).
Versions and limitations of the data are in [`data_inventory.md`](../data_inventory.md). A side-by-side overview of both datasets is in the README, section "Datasets".

## 1. Phenopacket Store (public) - parser and first ranking test

* **Selected:** `PMID_37947183_Family_F4_individual_P5` (gene: CRELD1)
* **Purpose:** this patient only checks that the pipeline runs end to end (parser, filtering, annotation, HPO similarity, scoring). It is a test case, not project data.
* **How it was chosen:** as a practical test case, not as a unique one. We wanted a patient with **two causal variants in one gene** (e.g. compound heterozygous), so that the parser and the ranking are tested with more than one causal variant.
* **Evaluation:** causal variants vs. control variants (`is_causal` is used only for evaluation, never as a scoring feature).
* **What was verified:** `modules/select_cases.py` was run on the full archive (10,377 cases).
  * 9,300 cases report 1 variant, 1,077 cases report 2 variants, no case reports more.
  * The selected case is one of the 1,077 two-variant cases. In the printed list, each of these cases names a single gene.
* **Limitation:** many other cases would have been equally suitable (17 cases from the same publication alone, PMID 37947183, all CRELD1). Results on one case do not show general performance.
* **Output:** because the data are public, the outputs of this patient can be committed as an example of the pipeline output.
* **Command:**
  ```bash
  python -m modules.select_cases store data/raw/all_phenopackets.zip
  ```

## 2. EGA (controlled access, NOT in this repository) - real file format, variant-level check

* **Dataset:** `EGAD00001008392`, a **synthetic** dataset: public HapMap / Illumina Platinum background with real causative variants spiked in to match each case's phenotype (dataset documentation).
* **Selected:** three index cases (role `IC`).
* **Answer key:** the dataset documentation names the spiked-in causative variant of each case. It is entered by hand into a local config file (`data/raw/ega/configs/<case>_<role>.json`; it is not derived from the data) and saved locally as `reported_variants.csv` in the results folder of each case (`data/processed/ega_runs/<case>_<role>/`; a single manual run uses `data/processed/ega/`). These files are never committed.

### Why these cases

1. **A variant-level answer key exists.** The exact causative variant of each case is documented, so the ranking can be evaluated as "at which rank is the spiked-in variant?" (`run_scoring.py` prints this rank for every case).
2. **Simple target:** one spiked-in causal variant per case, a clear first evaluation. The genotype of each case is part of its answer key.
3. **Phenotype available:** each index-case Phenopacket has HPO terms, needed for the phenotype-based scoring.

### Phenopacket / documentation discrepancy

The gene listed in the Phenopacket can differ from the gene in the dataset documentation, and the documentation does not explain the difference. We checked the data instead of choosing by assumption: the documented variant is present in the gVCF with the expected genotype, and the parser reads it correctly. The documentation is therefore used as the answer key, and the Phenopacket gene list is only kept for reference (`known_genes.csv`). Per-case details are in the report.

### Scope of the checks

* The index-case Phenopackets were read. Parent Phenopackets were not systematically checked; the `ega` command below also lists them, so this can be done with EGA access.
* Variant analysis: three index cases, one chromosome per case. Parent gVCFs are available but not used in this project.
* Three cases are still a small sample; results do not show general performance.
* **Commands (only for people with EGA access):**
  ```bash
  python -m modules.select_cases ega data/raw/ega
  python run_cases.py --init    # writes one config template per case
  python run_cases.py           # runs every case that is not finished yet
  ```

pyEGA3 saves each file in its own folder under `data/raw/ega/`. `main.py` finds the files by name, so folder names do not matter.
For the case configs, the per-case result folders and the restart rules of `run_cases.py`, see the README, section "Running several EGA cases".
