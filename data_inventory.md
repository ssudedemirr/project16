# Data Inventory

Versions and limitations of the datasets. Why these cases were chosen is explained in `docs/case_selection.md`. Detailed counts and case information for the EGA data are in the project report, not in this repository. A side-by-side overview of both datasets is in the README, section "Datasets"; the processed CSV files are described in the README, section "Processed Data Files".

## 1. Test Patient (Phenopacket Store)

* **Case ID:** `PMID_37947183_Family_F4_individual_P5`
* **Phenopacket Store release:** `all_phenopackets.zip` from the "latest" release (release tag not recorded); file date 2026-12-11; SHA-256: `d0c70005bb09b87035087516252b6b539fbc0415be7c664b73c9cde7eedf205a` (printed by `main.py`)
* **HPO terms:** 95 (20 present, 75 excluded)
* **Causal variants:** 2 (gene: CRELD1)
* **Genome build:** GRCh38
* **Use:** checks that the pipeline runs; it is not project data. Its outputs are in `data/processed/` and may be committed.

## 2. Test VCF Files (SYNTHETIC FILES, Not Real Sequencing Data)

* `test_causal_only.vcf`: 2 variants → parser testing only
* `test_with_controls.vcf`: causal variants + 5 controls → parser and initial ranking tests
* `test_controls_list.csv`: list of the 5 control variants (marks which rows are controls)
* **Genome build:** GRCh38
* Built from variants reported in public Phenopacket Store records; no real sequencing data.
* Controls are disease-reported variants, not common population variants.
* The number of controls and the random seed are set in `main.py` (`N_CONTROLS`, `SEED`).
* The `.vcf` files are excluded by `.gitignore` (`*.vcf`) and are not in the repository; `main.py` recreates them.

## 3. EGA Data (Controlled Access, NOT in the Repository)

* **Dataset accession:** `EGAD00001008392` (study `EGAS00001005702`; synthetic dataset: public HapMap / Platinum background + spiked-in causative variants)
* **Content used:** three index cases; for each case a gVCF file (one chromosome) and a Phenopacket
* **Genome build:** GRCh37
* **Answer key:** one spiked-in causal variant per case, taken from the dataset documentation, entered by hand into the local case config (`data/raw/ega/configs/<case>_<role>.json`) and saved locally as `reported_variants.csv` in the results folder of the case (`data/processed/ega_runs/<case>_<role>/`)
* **Sample match:** checked against the dataset documentation
* **FILTER column:** no record is marked PASS; all have FILTER `.` (missing, not failed). `filter_missing` is therefore True for all records, and `filter_pass == False` alone must not be used to drop or penalize rows. Only `filter_pass == False` **and** `filter_missing == False` counts as failed. The variant filtering does not use the FILTER column.
* Counts, gene region analysis and further details: see the report.

### Data Handling and Limitations

* The EGA analysis covers three index cases, one chromosome each; it does not represent genome-wide variant analysis, and three cases are a small sample.
* Parent gVCFs are available but not used.
* All EGA-derived tables are saved under `data/processed/ega/` (a single manual run) or `data/processed/ega_runs/<case>_<role>/` (`run_cases.py`) and never committed. The local EGA configs are also excluded from version control.
* The Phenopacket gene list and the answer key from the dataset documentation can disagree; the documentation is used (see `docs/case_selection.md`).
* Controlled-access data are not redistributed (see the README, section "Data & Scope Notes").

## 4. Annotation Sources (public, queried online)

Always matched to the genome build of the dataset. Dataset release and query date are written to `annotated_variants_provenance.json` next to each `annotated_variants.csv`.

| Source | GRCh37 (EGA) | GRCh38 (test patient) |
|---|---|---|
| Ensembl VEP REST | `grch37.rest.ensembl.org` | `rest.ensembl.org` |
| gnomAD GraphQL API | `gnomad_r2_1` | `gnomad_r4` |
| ClinVar (NCBI E-utilities) | same source for both builds | same source for both builds |

* Missing annotations stay NA (never 0 or "benign"). `gnomad_af` NA means "not in gnomAD".
* Failed API requests (e.g. HTTP 429) are retried; `gnomad_api_errors` in `candidate_variants_filter_summary.csv` must be 0 before a result is used.

## 5. HPO Files (public)

* **Release:** 2026-12-09
* **Files** (in `data/raw/`, excluded by `.gitignore`): `hp.obo` and `phenotype_to_genes.txt` (needed); `genes_to_disease.txt` and `phenotype.hpoa` (optional, disease information only, not used in any score)
* `main.py` downloads missing files automatically (about 60 MB, once; switch `HPO_DOWNLOAD`). If a needed file is missing, the HPO step is skipped and the pipeline continues.# Data Inventory

Versions and limitations of the datasets. Why these cases were chosen is explained in `docs/case_selection.md`. Detailed counts and case information for the EGA data are in the project report, not in this repository. A side-by-side overview of both datasets is in the README, section "Datasets"; the processed CSV files are described in the README, section "Processed Data Files".

## 1. Test Patient (Phenopacket Store)

* **Case ID:** `PMID_37947183_Family_F4_individual_P5`
* **Phenopacket Store release:** `all_phenopackets.zip` from the "latest" release (release tag not recorded); file date 2026-12-11; SHA-256: `d0c70005bb09b87035087516252b6b539fbc0415be7c664b73c9cde7eedf205a` (printed by `main.py`)
* **HPO terms:** 95 (20 present, 75 excluded)
* **Causal variants:** 2 (gene: CRELD1)
* **Genome build:** GRCh38
* **Use:** checks that the pipeline runs; it is not project data. Its outputs are in `data/processed/` and may be committed.

## 2. Test VCF Files (SYNTHETIC FILES, Not Real Sequencing Data)

* `test_causal_only.vcf`: 2 variants → parser testing only
* `test_with_controls.vcf`: causal variants + 5 controls → parser and initial ranking tests
* `test_controls_list.csv`: list of the 5 control variants (marks which rows are controls)
* **Genome build:** GRCh38
* Built from variants reported in public Phenopacket Store records; no real sequencing data.
* Controls are disease-reported variants, not common population variants.
* The number of controls and the random seed are set in `main.py` (`N_CONTROLS`, `SEED`).
* The `.vcf` files are excluded by `.gitignore` (`*.vcf`) and are not in the repository; `main.py` recreates them.

## 3. EGA Data (Controlled Access, NOT in the Repository)

* **Dataset accession:** `EGAD00001008392` (study `EGAS00001005702`; synthetic dataset: public HapMap / Platinum background + spiked-in causative variants)
* **Content used:** three index cases; for each case a gVCF file (one chromosome) and a Phenopacket
* **Genome build:** GRCh37
* **Answer key:** one spiked-in causal variant per case, taken from the dataset documentation, entered by hand into the local case config (`data/raw/ega/configs/<case>_<role>.json`) and saved locally as `reported_variants.csv` in the results folder of the case (`data/processed/ega_runs/<case>_<role>/`)
* **Sample match:** checked against the dataset documentation
* **FILTER column:** no record is marked PASS; all have FILTER `.` (missing, not failed). `filter_missing` is therefore True for all records, and `filter_pass == False` alone must not be used to drop or penalize rows. Only `filter_pass == False` **and** `filter_missing == False` counts as failed. The variant filtering does not use the FILTER column.
* Counts, gene region analysis and further details: see the report.

### Data Handling and Limitations

* The EGA analysis covers three index cases, one chromosome each; it does not represent genome-wide variant analysis, and three cases are a small sample.
* Parent gVCFs are available but not used.
* All EGA-derived tables are saved under `data/processed/ega/` (a single manual run) or `data/processed/ega_runs/<case>_<role>/` (`run_cases.py`) and never committed. The local EGA configs are also excluded from version control.
* The Phenopacket gene list and the answer key from the dataset documentation can disagree; the documentation is used (see `docs/case_selection.md`).
* Controlled-access data are not redistributed (see the README, section "Data & Scope Notes").

## 4. Annotation Sources (public, queried online)

Always matched to the genome build of the dataset. Dataset release and query date are written to `annotated_variants_provenance.json` next to each `annotated_variants.csv`.

| Source | GRCh37 (EGA) | GRCh38 (test patient) |
|---|---|---|
| Ensembl VEP REST | `grch37.rest.ensembl.org` | `rest.ensembl.org` |
| gnomAD GraphQL API | `gnomad_r2_1` | `gnomad_r4` |
| ClinVar (NCBI E-utilities) | same source for both builds | same source for both builds |

* Missing annotations stay NA (never 0 or "benign"). `gnomad_af` NA means "not in gnomAD".
* Failed API requests (e.g. HTTP 429) are retried; `gnomad_api_errors` in `candidate_variants_filter_summary.csv` must be 0 before a result is used.

## 5. HPO Files (public)

* **Release:** 2026-12-09
* **Files** (in `data/raw/`, excluded by `.gitignore`): `hp.obo` and `phenotype_to_genes.txt` (needed); `genes_to_disease.txt` and `phenotype.hpoa` (optional, disease information only, not used in any score)
* `main.py` downloads missing files automatically (about 60 MB, once; switch `HPO_DOWNLOAD`). If a needed file is missing, the HPO step is skipped and the pipeline continues.
