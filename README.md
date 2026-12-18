# Automated Multi-Evidence Mathematical Prioritization of Genetic Variants in Rare Diseases
A reproducible Python pipeline that prioritizes and ranks candidate genetic variants from rare disease VCF/gVCF and
Phenopacket data by combining multi-source evidence from **Ensembl VEP**, **gnomAD**, **ClinVar**, and **Human Phenotype Ontology (HPO)**.
 
## Status
 
| Part | Status |
|---|---|
| Module 1: data preparation and variant filtering (`main.py`, `modules/data_loader.py`, `modules/variant_filter.py`) | Done |
| Module 2: variant annotation (`modules/variant_annotation.py`, `ensembl_annotation.py`, `gnomad_annotation.py`, `clinvar_annotation.py`, `api_utils.py`) | Done |
| Module 3: HPO phenotype similarity (`modules/phenotype_*.py`, `hpo_parser.py`) | Done |
| Module 4a: Scoring and ranking (`modules/scoring.py`, `tests/test_scoring.py`) | Done |
| Module 4b: Sensitivity analysis (`modules/sensitivity_analysis.py`, `tests/test_sensitivity.py`) | Done |
| Module 5: Visualization and results (`modules/visualization.py`, `tests/test_visualization.py`) | Done |
 
## Project Structure
 
- `main.py`: entry point: runs Module 1 (data preparation, variant filtering), Module 2 (annotation), Module 3 (HPO similarity) and Module 4a (scoring and ranking) in order
- `run_cases.py`: runs `main.py` once per EGA case and stores each result in its own folder (see "Running several EGA cases")
- `run_scoring.py`: re-runs only the scoring step for the EGA case folders (writes `ranked_variants_new.csv` and `ranked_variants_alpha0.csv`) and prints the rank of the answer-key variant (see "Module 4a: Scoring, ranking")
- `modules/vcf_parser.py`: VCF/gVCF reading, genome-build detection, QC tables, test-VCF writing
- `modules/phenotype_parser.py`: Phenopacket parsing (HPO terms, reported variants, diseases, genes)
- `modules/data_loader.py`: folders, test data, EGA data, answer key check, output check
- `modules/variant_filter.py`: variant filtering (last step of Module 1): reduces the variant table to a small candidate set
- `modules/load_data.py`: reads the processed CSV files (`load_data("test")` / `load_data("ega")`); the other parts use it as their input
- `modules/select_cases.py`: reproduces how the test cases were chosen (counts and gene symbols only)
- `modules/variant_annotation.py`, `ensembl_annotation.py`, `gnomad_annotation.py`, `clinvar_annotation.py`, `api_utils.py`: Module 2, variant annotation (Ensembl VEP, gnomAD, ClinVar), described in `docs/annotation.md`
- `modules/gene_phenotype_mapping.py`, `hpo_parser.py`, `phenotype_jaccard.py`, `phenotype_ic_similarity.py`, `phenotype_analysis.py`: Module 3, HPO phenotype similarity (Jaccard, Resnik and a p-value), described in `docs/phenotype_similarity.md`
- `modules/validate_phenotype_scores.py`, `summarize_validation.py`: test of the HPO scores on known Phenopacket Store cases (results in `results/benchmark/` and `docs/phenotype_similarity.md`, section 6; the input zip and the per-case file are not stored in git)
- `modules/phenotype_example.py`: prints the worked examples of `docs/phenotype_similarity.md` (sections 3 and 5)
- `modules/scoring.py`: Module 4a, weighted score and ranking
- `modules/sensitivity_analysis.py`: Module 4b, stability of the ranking under different weights
- `ega_config_example.json`: template of a local EGA config (see "How to Run")
- `notebooks/module2_annotation_demo.ipynb`: demo of the Module 2 annotation on the public test patient
- `tests/`: unit tests (`python -m pytest tests -v`); `tests/smoke_test_live.py` is a live check that needs internet; `tests/check_summarize_validation.py` (Module 3 benchmark summary) and `tests/check_visualization_outputs.py` (Module 5 outputs against their input files) are simple PASS/FAIL checks, run directly (for example `python tests/check_summarize_validation.py`)
- `docs/case_selection.md`: why these cases were chosen and how this was checked
- `docs/annotation.md`: how the Module 2 annotation works (sources, matching, missing data)
- `docs/phenotype_similarity.md`: how the HPO similarity works (columns, terms in plain words, method, test on known cases, limits)
- `data_inventory.md`: dataset versions, counts, and limitations
- `.gitignore`: excludes controlled-access EGA files, the local EGA configs, per-case EGA results (`data/processed/ega_runs/`), VCF/gVCF files, and patient-level records
- `data/`, `results/`: pipeline data and outputs
 
## Datasets
 
| | Test patient | EGA cases |
|---|---|---|
| Source | Phenopacket Store (public; Danis et al., 2025) | EGA (controlled access, `EGAD00001008392`, synthetic|
| Genome build | GRCh38 | GRCh37 |
| Cases | 1 patient (CRELD1, 2 causal variants) | 3 index cases (`case1`, `case2`, `case4`) |
| Causal variant | 2 variants in CRELD1 | 1 spiked-in causal variant per case (see report) |
| Answer key | Phenopacket Store record | Dataset documentation |
| Evaluation | Causal variants vs. control variants | Variant-level: rank of the spiked-in variant |
| Scope | whole test VCF | one chromosome per case (see report) |
 
Annotation sources must always match the genome build of the dataset.
 
## How to Run
 
1. Install Python 3 and the packages: `pip install -r requirements.txt` (`pandas`, `numpy`, `requests`, `scipy`, `matplotlib`, `tabulate`, `pytest`).
2. Run the pipeline from the project root:
   ```bash
   python main.py
   ```
   The test data is downloaded automatically (internet needed for the Phenopacket Store archive, the Ensembl gene lookup and the annotation APIs). Settings are at the top of `main.py`:
 
   | Setting | Step | Meaning |
   |---|---|---|
   | `RUN_TEST_DATA`, `RUN_EGA` | 2-7 | prepare the test data / the EGA data |
   | `N_CONTROLS`, `SEED` | 2-5 | number of control variants and random seed |
   | `RUN_FILTER`, `FILTER_EGA` | 9 | variant filtering (EGA takes hours, off by default) |
   | `RUN_ANNOTATION`, `ANNOTATE_EGA` | 10 | Module 2 annotation |
   | `RUN_HPO`, `HPO_EGA`, `HPO_DOWNLOAD` | 11 | Module 3 HPO similarity, download of missing HPO files |
   | `RUN_SCORING`, `COVERAGE_ALPHA` | 12 | Module 4a scoring; missing-evidence penalty (0 = off, 0.5 = used for the final ranking); the ranking without penalty is also written to `ranked_variants_alpha0.csv`, for comparison |
 
   The EGA scoring step uses the same switch as the HPO step (`HPO_EGA`).
   `main.py` runs Modules 1 to 4a. Module 4b and Module 5 are run after it, in this order (see their sections below):
   ```bash
   python main.py                          # Modules 1-4a (test patient; EGA if the files are there)
   python run_scoring.py                   # EGA case folders only: Module 4a again for every case
   python -m modules.sensitivity_analysis  # Module 4b (test patient; EGA: one call per case, see below)
   python -m modules.visualization         # Module 5
   ```
3. **EGA data (optional):** the files are searched under `data/raw/ega/`. To use another folder, set the environment variable `EGA_DIR`. Without EGA files, the EGA steps are skipped.
4. **EGA config:** the EGA case, its answer key and a gene-region fallback are **not stored in the code**. They are read from a local JSON config (default folder `data/raw/ega/`; the file is chosen with the environment variable `EGA_CONFIG`). Copy `ega_config_example.json`, rename it and fill in your case. Config files are in `.gitignore` and must never be committed or shared. For several cases see the next section.
5. **EGA variant filtering:** set `FILTER_EGA = True` in `main.py`. It sends many variants to VEP and gnomAD and takes hours, so it is off by default. The filtering can also be run alone: `python -m modules.variant_filter` (settings at the top of `modules/variant_filter.py`).
6. Tests:
   ```bash
   python -m pytest tests -v
   ```
7. Case-selection checks (optional):
   ```bash
   python -m modules.select_cases store data/raw/all_phenopackets.zip
   python -m modules.select_cases ega data/raw/ega     # EGA access only
   ```
 
### Running several EGA cases
 
`run_cases.py` runs `main.py` once per EGA case and keeps every result.
 
```bash
python run_cases.py --init    # writes one config template per case (never overwrites)
python run_cases.py           # runs every case that is not finished yet
```
 
- The configs are written to `data/raw/ega/configs/<case>_<role>.json`. Fill in the answer key (gene, chromosome, position, reference and alternate allele, genotype) by hand from the dataset documentation; do not derive it from the data. Cases with an unfilled config are skipped.
- `FILTER_EGA = True` must be set in `main.py` first, otherwise there is no `candidate_variants.csv` and the later steps are skipped.
- `main.py` always writes to `data/processed/ega/`. After a successful run this folder is **moved** to `data/processed/ega_runs/<case>_<role>/`, so the next case starts clean. A non-empty `data/processed/ega/` at the first start is treated as the earlier manual `case4` run and moved once to `ega_runs/case4_IC`.
- Finished cases (folder exists in `ega_runs/`) are skipped, so the script can be started again after an error or an interrupted run.
- Safety marker: `ega_runs/.current_run` is written before a case starts and removed after the move. If it still exists at the next start, the last run failed or was interrupted and the script stops until the incomplete output is deleted.
- `data/processed/ega_runs/` is in `.gitignore` and must never be committed.
 
## Variant Filtering
 
Reduces the variant table with general rules. It does not score or rank. Order: (1) drop missing genotypes and rows without an ALT allele; (2) Ensembl VEP: keep protein-relevant consequences; (3) gnomAD: keep allele frequency <= 1 % or absent; (4) ClinVar: annotation only. The filtering reuses the Module 2 annotation functions (VEP, gnomAD, ClinVar); the output of Module 2 itself is `annotated_variants.csv`.
 
- The answer key is never used to filter, only to log whether the answer variant is still present after each step.
- **Requires the Module 2 files.** `modules/variant_filter.py` imports `api_utils.py`, `ensembl_annotation.py`, `gnomad_annotation.py`, `clinvar_annotation.py` and `variant_annotation.py`.
- Variants absent from gnomAD and variants where VEP failed are kept (flagged), not dropped. The `FILTER` column is not used.
- Thresholds (`MAX_AF`, `KEEP_CONSEQUENCES`) are at the top of `modules/variant_filter.py`.
- Failed gnomAD requests (e.g. HTTP 429) are retried; the summary column `gnomad_api_errors` must be 0 before the result is used. Check `vep_status` and `clinvar_status` for `api_error` as well.
- If a finished result still has failed gnomAD rows, a second run repairs only those rows; `--force` (or `FORCE_RERUN = True`) filters from scratch.
- Limits: non-coding variants are dropped; multi-allelic records are split per ALT allele but the genotype is not split. Numbers for the EGA cases are in the report.
  
## Module 2: Variant Annotation
 
Adds evidence from three public databases to every candidate variant. It does not filter, score or rank. Run as Step 10 of `main.py` (switches `RUN_ANNOTATION`, `ANNOTATE_EGA`) or alone with `python -m modules.variant_annotation`.
 
- **Input:** `candidate_variants.csv` from the variant filtering (test: `data/processed/`, EGA: `data/processed/ega/`). The first annotation columns added by the filter are removed and queried again, so every output row comes from one query run.
- **Output:** `annotated_variants.csv` and `annotated_variants_provenance.json` (API, dataset release and query date), written next to the input. EGA output stays in `data/processed/ega/` and is never committed.
- **Sources** (always matched to the genome build of the dataset):
  - Ensembl VEP REST: gene, transcript, consequence, impact, SIFT, PolyPhen (GRCh37: `grch37.rest.ensembl.org`, GRCh38: `rest.ensembl.org`)
  - gnomAD GraphQL API: allele frequency, popmax AF, per-population AF (GRCh37: `gnomad_r2_1`, GRCh38: `gnomad_r4`)
  - ClinVar via NCBI E-utilities: clinical significance, review status, stars, conditions
- **Matching:** exact chromosome, position, REF and ALT; multi-allelic records are split into one row per ALT allele; a `chr` prefix is removed. Only these four values are sent to the APIs, never sample IDs or genotypes.
- **Missing data:** missing annotations stay NA (never 0 or "benign"). `missing_data_flag` is True when anything is missing and `missing_fields` says what and why, e.g. `gnomad_af(not_found)`. Failed requests are retried with a pause (HTTP 429/5xx).
- Details: `docs/annotation.md`. Demo on the public test patient: `notebooks/module2_annotation_demo.ipynb`. Tests: `python -m pytest tests/test_annotation.py -v` (mocked API replies, no internet).
 
## Module 3: HPO Phenotype Similarity
 
`modules/phenotype_analysis.py` compares the patient's HPO terms with the known HPO terms of the gene of each annotated variant
and writes `hpo_similarity.csv` (one row per variant).
 
- Scores: `hpo_similarity` (Jaccard, proposal score), `hpo_resnik` (raw), `hpo_resnik_norm` (0-1), `hpo_resnik_percentile` (0-1, input H for scoring), `hpo_resnik_pvalue` (small = unlikely by chance; only for the genes of the variants).
- Missing stays missing: no gene, an unknown gene or a patient without HPO terms gives NA and a reason in `hpo_status` (`hpo_missing_flag == True`), never 0.
- Join with the annotation table on `variant_key`. The gene column is called `hpo_gene` and the flag `hpo_missing_flag`, so they do not clash with `gene` and `missing_data_flag`.
- Uses four public HPO files (release 2026-12-09) in `data/raw/`: `hp.obo`, `phenotype_to_genes.txt` (needed), `genes_to_disease.txt` and `phenotype.hpoa` (optional: disease codes and names in `hpo_disease_count`, `hpo_diseases`, `hpo_disease_names`; information only, no score uses them). `main.py` downloads the missing ones automatically (about 60 MB, once; switch `HPO_DOWNLOAD`). They are in `.gitignore`. Without internet, put them there by hand (https://github.com/obophenotype/human-phenotype-ontology/releases); if a needed file is missing, the step is skipped and the pipeline continues.
- The Phenopacket Store test patient only checks that the pipeline runs. It is not project data. The EGA input and output stay in `data/processed/ega/`.
- Details (terms in plain words, method, test on known cases, limits): `docs/phenotype_similarity.md`.
- Reading order of the code: `phenotype_analysis.py` (the flow) -> `hpo_parser.py` (patient terms) -> `gene_phenotype_mapping.py` (gene terms) -> `phenotype_jaccard.py` (Jaccard) -> `phenotype_ic_similarity.py` (Resnik, SimGIC, percentiles). Tests: `tests/test_phenotype.py`.
 
## Module 4a: Scoring, ranking
 
`modules/scoring.py` merges the annotated variants from Module 2 with the phenotype similarity scores from Module 3 on `variant_key`, computes normalized `[0, 1]` evidence scores across four dimensions, and outputs a ranked candidate table. Run standalone with `python -m modules.scoring` (test patient) or as Step 12 of `main.py`.
 
- **Input:** `annotated_variants.csv` (from Module 2) and `hpo_similarity.csv` (from Module 3). 
- **Output:** `ranked_variants.csv` (`data/processed/ranked_variants.csv`), sorted descending by `final_score` with `rank`, component score columns, `available_criteria_count`, and `score_missing_flag` (True when fewer than 4 criteria are available). The same scoring without coverage penalty is written to `ranked_variants_alpha0.csv`, only for comparison in Module 5.
- **Scores & Default Weights (`sum = 1.00`):**
  - `clinical_score` (`0.35`): ClinVar significance score scaled by `clinvar_stars` (`position_only`, `not_found`, `skipped_symbolic` stay `NA`).
  - phenotype (`0.30`): the column `hpo_resnik_percentile` (Resnik) from Module 3; raw Jaccard similarity is not used.
  - `rarity_score` (`0.20`): stepwise score from `max(gnomad_af, gnomad_popmax_af)` 
  - `functional_score` (`0.15`): Ensembl VEP worst `consequence` severity, falling back to VEP `impact`.
- **Missing data & QC:** variants with both `clinical_score` and `hpo_resnik_percentile` missing are excluded (no evidence data retrieved); variants with at least one of the two present are retained. Remaining missing sub-scores stay `NA` (never `0`) and weights re-normalize across available criteria per variant (`available_criteria_count`, `score_missing_flag` when `< 4`). Failing VCF filters (`filter_pass == False` and `filter_missing == False`) or `missing_gt == True` apply a `0.50` penalty factor (`qc_penalty_factor`). `is_causal` is excluded from scoring.
- **Coverage penalty:** the re-normalized score is multiplied by $(\sum_{\text{available}} w_i / \sum w_i)^{\alpha}$ with `COVERAGE_ALPHA = 0.5` (set in `main.py` and `run_scoring.py`; Module 4b uses the same value), so a variant with only one or two criteria cannot easily outscore a variant with all four. Details: `docs/scoring_methodology.md`.
 
## Module 4b: Sensitivity Analysis (`modules/sensitivity_analysis.py`)
 
Tests how stable the ranking of Module 4a (`scoring.py`) is. It does not change the scoring; it re-scores the same four criteria under different settings and compares each ranking with the baseline ranking.
 
- **Input:** `ranked_variants.csv` from Module 4a (`data/processed/ranked_variants.csv` or passed as a command-line argument; columns `clinical_score` = C, `functional_score` = F, `rarity_score` = P, `hpo_resnik_percentile` = H, plus the QC columns). Column mappings are defined in `CRITERIA_COLUMNS` at the top of the file.
- **Score:** same as `scoring.py`: $S(v) = \sum w_i x_i / \sum w_i$ over the available criteria, multiplied by the coverage penalty $(\sum_{\text{available}} w_i / \sum w_i)^{\alpha}$ with `COVERAGE_ALPHA = 0.5`, and by `0.50` (`QC_PENALTY`) if `filter_pass == False` (with `filter_missing == False`) or `missing_gt == True`. Baseline weights: `C = 0.35, H = 0.30, P = 0.20, F = 0.15`.
- **Weighting scenarios (`na_policy = "renorm"`):**
  - `Baseline`: `C = 0.35, F = 0.15, P = 0.20, H = 0.30`
  - `Equal`: `C = 0.25, F = 0.25, P = 0.25, H = 0.25`
  - `Phenotype-first`: `C = 0.20, F = 0.15, P = 0.15, H = 0.50`
  - `Clinical-first`: `C = 0.50, F = 0.15, P = 0.15, H = 0.20`
- **Leave-one-criterion-out (`LOCO_no_C`, `LOCO_no_F`, `LOCO_no_P`, `LOCO_no_H`):** Sets one criterion weight to `0.0` in turn and re-normalizes the remaining three weights to sum to `1.0`.
- **Missing data:** Missing annotations are never set to `0` ("harmless"). The default policy (`renorm`) re-normalizes over the available criteria with `coverage_alpha = 0.5`. For comparison, `No_coverage_penalty` (`coverage_alpha = 0`, the ranking before the coverage penalty) and `NA_as_zero` (`na_policy = "zero"`, equivalent to `coverage_alpha = 1`) are compared with the baseline (`coverage_alpha = 0.5`). `sensitivity_na_effect.csv` lists the score and rank shift of every variant with at least one missing criterion. A variant with no available criterion receives `NaN` and is ranked at the bottom.
- **Metrics:** Spearman rank correlation (`scipy.stats.spearmanr` — rank correlation, part of the statistics covered in the course) and tie-safe top-$k$ overlap (fraction of baseline top-$k$ variants retained in scenario top-$k$ using `method="min"` ranks) against the baseline.
- **Outputs** (written to the folder given as second argument, default `results/`; EGA-derived outputs stay local and are not committed):
  - `sensitivity_table.csv`: Scenario summary (`coverage_alpha`, `spearman_vs_baseline`, `top3_overlap` / `top10_overlap`, and `best_causal_rank` when `is_causal` is present).
  - `sensitivity_ranks.csv`: Per-variant rank across all scenarios.
  - `sensitivity_na_effect.csv`: Variant-level score and rank shifts under `NA = 0` and no penalty vs. baseline.
- **Run & Tests:**
  ```bash
  python -m modules.sensitivity_analysis <ranked_csv> [output_folder] [reported_variants_csv]
  python -m modules.sensitivity_analysis data/processed/ega_runs/case1_IC/ranked_variants.csv data/processed/ega_runs/case1_IC
  python -m pytest tests/test_sensitivity.py -v
  ```
 
## Module 5: Visualization and Results (`modules/visualization.py`)
 
Shows the results of the pipeline. It reads the outputs of `scoring.py` and `sensitivity_analysis.py` and makes plots, a result table and a short summary for each case. It does not score or rank variants.
 
**Input** (one folder per case):
- `ranked_variants.csv` (from `scoring.py`): final ranking (`COVERAGE_ALPHA = 0.5`)
- `ranked_variants_alpha0.csv` (from `scoring.py`): the same scoring without coverage penalty, for comparison (optional)
- `reported_variants.csv` (from Module 1): answer key (optional)
- `sensitivity_ranks.csv`, `sensitivity_table.csv` (from `sensitivity_analysis.py`) (optional)
- If an optional file is missing, that step is skipped with a message.
 
**Weights:** read from `scoring.py` (`DEFAULT_WEIGHTS`), not written again in this module.
 
**Outputs:**
- `top_variants.png`: top 10 variants as stacked bars; each part shows how much one criterion (clinical, phenotype, rarity, functional) adds to `final_score`
- `sensitivity_plot.png`: rank of the top 5 candidates and the causal variant in each weight scenario
- `score_distribution.png`: score of every variant ordered by final rank (`final_score` and the phenotype score `hpo_resnik_percentile`); the causal variant is a red point labelled with its rank and value. Jaccard is not shown, because it is not used in the scoring (it is compared with Resnik in Module 3)
- `final_results.csv`: main columns with `missing_data_flag` (from Module 2), `is_causal` and the rank without coverage penalty (`rank_alpha0`)
- `results_summary.md`: top candidates, rank, final score and number of criteria of the causal variant (with and without coverage penalty), sensitivity table, missing data (including the number of variants with all four criteria) and limitations
 
**Causal variant:** marked only if it is in `reported_variants.csv`. The answer key is not used for scoring.
 
**Missing data:** NA values stay NA (never 0). Their number is shown on the plot axes and in `results_summary.md`.
 
**Where:**
- Test patient: input `data/processed/`, output `results/`
- EGA cases: input `data/processed/ega_runs/<case>/`, output `results/ega/<case>/` (in `.gitignore`, never committed)
 
**Run & Tests:**
```bash
python -m modules.visualization
python -m pytest tests/test_visualization.py -v
```
 
 
## Processed Data Files
 
`main.py` writes CSV files that all other parts read. Column names are the same for both datasets, only the rows differ.
 
- Test data (GRCh38): `data/processed/`
- EGA data (GRCh37): `data/processed/ega/` (never committed)
 
| File | Where | Content |
|---|---|---|
| `clean_variants.csv` | test + EGA | `sample_id, chromosome, position, variant_id, reference_allele, alternate_allele, quality, filter, genotype, genome_build, filter_pass, filter_missing, missing_gt, hom_ref, multi_allelic` |
| `clean_variants_with_controls.csv` | test | same columns + `is_causal` (used for the ranking test) |
| `reported_variants.csv` | test + EGA | answer key (test: from the Phenopacket Store record; EGA: from the dataset documentation) |
| `patient_phenotypes.csv` | test + EGA | `case_id, hpo_id, phenotype, excluded` |
| `variant_qc_summary.csv` | test + EGA | `check, result` |
| `candidate_variants.csv` | test + EGA | output of the variant filtering: filtered variants + VEP, gnomAD and ClinVar columns |
| `candidate_variants_filter_summary.csv` | test + EGA | one row per filter step; the gnomAD row has `gnomad_api_errors` (must be 0) |
| `hpo_similarity.csv` | test + EGA | output of Module 3: `sample_id, variant_key, hpo_gene, hpo_similarity, hpo_resnik, hpo_resnik_norm, hpo_resnik_percentile, ..., hpo_status, hpo_missing_flag, hpo_version` |
| `patient_diseases.csv` | EGA | `case_id, disease_id, disease_label` |
| `known_genes.csv` | EGA | `case_id, gene_symbol` (kept for reference only) |
| `known_gene_variants.csv` | EGA | same columns as `clean_variants.csv`, only variants inside the documented causative gene |
| `ranked_variants.csv` | test + EGA | ranked candidates sorted by `final_score`, `clinical_score`, `functional_score`, `rarity_score`, `hpo_resnik_percentile`, `available_criteria_count`, `score_missing_flag`, `rank` |
| `ranked_variants_alpha0.csv` | test + EGA | the same table without coverage penalty (comparison only) |
 
Usage rules for the other parts:
 
- Use only HPO rows with `excluded == False`. An empty file (header only) must not crash the code.
- FILTER `.` means "not filtered", not "failed". Exclude or penalize only failing values (`filter_pass == False` **and** `filter_missing == False`).
- Exclude or penalize rows with `missing_gt == True`.
- `is_causal` (test data only) is for evaluation. It is never a scoring feature.
- Read the candidates with `load_data("test")["candidates"]` (or `load_data("ega")["candidates"]`); do not call the APIs again.
- `gnomad_af` NA means "not in gnomAD", not 0. Missing annotations are never filled with 0 or "benign". Do not silently drop rows with `missing_data_flag == True`.
- gVCF reference blocks, `0/0` rows and `<NON_REF>` are already removed; the counts are in `variant_qc_summary.csv`.
 
## Data & Scope Notes
 
- Controlled-access EGA files, the local `ega_config.json` and everything derived from them (including `candidate_variants.csv` in `data/processed/ega/`) are excluded from version control and must not be redistributed. Check the data access agreement before sharing any derived file.
- The `.gitignore` file itself must be committed first, so that the rules apply before any data is added. Because of `*.vcf`, the generated test VCF files are not in the repository; `main.py` recreates them.
- The test patient comes from the public Phenopacket Store, so its outputs can be committed on purpose as a representative example of the pipeline output.
- Missing `FILTER` values (`.`) and missing annotations are flagged rather than treated as `PASS` or benign.
- The EGA analysis covers three index cases, one chromosome per case. Details and limitations: see the report and `data_inventory.md`. Why these cases: `docs/case_selection.md`.
 
## References
 
- Danis, D. et al. (2025). A corpus of GA4GH phenopackets: Case-level phenotyping for genomic diagnostics and discovery. *Human Genetics and Genomics Advances* 6(1), 100371. https://www.cell.com/hgg-advances/fulltext/S2666-2477(24)00111-8 (Phenopacket Store, used for the test patient)
- European Genome-phenome Archive. Human genomic and phenotypic synthetic data for the study of rare diseases (Study EGAS00001005702, Dataset EGAD00001008392). https://ega-archive.org/datasets/EGAD00001008392 (controlled access, not redistributed)
- Eberle, M. A. et al. (2017). A reference data set of 5.4 million phased human variants validated by genetic inheritance from sequencing a three-generation 17-member pedigree. *Genome Research* 27(1), 157-164. https://doi.org/10.1101/gr.210500.116 
## Acknowledgements
 
The EGA synthetic dataset is acknowledged as requested by the data providers: RD-Connect GPAP (https://platform.rd-connect.eu/), EC H2020 project EJP-RD (grant # 825575), EC H2020 project B1MG (grant # 951724) and Generalitat de Catalunya VEIS project (grant # 001-P-001647).
