# Automated Multi-Evidence Mathematical Prioritization of Genetic Variants in Rare Diseases
A reproducible Python pipeline that prioritizes and ranks candidate genetic variants from rare disease VCF/gVCF and
Phenopacket data by combining multi-source evidence from **Ensembl VEP**, **gnomAD**, **ClinVar**, and **Human Phenotype Ontology (HPO)**.

## Status

| Part | Status |
|---|---|
| Module 1: data preparation and variant filtering (`main.py`, `modules/data_loader.py`, `modules/variant_filter.py`) | Done |
| Module 2: variant annotation (`modules/variant_annotation.py`, `ensembl_annotation.py`, `gnomad_annotation.py`, `clinvar_annotation.py`, `api_utils.py`) | Done |
| HPO phenotype similarity (`modules/phenotype_*.py`, `hpo_parser.py`) | Done |
| Scoring, ranking | In progress |

## Project Structure

- `main.py`: entry point: runs the data preparation and the variant filtering
- `modules/vcf_parser.py`: VCF/gVCF reading, genome-build detection, QC tables, test-VCF writing
- `modules/phenotype_parser.py`: Phenopacket parsing (HPO terms, reported variants, diseases, genes)
- `modules/data_loader.py`: folders, test data, EGA data, answer key check, output check
- `modules/variant_filter.py`: variant filtering (last step of Module 1): reduces the variant table to a small candidate set
- `modules/load_data.py`: reads the processed CSV files (`load_data("test")` / `load_data("ega")`); the other parts use it as their input
- `modules/select_cases.py`: reproduces how the two test cases were chosen (counts and gene symbols only)
- `modules/variant_annotation.py`, `ensembl_annotation.py`, `gnomad_annotation.py`, `clinvar_annotation.py`, `api_utils.py`: Module 2, variant annotation (Ensembl VEP, gnomAD, ClinVar), described in `docs/annotation.md`
- `modules/gene_phenotype_mapping.py`, `hpo_parser.py`, `phenotype_similarity.py`, `phenotype_scoring.py`, `phenotype_analysis.py`: HPO phenotype similarity (Jaccard score + comparison scores), described in `docs/phenotype_similarity.md`
- `modules/validate_phenotype_scores.py`, `summarize_validation.py`: test of the HPO scores on known Phenopacket Store cases (results in `docs/phenotype_scores_explained.md`; input zip and result files are not stored in git)
- `ega_config_example.json`: template of the local EGA config (see "How to Run")
- `tests/`: unit tests (`python -m pytest tests -v`); `tests/smoke_test_live.py` is a live check that needs internet
- `docs/case_selection.md`: why these two cases were chosen and how this was checked
- `docs/annotation.md`: how the Module 2 annotation works (sources, matching, missing data)
- `docs/phenotype_similarity.md`: how the HPO similarity works (method, columns, first results, limits)
- `docs/phenotype_concepts.md`: the terms used in the HPO part in plain words (IC, Jaccard, percentile, ...)
- `data_inventory.md`: dataset versions, counts, and limitations
- `.gitignore`: excludes controlled-access EGA files, the local EGA config, VCF/gVCF files, and patient-level records
- `data/`, `results/`: pipeline data and outputs

## Datasets

| | Test patient | EGA case |
|---|---|---|
| Source | Phenopacket Store (public) | EGA (controlled access, `EGAD00001008392`, synthetic) |
| Genome build | GRCh38 | GRCh37 |
| Causal gene | CRELD1 (2 variants) | 1 spiked-in causal variant (see report) |
| Answer key | Phenopacket Store record | Dataset documentation |
| Evaluation | Causal variants vs. control variants | Variant-level: rank of the spiked-in variant |
| Scope | whole test VCF | one chromosome of one index case (see report) |

Annotation sources must always match the genome build of the dataset.

## How to Run

1. Install Python 3 and the packages `pandas`, `requests` and `pytest`.
2. Run the pipeline from the project root:
   ```bash
   python main.py
   ```
   The test data is downloaded automatically (internet needed for the Phenopacket Store archive and the Ensembl gene lookup). Settings (`RUN_TEST_DATA`, `RUN_EGA`, `RUN_FILTER`, `FILTER_EGA`, `N_CONTROLS`, `SEED`) are at the top of `main.py`.
3. **EGA data (optional):** the files are searched under `data/raw/ega/`. To use another folder, set the environment variable `EGA_DIR`. Without EGA files, the EGA steps are skipped.
4. **EGA config:** the EGA case, its answer key and a gene-region fallback are **not stored in the code**. They are read from a local `ega_config.json` (default folder `data/raw/ega/`, change with `EGA_CONFIG`). Copy `ega_config_example.json`, rename it and fill in your case. This file is in `.gitignore` and must never be committed or shared.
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

## Variant Filtering

Reduces the variant table with general rules. It does not score or rank. Order: (1) drop missing genotypes and rows without an ALT allele; (2) Ensembl VEP: keep protein-relevant consequences; (3) gnomAD: keep allele frequency <= 1 % or absent; (4) ClinVar: annotation only. The filtering reuses the Module 2 annotation functions (VEP, gnomAD, ClinVar); the output of Module 2 itself is `annotated_variants.csv`.

- The answer key is never used to filter, only to log whether the answer variant is still present after each step.
- **Requires the Module 2 files.** `modules/variant_filter.py` imports `api_utils.py`, `ensembl_annotation.py`, `gnomad_annotation.py`, `clinvar_annotation.py` and `variant_annotation.py`.
- Variants absent from gnomAD and variants where VEP failed are kept (flagged), not dropped. The `FILTER` column is not used.
- Thresholds (`MAX_AF`, `KEEP_CONSEQUENCES`) are at the top of `modules/variant_filter.py`.
- Failed gnomAD requests (e.g. HTTP 429) are retried; the summary column `gnomad_api_errors` must be 0 before the result is used. Check `vep_status` and `clinvar_status` for `api_error` as well.
- If a finished result still has failed gnomAD rows, a second run repairs only those rows; `--force` (or `FORCE_RERUN = True`) filters from scratch.
- Limits: non-coding variants are dropped; multi-allelic records are split per ALT allele but the genotype is not split. Numbers for the EGA case are in the report.

## Variant Annotation

Every variant gets its gene and consequence (Ensembl VEP), its population frequency (gnomAD) and its clinical classification (ClinVar).

- **Input:** a variant table from the data preparation, e.g. `data/processed/clean_variants_with_controls.csv`.
  Required columns: `chromosome`, `position`, `reference_allele`, `alternate_allele`, `genome_build`
  (`genome_assembly`, as in `reported_variants.csv`, is accepted as well). Other columns are kept.
- **Genome build:** read from the `genome_build` column, never hard-coded. GRCh38 (test data) and GRCh37 (EGA) use
  different Ensembl servers and gnomAD datasets.
- **Output:** `data/processed/annotated_variants.csv` (one row per variant and ALT allele) and
  `annotated_variants_provenance.json` (API, dataset/release, query date, counts). Not stored in git.
- **Run** (internet needed):
  ```bash
  python -m modules.variant_annotation data/processed/clean_variants_with_controls.csv data/processed/annotated_variants.csv
  # EGA data (GRCh37): output stays in the gitignored ega/ folder
  python -m modules.variant_annotation data/processed/ega/known_gene_variants.csv data/processed/ega/annotated_variants.csv
  ```
  From Python: `from modules.variant_annotation import annotate_variants`.
- **Missing data:** missing annotations stay NA, never 0 or "benign". `missing_data_flag` and `missing_fields` say what is missing and why.
- **Data protection:** only chromosome, position, REF and ALT are sent to the public APIs; sample IDs and genotypes are never sent.
- **Tests:** `python -m pytest tests/test_annotation.py -v` (mocked API replies, no internet);
  `python tests/smoke_test_live.py` is a live check.

Sources, matching rules and formulas: `docs/annotation.md`.

## HPO Phenotype Similarity

For every variant, the patient's HPO terms are compared with the HPO terms known for the variant's gene.

- `hpo_similarity`: Jaccard similarity (proposal score, 0-1)
- `hpo_resnik` / `hpo_resnik_norm`: Resnik score, raw and scaled to 0-1 (rare terms count more)
- `hpo_resnik_percentile`: share of all genes this gene beats; the supervisor approved Resnik for the weighted score
- On 10,178 known cases the causal gene was in the top 10 for 72% (Resnik) and 26% (Jaccard).
  These are success rates, not score values.

Missing information stays NA, never 0. Explanation, examples and limits: `docs/phenotype_scores_explained.md`.
Method and output columns: `docs/phenotype_similarity.md`.

- **Output:** `data/processed/hpo_similarity.csv`, one row per variant (not stored in git).
- **Needed files** (public, not stored in git, versions in `data_inventory.md`): `data/raw/phenotype_to_genes.txt`
  and `data/raw/hp.obo` from the HPO GitHub releases (https://github.com/obophenotype/human-phenotype-ontology/releases).
- **Run:** via `python main.py` (switch `RUN_HPO`). If a file is missing, the step prints the reason and the pipeline continues.
  Tests: `python -m pytest tests/test_phenotype.py -v`.
- **For the scoring step:** H = `hpo_resnik_percentile` (0-1); `hpo_resnik_norm` or `hpo_similarity` can be used in the sensitivity analysis.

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
| `patient_diseases.csv` | EGA | `case_id, disease_id, disease_label` |
| `known_genes.csv` | EGA | `case_id, gene_symbol` (kept for reference only) |
| `known_gene_variants.csv` | EGA | same columns as `clean_variants.csv`, only variants inside the documented causative gene |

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
- The EGA analysis covers one chromosome of one index case. Details and limitations: see the report and `data_inventory.md`. Why these cases: `docs/case_selection.md`.

## References

- Danis, D. et al. A corpus of GA4GH phenopackets: Case-level phenotyping for genomic diagnostics and discovery. *Human Genetics and Genomics Advances* 6(1), 100371. https://www.cell.com/hgg-advances/fulltext/S2666-2477(24)00111-8 (Phenopacket Store, used for the test patient)
- Human genomic and phenotypic synthetic data for the study of rare diseases. European Genome-phenome Archive (EGA), study `EGAS00001005702`, dataset `EGAD00001008392`. Synthetic data: genetic background from the Illumina Platinum / HapMap samples (Eberle, M. A. et al. 2017, *Genome Research* 27: 157-164, doi:10.1101/gr.210500.116) with real causative variants spiked in. Controlled access, not redistributed.

## Acknowledgements

The EGA synthetic dataset is acknowledged as requested by the data providers: RD-Connect GPAP (https://platform.rd-connect.eu/), EC H2020 project EJP-RD (grant # 825575), EC H2020 project B1MG (grant # 951724) and Generalitat de Catalunya VEIS project (grant # 001-P-001647).