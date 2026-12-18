# Variant Scoring Methodology (`scoring_methodology.md`)

This document explains the 0–1 scoring rules, initial weights, missing-data (`NA`) handling, and quality control (QC) penalty implemented in `modules/scoring.py`.

## 1. Initial Criterion Weights (Sum = 1.00)

Grounded in ACMG/AMP variant interpretation principles (Richards et al., 2015) and phenotype-driven prioritization (Smedley et al., 2015), each variant is scored across four normalized 0–1 criteria:

| Criterion | Column | Weight | Source |
| :--- | :--- | :---: | :--- |
| **Clinical Evidence** | `clinical_score` | **0.35** | ClinVar (`clinvar_significance`, `clinvar_stars`, `clinvar_match`) |
| **Phenotype Similarity** | `hpo_resnik_percentile` | **0.30** | IC-weighted Resnik percentile |
| **Population Rarity** | `rarity_score` | **0.20** | gnomAD (`gnomad_af`, `gnomad_popmax_af`, `gnomad_status`) |
| **Functional Impact** | `functional_score` | **0.15** | Ensembl VEP (`consequence`, fallback `impact`) |

* **Why these weights:** Clinical pathogenicity and patient phenotype match carry the largest weights because they directly link a variant and gene to disease; population rarity and predicted functional impact act as supporting filters rather than overriding strong clinical/phenotype evidence.
* 
* **Why missing stays `NaN` (not `0.0`):** Missing annotations are kept as `NaN` and weights are dynamically re-normalized over available criteria per variant, because novel or under-studied variants often lack database entries and should not be unfairly zeroed out. `score_missing_flag` is set to `True` whenever fewer than 4 criteria are available so incomplete rows remain traceable.

## 2. Dimension-Specific 0–1 Rules

### 2.1 Clinical Evidence (`clinical_score`, weight = 0.35)
* **Why `position_only`, `not_found`, and `skipped_symbolic` become `NaN`:** A coordinate-only match does not guarantee the same allele change, so assigning a score would risk false clinical attribution.
* **Why multiple labels take the highest base score:** When multiple terms appear (`Pathogenic` = **1.00**, `Pathogenic/Likely pathogenic` = **0.92**, `Likely pathogenic` = **0.85**, `Risk factor` = **0.60**, `Association` / `Drug response` = **0.55**, `Uncertain significance` / `VUS` = **0.45**, `Conflicting interpretations` = **0.45**, `Likely benign` = **0.15**, `Benign/Likely benign` = **0.08**, `Benign` = **0.00**), taking the maximum prevents lower-severity tags from diluting stronger clinical evidence.
* **Why VUS and conflicting classifications are `0.45`:** Setting them just below `0.50` keeps uncertain/conflicting candidates visible in ranking without letting unresolved evidence outscore confirmed pathogenic variants.
* **Why star scaling is applied (`min(1.0, base_score * (0.85 + 0.0375 * stars))`):** Single-submitter assertions (0 stars, `0.85x`) are less reliable than expert-panel or multi-submitter consensus (up to 4 stars, `1.00x`), so the multiplier rewards stronger review backing.

### 2.2 Phenotype Similarity (`phenotype_score`, weight = 0.30)
* **Why `hpo_resnik_percentile` is used:** Raw set-overlap metrics can compress scores on deep ontology trees or vary with gene annotation size, whereas IC-weighted Resnik percentile gives a standardized 0–1 comparison across genes and patients. Missing HPO data stays `NaN` because no similarity comparison could be performed.

### 2.3 Population Rarity (`rarity_score`, weight = 0.20)
* **Why `effective_af = max(gnomad_af, gnomad_popmax_af)`:** A variant can look rare globally while being common in a specific subpopulation; taking the maximum prevents subpopulation-common benign variants from receiving high rarity scores.
* **Why `AF = 0` / `not_found` is `1.00` while API errors or missing AF are `NaN`:** Confirmed absence in gnomAD (`0.0` or `not_found`) supports rarity for rare disease candidates (`1.00`), whereas a failed lookup (`api_error`, `skipped_symbolic`, or missing AF) means rarity is unknown (`NaN`), not confirmed absent.
* **Rarity score scale:** `0` = **1.00** | `<= 1e-5` = **0.95** | `<= 1e-4` = **0.85** | `<= 1e-3` = **0.65** | `<= 1e-2` = **0.30** | `<= 0.05` = **0.10** | `> 0.05` = **0.00**.

### 2.4 Functional Impact (`functional_score`, weight = 0.15)
* **Why the most severe VEP consequence (`max`) is taken:** When a variant affects multiple transcripts or has multiple consequence terms (`transcript_ablation` = **1.00**; `splice_acceptor/donor`, `stop_gained`, `frameshift` = **0.95**; `stop_lost`, `start_lost` = **0.90**; `inframe_insertion/deletion` = **0.70**; `missense_variant` = **0.65**; `splice_region_variant` = **0.45**; `synonymous`, `5_prime_utr`, `3_prime_utr` = **0.20**; `intron_variant` = **0.10**; `intergenic_variant` = **0.00**), taking the highest severity captures the strongest potential disruption to gene function.
* **Why VEP `impact` is used as fallback:** If a specific sequence ontology term is missing or unrecognized (`HIGH` = **0.90**, `MODERATE` = **0.65**, `LOW` = **0.25**, `MODIFIER` = **0.10**, else `NaN`), the broader VEP impact tier still provides a usable estimate instead of dropping the score unnecessarily.

## 3. Aggregation, QC Penalty & Ranking

* **Dynamic re-normalization (`raw_score = sum(w_i * score_i) / sum(w_i)` over non-`NaN` criteria):** Chosen so missing sub-scores do not pull the total score toward zero.
* **Coverage Penalty (`coverage_alpha`)**
When a variant is missing some annotations, weights are re-normalized over the available criteria. To avoid variants with only one criterion (e.g., phenotype score only) outscoring fully supported variants, the updated runs apply a coverage penalty (`coverage_alpha = 0.5`)
* **Why QC penalty is `0.50` (`final_score = raw_score * 0.50` on failed `FILTER` or missing genotype):** Dropping low-QC variants outright risks losing true hits in noisy calls, while applying a `0.50` penalty pushes lower-confidence calls below clean calls with similar evidence.
* **Ranking and tie-breaking:** Variants are sorted descending by `final_score` (with `NaN` rows at the bottom), breaking ties by `clinical_score`, `hpo_resnik_percentile`, `rarity_score`, and `functional_score` so ties are resolved deterministically in favor of stronger clinical and phenotype evidence.
* final_score = (weighted_sum / available_weight) * ((available_weight / sum(weights.values())) ** coverage_alpha) * qc_penalty_factor

## References

* Richards, S. et al. (2015). Standards and guidelines for the interpretation of sequence variants. *Genet Med*, 17(5), 405–424.
* Smedley, D. et al. (2015). Next-generation diagnostics and disease-gene discovery with the Exomiser. *Nat Protoc*, 10(12), 2004–2015.
