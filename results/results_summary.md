# Results summary: Test patient (CRELD1)

Scored variants: 7

## Top 5 candidates

| Rank | Gene | Variant | final_score |
|---|---|---|---|
| 1 | ACBD6 | 1_180502184_A_AC | 0.927 |
| 2 | NF1 | 17_31229155_T_C | 0.837 |
| 3 | SATB2 | 2_199349041_TG_T | 0.787 |
| 4 | CRELD1 | 3_9944441_CTG_C | 0.752 |
| 5 | FBN1 | 15_48463141_G_C | 0.736 |

## Known causal variant

- CRELD1 3_9944441_CTG_C: rank 4 of 7, final_score 0.7522, criteria 4 of 4 (without coverage penalty: rank 5)
- CRELD1 3_9940964_G_A: rank 6 of 7, final_score 0.6672, criteria 4 of 4 (without coverage penalty: rank 6)

## Sensitivity of the ranking (Module 4b)

| Scenario | Spearman | Top-k overlap | Causal rank |
|---|---|---|---|
| Baseline | 1.0 | 1.0 | 4, 6 |
| Equal | 0.9643 | 1.0 | 4, 6 |
| Phenotype-first | 0.8929 | 0.6667 | 3, 6 |
| Clinical-first | 0.6429 | 0.6667 | 5, 7 |
| LOCO_no_C | 0.7143 | 0.6667 | 3, 6 |
| LOCO_no_F | 0.8929 | 0.6667 | 5, 6 |
| LOCO_no_P | 0.9286 | 0.6667 | 3, 5 |
| LOCO_no_H | 0.5586 | 0.6667 | 5, 7 |
| No_coverage_penalty | 0.75 | 0.6667 | 5, 6 |
| NA_as_zero | 0.6071 | 0.6667 | 3, 4 |

Note: the Baseline scenario of Module 4b is the final ranking (coverage penalty, alpha = 0.5).

## Missing data

- clinical (clinical_score): 2 of 7 are NA
- phenotype (hpo_resnik_percentile): 0 of 7 are NA
- rarity (rarity_score): 0 of 7 are NA
- functional (functional_score): 0 of 7 are NA
- Variants with all four criteria: 5 of 7
- Missing values stay NA. They are never set to 0 or 'benign'.

## Limitations

- The coverage penalty (alpha = 0.5) was chosen after looking at these cases, so it is not an independent validation. Both rankings are shown.
- Only a few cases; the weights are a choice of the team.
- EGA results are controlled-access data and are not shared on GitHub.
