# Module 3 benchmark: Jaccard, SimGIC and Resnik on Phenopacket Store cases

cases in sample: 10377, scored (>=1 present term, exactly one causal gene in HPO file): 10178
distinct causal genes: 689, median patient terms: 7

## Rank of the causal gene (all cases)

| method   |   top1_% |   top10_% | top10_95%CI   |   top50_% |   median_rank |   MRR |
|:---------|---------:|----------:|:--------------|----------:|--------------:|------:|
| jaccard  |   10.493 |    26.38  | 25.5-27.2     |    44.989 |          68   | 0.158 |
| simgic   |   12.281 |    29.466 | 28.6-30.3     |    48.084 |          57   | 0.182 |
| resnik   |   45.402 |    72.401 | 71.5-73.3     |    85.911 |           1.5 | 0.566 |

## Paired comparison of the methods (Wilcoxon signed-rank)

| comparison        |   A_better |   A_worse |   ties | p_one_sided   | p_bonferroni   |   top10_diff_pp | top10_diff_95%CI   |
|:------------------|-----------:|----------:|-------:|:--------------|:---------------|----------------:|:-------------------|
| resnik vs jaccard |       8511 |       763 |    904 | < 1e-300      | < 1e-300       |            46   | 45.0 to 47.1       |
| resnik vs simgic  |       8317 |       751 |   1110 | < 1e-300      | < 1e-300       |            42.9 | 41.9 to 44.0       |
| simgic vs jaccard |       5927 |      2559 |   1692 | < 1e-300      | < 1e-300       |             3.1 | 2.6 to 3.5         |

### 1-4 terms (n=2889)

| method   |   top1_% |   top10_% | top10_95%CI   |   top50_% |   median_rank |   MRR |
|:---------|---------:|----------:|:--------------|----------:|--------------:|------:|
| jaccard  |    5.711 |    20.976 | 19.6-22.4     |    43.06  |          65   | 0.108 |
| simgic   |    5.815 |    21.461 | 20.0-22.9     |    41.952 |          68   | 0.112 |
| resnik   |   18.242 |    52.821 | 51.0-54.6     |    75.805 |           7.5 | 0.322 |

### 5-9 terms (n=3681)

| method   |   top1_% |   top10_% | top10_95%CI   |   top50_% |   median_rank |   MRR |
|:---------|---------:|----------:|:--------------|----------:|--------------:|------:|
| jaccard  |    6.194 |    20.565 | 19.3-21.8     |    39.31  |         116.5 | 0.11  |
| simgic   |    7.77  |    23.934 | 22.6-25.3     |    43.059 |          79   | 0.133 |
| resnik   |   43.086 |    75.441 | 74.0-76.8     |    87.721 |           1.5 | 0.566 |

### >=10 terms (n=3608)

| method   |   top1_% |   top10_% | top10_95%CI   |   top50_% |   median_rank |   MRR |
|:---------|---------:|----------:|:--------------|----------:|--------------:|------:|
| jaccard  |   18.708 |    36.641 | 35.1-38.3     |    52.328 |         38.25 | 0.248 |
| simgic   |   22.062 |    41.519 | 40.0-43.2     |    58.121 |         24    | 0.287 |
| resnik   |   69.512 |    84.978 | 83.8-86.1     |    92.156 |          1    | 0.763 |

## Gene size dependence (per case, then summarized)

| method   |   median_spearman_score_vs_gene_size | IQR          |   median_size_of_top50_genes |
|:---------|-------------------------------------:|:-------------|-----------------------------:|
| jaccard  |                                0.325 | 0.23 to 0.39 |                         73.5 |
| simgic   |                                0.338 | 0.23 to 0.41 |                         84.5 |
| resnik   |                                0.734 | 0.63 to 0.83 |                        387   |

(median gene size over all genes in the HPO file: 144)

## Rank of the causal gene by size of the causal gene (median rank)

| size_bin        |   rank_jaccard |   rank_simgic |   rank_resnik |
|:----------------|---------------:|--------------:|--------------:|
| (10.999, 210.0] |            6.5 |             5 |             2 |
| (210.0, 348.0]  |           63   |            46 |             2 |
| (348.0, 463.0]  |          166.5 |           110 |             2 |
| (463.0, 1113.0] |          190   |           152 |             1 |

## Limits of the test set

- median size of the causal genes: 348 (median over all genes in the HPO file: 144)
- cases with a causal gene of 144 terms or fewer: 1451; top-10 share: jaccard 69.5% simgic 70.2% resnik 65.5%
- the 10 most frequent causal genes make up 23.6% of the cases
