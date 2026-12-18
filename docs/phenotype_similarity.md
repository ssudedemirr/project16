# HPO Phenotype Similarity (Module 3)

## 1. Summary

For every annotated variant, the patient's HPO terms (symptoms) are compared with the HPO terms known for the
variant's gene. The result is `data/processed/hpo_similarity.csv`, one row per variant of `annotated_variants.csv`.
`main.py` runs it as Step 11.

- Four scores are given side by side: Jaccard (the score of the proposal), Resnik (raw), Resnik scaled to 0-1, and the Resnik percentile, plus a p-value for the Resnik score.
- Why Resnik: it asks how well each of the patient's symptoms is explained by the gene, which fits our task (a patient with a few terms against genes with many terms; section 4). In a separate test on 10,178 public cases (Phenopacket Store, not project data) the causal gene was in the top 10 for 72% with Resnik and 26% with Jaccard (section 6). Resnik is also approved for the comparative analysis with Jaccard.
- Input H for the scoring step: `hpo_resnik_percentile` (section 8). IC-based (Resnik-type) similarity is a common way in the literature to rank genes and diseases by HPO terms (Köhler et al. 2009; Masino et al. 2014; Köhler 2018); turning it into a percentile is our own choice. A percentile only ranks genes; it does not say whether a match could be by chance. For that we added `hpo_resnik_pvalue` (section 3).
- Missing information stays NA, never 0.
- Reading order of the code: see the last bullet of the Module 3 section in the README.

Code: `modules/gene_phenotype_mapping.py`, `hpo_parser.py`, `phenotype_jaccard.py`, `phenotype_ic_similarity.py`,
`phenotype_analysis.py`. Tests: `tests/test_phenotype.py` (they use tiny hand-made HPO files, so no internet and no real HPO download is needed; running the pipeline on real data needs the real files, see the README).

## 2. Output columns and rules

| Column | Meaning |
|---|---|
| `sample_id, variant_key` | which variant (from the annotated table); join with other tables on `variant_key` |
| `hpo_gene` | the gene that was compared |
| `hpo_similarity` | Jaccard (0-1), the score defined in the proposal |
| `hpo_resnik` | Resnik best-match score, raw (0 to about 8.57) |
| `hpo_resnik_norm` | `hpo_resnik` divided by ln(number of genes in the HPO file), on a 0-1 scale (so that we can compare with Jaccard in the same range) |
| `hpo_resnik_percentile` | share of all HPO genes with a lower Resnik score (0-1); input H for Module 4 |
| `hpo_resnik_pvalue` | p-value of the Resnik score from random term sets (0-1, small = unlikely by chance), see section 3 |
| `hpo_percentile` | the same percentile for Jaccard |
| `hpo_simgic` (+ `_percentile`) | IC-weighted Jaccard (for comparison only) |
| `patient_hpo_count, gene_hpo_count, intersection_count, shared_terms` | what was compared |
| `hpo_disease_count`, `hpo_diseases`, `hpo_disease_names` | information only, no score uses it: known diseases of the gene, as OMIM/ORPHA codes (joined with `;`) from the optional file `genes_to_disease.txt`, and as names from the optional file `phenotype.hpoa` (a code without a name in that file is kept as the code; the same name is written once). NA when the file or the gene is missing. Also filled for genes without HPO terms if the gene has a disease record |
| `hpo_status` | `ok`, `no_patient_hpo`, `no_gene` or `gene_not_in_hpo` |
| `hpo_missing_flag` | `True` when no score could be made |
| `hpo_version` | HPO release used |

Rules:

- **Missing stays missing.** No gene, a gene that HPO does not list, or a patient without HPO terms gives an empty score (NA) and a reason in `hpo_status`. It is never 0, because 0 would mean "compared, nothing in common". Such variants are **not removed**: a gene missing from HPO may simply have no known disease link yet.
- All variants in the same gene get the same score (HPO cannot tell them apart).
- Only HPO rows with `excluded == False` are used. Old or retired HPO codes are updated to the current code using `hp.obo`; the counts are saved in `hpo_similarity_provenance.json`.

## 3. Terms in plain words

**HPO terms and more general terms.** The Human Phenotype Ontology is a dictionary of signs and symptoms. The terms form a tree: a specific term has more general terms above it, like in the table below. The gene file already lists the more general terms too: a gene linked to a specific term is also listed under all the terms above it, so a gene can have hundreds of terms. "Gene size" in this document means the number of HPO terms of a gene, not DNA length: a "large" gene has many HPO terms, a "small" gene has few.

**Jaccard** = shared terms / all different terms in patient and gene. Example: patient 3 terms, gene 5 terms, 2 shared. Top = 2, bottom = 3 + 5 - 2 = 6, score = 0.33. Every term counts 1, and the bottom grows with the gene's term count, so a well-annotated gene gets a low score even when it has all patient terms. A Jaccard value has no universal "good" level (for example 0.05 can be the best rank among 5,283 genes), so it only means something compared with the other genes.

**Information content (IC)** = -ln(genes with the term / all genes). It says how informative a term is. With 5,283 genes: a term every gene has: IC 0 (tells nothing); a term in 1 gene in 10: IC 2.3; a term in 1 gene only: IC 8.6. IC is computed from `phenotype_to_genes.txt` itself, no extra data is needed.

Real example, "Delayed fine motor development" (printed by `python -m modules.phenotype_example data/raw data/raw/all_phenopackets.zip`):

| Level | Term | Genes with the term (of 5,283) | IC |
|---|---|---|---|
| top | Phenotypic abnormality | 5,275 | 0.00 |
| | Abnormality of the nervous system | 4,216 | 0.23 |
| | Neurodevelopmental abnormality | 3,047 | 0.55 |
| | Motor delay | 1,150 | 1.52 |
| bottom | **Delayed fine motor development** | **71** | **4.31** |

Going up, terms get more general and almost every gene has them. Going down, terms get rarer. Jaccard treats all of these as "1 term". The IC scores use the difference.

**SimGIC** = Jaccard with IC weights: (IC of shared terms) / (IC of all terms in either set). A shared general term adds almost nothing, a shared rare term adds a lot. It was introduced for Gene Ontology terms (Pesquita et al. 2008); applying it to HPO is our own adaptation.

**Resnik best match** (the idea behind Phenomizer; the p-value is added separately, see below). For each patient term: take the term itself and every more general term above it, keep those the gene also has, and take the highest IC. The score is the mean over the patient's terms. The gene's term count is **not** in the formula, so extra gene terms do not lower the score. Raw values are in IC units (0 to ln of the number of genes, about 8.57), so we also give a scaled value (`hpo_resnik_norm` = Resnik / ln(N), N counted from the file). It only changes the scale, not the gene order. Do not expect values near 1: the scaled value is the mean IC of the best matches divided by the largest possible IC, and most symptoms are shared by many genes.

**P-value** (`hpo_resnik_pvalue`, in the spirit of Phenomizer). Why we added it: the percentile only says how a gene ranks among all genes. It does not say whether the match could be by chance, and a gene with many terms can get a high score even from random terms. How it works: we draw 1,000 random sets of HPO terms, each the same size as the patient's term list (fixed seed, so the result is repeatable), and score each set against the gene. p = (number of random sets with a score >= the real score + 1) / 1,001. The smallest possible value is 0.001. A small p (for example below 0.05) means the match is unlikely to be by chance. A gene with many terms also gets high scores from random terms, so it needs a stronger match to get a small p. This is why a gene can have a high percentile but a large p-value: in the pipeline test patient, FBN1 has percentile 0.99 but p = 0.81. The p-value is calculated only for the genes of the patient's variants, not for all genes, because it is slow. When several genes are tested, one or two can be below 0.05 by chance (we do not correct for this).

**Percentile** = share of all HPO genes with a lower score for this patient (0 to 1). It puts every score on the same scale and keeps the same gene order. The same is done for Jaccard and SimGIC.

## 4. Method

1. **Clean the patient terms** (`hpo_parser.py`): keep only terms with `excluded == False`; update old ids (alt_id) and retired ids (with the replacement named in `hp.obo`); drop unknown or badly formatted codes and count them; remove duplicates.
2. **Gene terms** (`gene_phenotype_mapping.py`): gene -> set of HPO terms from `phenotype_to_genes.txt`.
3. **Jaccard** (`phenotype_jaccard.py`): A = patient terms, B = gene terms, as in the proposal. The patient terms are not expanded to the more general terms above them.
4. **IC-based scores** (`phenotype_ic_similarity.py`): SimGIC, Resnik, scaled Resnik and the percentiles, calculated against all HPO genes.
5. **P-value** (`phenotype_ic_similarity.py`, `resnik_pvalues`): 1,000 random term sets per patient, only for the genes of the variants.
6. **Table** (`phenotype_analysis.py`): one row per variant; the score of a gene is copied to all its variants.

Resnik was added next to Jaccard, not instead of it, because the proposal defines Jaccard. Phenomizer (Köhler et al. 2009) brought IC-based scores to HPO diagnosis and added p-values; so we also added p-values (a simpler version, with random term sets) to see whether a score could be by chance.

**Why Resnik for our task.** Jaccard (and Cosine) measure how much two whole profiles overlap, so extra terms on either side lower the score. That suits comparing two complete profiles of similar size, for example one disease with another. Resnik best match asks a different question: how well is each of the patient's symptoms explained by the gene? Extra terms of the gene do not lower the score (they can even raise it a little, see section 7). Our task is exactly this: a patient with a few terms against genes with tens to hundreds of terms. This is the main reason we use Resnik. Our own test agrees: weighting the terms by IC alone (SimGIC) barely helped (top 10: 29.5% vs 26.4% for Jaccard), while Resnik, which drops the penalty for extra gene terms, reached 72.4% (section 6). So the best score depends on the task, and Resnik is not better in general: in a disease-to-disease task, Köhler (2018) found Resnik, Cosine and Jaccard about equally good.


## 5. Example: CRELD1 patient (Phenopacket Store, PMID 37947183, family F3, individual P4)

This patient is a public test case. It only shows how the scores behave and is not project data. All numbers below are printed by `python -m modules.phenotype_example data/raw data/raw/all_phenopackets.zip`. It is a different patient from the same paper than the pipeline test patient in `data/processed/` (family F4, individual P5), chosen because it has only 7 symptoms and is easy to follow by hand. CRELD1 has 399 HPO terms and all 7 symptoms of the patient:

| Symptom | Genes with it | IC |
|---|---|---|
| Global developmental delay | 2,092 | 0.93 |
| Hypotonia | 1,969 | 0.99 |
| Delayed speech and language development | 1,242 | 1.45 |
| Macrocephaly | 486 | 2.39 |
| Esotropia | 213 | 3.21 |
| Febrile seizure (within the age range of 3 months to 6 years) | 177 | 3.40 |
| Delayed fine motor development | 71 | 4.31 |

- **Jaccard:** 7 / 399 = **0.0175**, CRELD1 is rank **468.5** of 5,283 (average rank for ties). The best Jaccard gene, FMN2, has 41 terms and shares only 3 of the 7 (3 / 45 = 0.067), so a gene that explains less than half of the symptoms scores about 4 times higher than the gene that explains all of them.
- **Resnik:** sum of the 7 IC values = 16.68, divided by 7 = **2.38**; scaled 2.38 / 8.57 = **0.28**. CRELD1 shares the best score with two other genes (average rank **2**).

Global developmental delay and hypotonia appear in about 40% of all genes, so they do not point to one gene. Delayed fine motor development (71 genes) narrows the list. Resnik turns "rare shared symptoms count more" into a number.

## 6. Test on known cases (public benchmark, not project data)

To choose between the scores we used a public benchmark that is separate from our project data: Phenopacket Store (10,377 patients with a known causal gene). Each patient is one case. We did not use the project data for this on purpose: comparing the methods and deciding which one works better needs many cases with a known answer, and a test set with thousands of cases, each with many genes and variants, gives a much more reliable result than the few patients of the project. 10,178 could be scored (at least one present HPO term and exactly one causal gene, listed in HPO). For each case we ranked all 5,283 genes and looked at the rank of the causal gene. **The 26% and 72% are the share of cases where the causal gene was in the top 10, not score values.**

| Method | Top 1 | Top 10 | Top 50 | Median rank |
|---|---|---|---|---|
| Jaccard | 10.5% | 26.4% | 45.0% | 68 |
| SimGIC | 12.3% | 29.5% | 48.1% | 57 |
| Resnik | 45.4% | 72.4% | 85.9% | 1.5 |

We compare the methods by the rank of the known causal gene, not by p-values: the rank measures directly whether the method finds the right gene and is on the same scale for all methods, while a p-value only says whether a score could be by chance. To test whether the difference in ranks is real, we used the Wilcoxon signed-rank test for paired data (both methods rank the causal gene in the same cases), a rank-based test that needs no normal distribution (as in Köhler 2018). Three pairs were compared, so the p-values were corrected with the Bonferroni method (multiplied by 3).

| Comparison | First method better | Worse | Same rank | p (one-sided, Bonferroni) | Difference in top-10 share (95% CI) |
|---|---|---|---|---|---|
| Resnik vs Jaccard | 8,511 | 763 | 904 | < 1e-300 | +46.0 points (45.0 to 47.1) |
| Resnik vs SimGIC | 8,317 | 751 | 1,110 | < 1e-300 | +42.9 points (41.9 to 44.0) |
| SimGIC vs Jaccard | 5,927 | 2,559 | 1,692 | < 1e-300 | +3.1 points (2.6 to 3.5) |

The confidence interval of the difference is a paired bootstrap (the same cases are drawn for both methods, 2,000 rounds). The test compares methods over many cases; the per-gene p-value (`hpo_resnik_pvalue`) answers a different question for one patient, so one does not replace the other.

Jaccard also gets worse for genes with many terms: the median rank of the causal gene was 6.5 for the quarter of genes with the fewest HPO terms and 190 for the quarter with the most (Resnik: 2 and 1).

All numbers in this section and in section 7 were made with `modules/validate_phenotype_scores.py` (Phenopacket Store release 0.1.27, HPO release 2026-12-09) and `modules/summarize_validation.py`:

```bash
python -m modules.validate_phenotype_scores --zip data/raw/all_phenopackets.zip --hpo-dir data/raw --out data/processed/validation --n 0 --workers 2
python -m modules.summarize_validation data/processed/validation/per_case.csv 144
```

`--n 0` uses all cases (about 25 minutes with 2 workers). The tables and the figures (`benchmark_topk.png`, `benchmark_wilcoxon.png`) are saved in `results/benchmark/`. The Phenopacket Store zip and the per-case file are not stored in git.

## 7. Limits

- **Gene size** (number of HPO terms of a gene, section 3). Jaccard loses when the causal gene has many terms (section 6: median rank 6.5 for the smallest quarter of genes, 190 for the largest). For genes with 144 terms or fewer the two methods are close (top 10: Jaccard 69.5%, Resnik 65.5%). Resnik has an effect in the other direction (median correlation between score and number of terms: 0.73 for Resnik, 0.33 for Jaccard): a gene with more terms has more chances to share a rare term with the patient. In our test the causal genes had more terms than average (median 348 against 144 for all genes), which helps Resnik, so for a rarely studied gene with few terms the difference may be smaller. Looking at the Jaccard rank next to the Resnik rank, and checking genes with few terms by hand, helps to catch this. The effect of the number of terms on similarity scores is a known problem (Köhler 2018; Kulmanov and Hoehndorf 2017).
- The test cases are not independent: the 10 most frequent causal genes make up 23.6% of them.
- Gene level only. HPO annotations and Phenopacket Store may partly share literature sources, and Phenopacket Store is cleaner than real clinical data (its cases come from published reports).
- A patient with very general terms only gets low scores and a weak ranking.
- The project case is simulated. In a simulated case the symptoms may fit the causal gene more cleanly than in real clinical data, which is usually noisier (missing, extra or very general terms), so the result there may look better than in practice.
- Many variants are in genes that HPO does not list; they stay NA (section 2).

## 8. For the scoring step (Module 4)

- Input H: `hpo_resnik_percentile` (0-1, same meaning for every patient). `hpo_resnik_pvalue` is not part of H; it can be used as a reliability check (for example flag a variant when p > 0.05). Alternative for the sensitivity analysis: `hpo_resnik_norm`.
- Rows with `hpo_missing_flag == True` have NA; keep them flagged, never replace them with 0.

## 9. Not done / future work

- Likelihood-ratio scores as in LIRICAL need how often each symptom occurs in each disease (from `phenotype.hpoa`; we use this file only for disease names) and are not used. No external benchmark (Exomiser, LIRICAL) was run.
- Disease-level scoring (patient against each disease, gene score = best disease, as in Phenomizer) was not used; we score genes directly.
- Ranking by the Resnik p-value instead of the raw score was not used; the p-value only shows whether a score could be by chance.
- Only human gene-phenotype data (HPO) is used. Exomiser also uses mouse and zebrafish phenotypes and the protein interaction network, so it can rank genes that are not yet linked to a human disease (Smedley et al., 2015). Adding such data is possible future work.
- Some tools use machine learning: Exomiser combines its phenotype and variant scores with a logistic regression model, and AI-MARRVEL uses a random-forest model trained on variants from thousands of diagnosed cases. Such models need large training sets and are outside the scope of this project; our scores could be one input feature for them.
- An independent test on real clinical data is still missing.

## References

- Resnik, P. (1995). Using information content to evaluate semantic similarity in a taxonomy. IJCAI. https://ijcai.org/proceedings/1995/59
- Köhler, S. et al. (2009). Clinical diagnostics in human genetics with semantic similarity searches in ontologies (Phenomizer). Am J Hum Genet 85:457-464. https://pubmed.ncbi.nlm.nih.gov/19800049/
- Pesquita, C. et al. (2008). Metrics for GO based protein semantic similarity: a systematic evaluation. BMC Bioinformatics 9(Suppl 5):S4. https://doi.org/10.1186/1471-2105-9-S5-S4 (SimGIC)
- Robinson, P. N. et al. (2020). Interpretable clinical genomics with a likelihood ratio paradigm (LIRICAL). Am J Hum Genet 107(3):403-417. https://doi.org/10.1016/j.ajhg.2020.06.021
- Köhler, S. (2018). Improved ontology-based similarity calculations using a study-wise annotation model. Database 2018:bay026. https://doi.org/10.1093/database/bay026
- Kulmanov, M. and Hoehndorf, R. (2017). Evaluating the effect of annotation size on measures of semantic similarity. J Biomed Semantics 8:7.
- Smedley, D. et al. (2015). Next-generation diagnostics and disease-gene discovery with the Exomiser. Nat Protoc 10(12):2004-2015.
- Masino, A. J. et al. (2014). Clinical phenotype-based gene prioritization: an initial study using semantic similarity and the human phenotype ontology. BMC Bioinformatics 15:248. https://doi.org/10.1186/1471-2105-15-248
- Mao, D. et al. (2024). AI-MARRVEL: a knowledge-driven AI system for diagnosing Mendelian disorders. NEJM AI 1(5). https://doi.org/10.1056/AIoa2300009
- Jacobsen, J. O. B. et al. (2022). Phenotype-driven approaches to enhance variant prioritization and diagnosis of rare disease. Hum Mutat 43(8):1071-1081. https://doi.org/10.1002/humu.24380
