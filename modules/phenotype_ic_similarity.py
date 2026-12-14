"""Extra phenotype scores for Task 3, based on information content (IC).

The score defined in the proposal is the plain Jaccard (phenotype_jaccard.py).
It has two weak points: (1) every HPO term counts the same, so sharing the very
general term "Abnormality of the cardiovascular system" is worth as much as
sharing the very rare term "Secundum atrial septal defect"; (2) extra terms of
the gene lower the score, so genes with many terms lose. SimGIC fixes only (1).
Resnik fixes both: it asks how well each patient term is explained by the gene,
and extra gene terms do not lower it (why this fits our task: docs section 4).

  hpo_simgic             Jaccard where every term counts with its IC instead of 1.
  hpo_resnik             For every patient term, take the most informative term
                         the gene also has (itself or a more general one), then
                         average these IC values. This is the idea of Phenomizer.
  hpo_resnik_norm  hpo_resnik / ln(number of genes), the highest IC a term
                         can have. Puts Resnik roughly on a 0..1 scale.
  hpo_resnik_pvalue      Chance that random terms score as high (see resnik_pvalues()).
  *_percentile           Fraction of all HPO genes this gene beats (0 = none,
                         1 = all), so scores can be compared between patients.
                         Needed by Module 4.

IC(term) = -ln(genes with this term / all genes). A term almost every gene
has gets IC near 0 (sharing it tells us nothing). A term only 2 genes have
gets a high IC. IC is computed from the gene file itself.

More general terms: HPO is a tree ("Secundum ASD" is a more specific form of
"Atrial septal defect", which is a more specific form of "Abnormality of the
cardiac septum", and so on up to the top). The gene file already lists the more
general terms of each gene, so we only add them for the PATIENT terms. They come
from the is_a lines of hp.obo.

Rules: hpo_similarity (Jaccard) stays in the table, it is the score of the
proposal. hpo_resnik_percentile is the input H for Module 4 (evidence:
docs/phenotype_similarity.md, section 6). Missing stays NA, never 0.
Limit: Resnik slightly favours genes with many terms (docs section 7).
"""

import math
import random

import pandas as pd

from modules.phenotype_jaccard import jaccard


def load_term_parents(obo_path):
    # Read hp.obo and return a dictionary: term -> set of the terms just above it.
    # In the file, every term is a block that starts with "[Term]". Inside the
    # block, "id: HP:0000001" names the term and "is_a: HP:0000118 ! name"
    # names the term just above. We only need these two kinds of lines.
    parents = {}
    current = None
    with open(obo_path, encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if line == "[Term]":
                current = None                       # a new block starts
            elif line.startswith("id: HP:"):
                current = line[4:].strip()           # "id: HP:0000001" -> "HP:0000001"
                parents.setdefault(current, set())
            elif line.startswith("is_a: HP:") and current is not None:
                parents[current].add(line.split()[1])  # the code right after "is_a:"
    return parents


def build_ancestors(parents):
    # For every term: the set of the term itself plus all more general terms above it.
    # Example: ancestors["Secundum ASD"] = {Secundum ASD, ASD, Cardiac septum..., ..., root}
    # We compute each term once and remember it (memo), because many terms
    # share the same terms above them.
    memo = {}                            # term -> the terms above it (already computed)

    def collect(term):
        # Recursive function: it calls itself for each term above, so it climbs
        # the HPO tree step by step until it reaches the top (nothing above).
        if term in memo:                 # already computed -> reuse it
            return memo[term]
        result = {term}                  # a term counts as its own general term (set = list without duplicates)
        for parent in parents.get(term, ()):    # go through the terms just above
            result |= collect(parent)    # add that term and everything above it
        memo[term] = frozenset(result)   # remember the result
        return memo[term]

    for term in parents:                 # compute it for every term of hp.obo
        collect(term)
    return memo


def compute_information_content(mapping):
    # IC (information content) = -ln(genes with the term / all genes).
    # A term that almost every gene has gets IC close to 0 (not informative),
    # a rare term gets a high IC. Genes are counted from the file, nothing is fixed.
    # mapping: dict gene -> set of HPO terms (from gene_phenotype_mapping).
    n_genes = len(mapping)
    genes_with_term = {}                         # term -> number of genes that have it
    for terms in mapping.values():               # one gene at a time
        for term in terms:                       # every term of this gene
            genes_with_term[term] = genes_with_term.get(term, 0) + 1   # count one more gene
    ic = {}                                      # term -> information content
    for term, count in genes_with_term.items():  # count = how many genes have this term
        # rare term -> high IC, very common term -> IC near 0
        ic[term] = -math.log(count / n_genes)
    return ic


def simgic(patient_set, gene_set, ic):
    # IC-weighted Jaccard: (IC of shared terms) / (IC of all terms in either set).
    # Returns None when the union has no information at all (nothing to compare).
    union_weight = sum(ic.get(term, 0.0) for term in patient_set | gene_set)
    if union_weight == 0:
        return None
    shared_weight = sum(ic.get(term, 0.0) for term in patient_set & gene_set)
    return shared_weight / union_weight


def resnik_best_match(patient_terms, gene_set, ancestors, ic):
    # Resnik best-match average. For each patient term:
    #   1. take the term itself and every MORE GENERAL term above it in the
    #      HPO tree (e.g. Delayed fine motor development -> Motor delay ->
    #      Neurodevelopmental delay -> ... -> Phenotypic abnormality)
    #   2. keep only those that the gene also has
    #   3. take the one with the highest IC (the most specific shared term)
    # The score is the mean of these IC values over all patient terms.
    # A patient term with no shared term adds 0 to the sum (it still counts
    # in the division). The number of terms of the gene is NOT in the formula.
    if not patient_terms:
        return None
    total = 0.0                          # sum of the best IC values of all patient terms
    for term in patient_terms:           # go through the patient's terms one by one
        # the term itself + every more general term above it in the HPO tree
        # (if the term is not in the tree file, use only the term itself)
        candidates = ancestors.get(term, frozenset([term]))

        best = 0.0                       # best IC found so far for THIS patient term
        for candidate in candidates:     # check each of these terms one by one
            if candidate in gene_set:    # does the gene also have this term?
                if ic.get(candidate, 0.0) > best:   # more informative than the best so far?
                    best = ic[candidate]            # yes -> remember it
        total += best                    # add the best IC of this patient term to the sum
                                         # (stays 0 if the gene shares no term at all)
    return total / len(patient_terms)    # mean over the patient's terms


def resnik_pvalues(patient_terms, genes, mapping, ancestors, ic, observed, n_random=1000, seed=42):
    # P-value of the Resnik score from random term sets, in the spirit of Phenomizer.
    # Question: "If the patient had n RANDOM HPO terms instead of the real ones,
    # how often would this gene get a Resnik score at least as high as the real one?"
    #   patient_terms : the patient's real terms (only their number is used here)
    #   genes         : the genes to test (genes of the patient's variants)
    #   observed      : dict gene -> real Resnik score of the patient
    # p = (number of random sets with a score >= the real score + 1) / (n_random + 1)
    # A small p (for example below 0.05) means the match is unlikely to be by chance.
    # The smallest possible p is 1 / (n_random + 1). Returns a dict gene -> p-value.
    n_terms = len(set(patient_terms))
    pool = sorted(ic.keys())                 # terms that at least one gene has
    if n_terms == 0 or n_terms > len(pool):
        return {}
    rng = random.Random(seed)                # fixed seed: same input gives the same p-values
    at_least_as_high = {}                    # gene -> number of random sets that scored >= real
    for gene in genes:
        at_least_as_high[gene] = 0
    for _ in range(n_random):                # one random patient per round
        random_terms = rng.sample(pool, n_terms)
        for gene in genes:                   # score this random patient against every tested gene
            value = resnik_best_match(random_terms, mapping[gene], ancestors, ic)
            if value >= observed[gene] - 1e-12:     # small margin for rounding of decimals
                at_least_as_high[gene] += 1
    result = {}
    for gene in genes:
        result[gene] = (at_least_as_high[gene] + 1) / (n_random + 1)
    return result


def percentile_of_best(values):
    # values: pandas Series of scores (one per gene).
    # Percentile = share of genes with a LOWER score than this gene (0 to 1).
    # It makes different methods comparable and is the input for H in Module 4.
    # Returns for each gene the fraction of genes with a STRICTLY lower score.
    # Genes with the same score get the same percentile, and the lowest genes
    # get 0. rank(method="min") gives 1 to the lowest group, so we subtract 1.
    return (values.rank(method="min") - 1) / len(values)


def score_all_genes(patient_terms, mapping, ancestors, ic):
    # Score the patient against EVERY gene of the HPO file once.
    # We need all genes (not only the genes of the patient's variants) because
    # percentiles say "how does this gene compare with all other genes".
    # Returns a DataFrame indexed by gene symbol with 7 columns, or an empty
    # DataFrame when the patient has no usable HPO terms.
    columns = ["hpo_percentile", "hpo_simgic", "hpo_simgic_percentile",
               "hpo_resnik", "hpo_resnik_norm", "hpo_resnik_percentile"]
    patient_set = set(patient_terms)
    if not patient_set:
        return pd.DataFrame(columns=["jaccard"] + columns)

    jaccard_values, simgic_values, resnik_values = {}, {}, {}   # gene -> score
    for gene, gene_set in mapping.items():   # one gene at a time (all genes of the HPO file)
        jaccard_values[gene] = jaccard(patient_set, gene_set)
        simgic_values[gene] = simgic(patient_set, gene_set, ic)
        resnik_values[gene] = resnik_best_match(sorted(patient_set), gene_set, ancestors, ic)

    table = pd.DataFrame({
        "jaccard": pd.Series(jaccard_values, dtype="float64"),
        "hpo_simgic": pd.Series(simgic_values, dtype="float64"),
        "hpo_resnik": pd.Series(resnik_values, dtype="float64"),
    })
    # hpo_resnik_norm = hpo_resnik / ln(number of genes in the file).
    # ln(N) is the highest possible IC (a term that only one gene has),
    # 8.57 for 5283 genes. N is counted from the file, so no number is hard-coded.
    # This only puts Resnik on a 0-1 scale next to Jaccard; the gene order is unchanged.
    # With fewer than 2 genes there is no scale, so the result is NA.
    n_genes = len(mapping)
    table["hpo_resnik_norm"] = table["hpo_resnik"] / math.log(n_genes) if n_genes > 1 else float("nan")
    table["hpo_percentile"] = percentile_of_best(table["jaccard"])
    table["hpo_simgic_percentile"] = percentile_of_best(table["hpo_simgic"])
    table["hpo_resnik_percentile"] = percentile_of_best(table["hpo_resnik"])
    return table[["jaccard"] + columns]
