"""Phenotype similarity between one patient and one gene (Task 3).

What this file does:
It answers one question: "How much do the patient's symptoms look like the
symptoms that are known for this gene?" The answer is a number from 0 to 1
(Jaccard similarity). 0 = nothing in common, 1 = exactly the same symptoms.

Jaccard = (terms in BOTH sets) / (terms in EITHER set)

- Set A = HPO terms the patient HAS (excluded terms are removed before, see
  hpo_parser.py). Set B = HPO terms of the gene (see gene_phenotype_mapping.py).
- If no score can be made, the result is None (NA), never 0 (see
  phenotype_analysis.py).
- Known limit: a gene with many terms gets a lower score, so Jaccard is weak
  for our task (why: docs/phenotype_similarity.md, section 4).
"""

from modules.gene_phenotype_mapping import get_gene_terms


def jaccard(set_a, set_b):
    # Jaccard = shared terms / all different terms in both sets.
    #   top    (pay)   : terms patient and gene have in common
    #   bottom (payda) : terms in the patient OR the gene (each counted once)
    # Example: patient has 3 terms, gene has 5, they share 3 -> 3 / 5 = 0.6
    # Weak point: every term counts the same, and the bottom grows with the
    # number of terms of the gene (see the limits in the docs).
    # Returns None if both sets are empty.
    union = set_a | set_b
    if len(union) == 0:
        return None
    return len(set_a & set_b) / len(union)


def clean_terms(terms):
    # Turn any list of HPO ids into a clean set (no empty values, no spaces)
    cleaned = set()
    for term in terms:
        if term is None:
            continue
        text = str(term).strip()
        if text != "" and text.lower() != "nan":
            cleaned.add(text)
    return cleaned


def score_gene(patient_terms, mapping, gene_symbol):
    # Score one gene. Always returns a dict with the same keys, so the caller needs no special cases.
    patient = clean_terms(patient_terms)

    result = {
        "hpo_similarity": None,       # the score (None = not available)
        "patient_hpo_count": len(patient),
        "gene_hpo_count": None,
        "intersection_count": None,
        "shared_terms": None,         # shared HPO ids joined with ";"
        "hpo_status": None,           # ok / no_patient_hpo / no_gene / gene_not_in_hpo
    }

    # Case 1: the patient has no usable HPO terms, so nothing can be compared
    if len(patient) == 0:
        result["hpo_status"] = "no_patient_hpo"
        return result

    # Case 2: the gene is missing or not in the HPO file
    gene_terms, status = get_gene_terms(mapping, gene_symbol)
    if gene_terms is None:
        result["hpo_status"] = status
        return result

    # Case 3: normal case, we can calculate the score
    shared = patient & set(gene_terms)
    result["hpo_similarity"] = jaccard(patient, set(gene_terms))
    result["gene_hpo_count"] = len(gene_terms)
    result["intersection_count"] = len(shared)
    result["shared_terms"] = ";".join(sorted(shared))
    result["hpo_status"] = "ok"
    return result
