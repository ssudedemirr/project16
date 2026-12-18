"""Worked examples for docs/phenotype_similarity.md (Module 3), sections 3 and 5.

Prints the two example tables of the document, so every number there comes from this code:
  1. Information content (IC) of "Delayed fine motor development" and of more general terms above it
  2. The CRELD1 example patient (Phenopacket Store, PMID 37947183, family F3, individual P4):
     IC of each symptom, Jaccard and Resnik score of CRELD1 and their ranks among all genes

Only public data is used (HPO files and the Phenopacket Store zip). No EGA data.

Run from the repo root:
    python -m modules.phenotype_example data/raw data/raw/all_phenopackets.zip
(first value: folder with hp.obo and phenotype_to_genes.txt, second value: the Phenopacket Store zip)
"""
import json
import math
import sys
import zipfile

import pandas as pd

from modules import gene_phenotype_mapping as gpm
from modules import hpo_parser
from modules import phenotype_ic_similarity as ps

# Example 1: the term and the more general terms above it (from general to specific)
TERM_CHAIN = ["HP:0000118",   # Phenotypic abnormality
              "HP:0000707",   # Abnormality of the nervous system
              "HP:0012759",   # Neurodevelopmental abnormality
              "HP:0001270",   # Motor delay
              "HP:0010862"]   # Delayed fine motor development

# Example 2: the example patient and its gene
EXAMPLE_CASE = "PMID_37947183_Family_F3_individual_P4.json"
EXAMPLE_GENE = "CRELD1"


def read_term_names(obo_path):
    # HPO id -> term name, read from hp.obo
    names = {}
    current_id = None
    for line in open(obo_path, encoding="utf-8"):
        if line.startswith("id: HP:"):
            current_id = line[4:].strip()
        elif line.startswith("name: ") and current_id is not None:
            names[current_id] = line[6:].strip()
    return names


def count_genes_per_term(mapping):
    # HPO id -> number of genes that have this term
    counts = {}
    for gene in mapping:
        for term in mapping[gene]:
            counts[term] = counts.get(term, 0) + 1
    return counts


def read_example_case(zip_path):
    # Present and excluded HPO terms of the example patient, as a table like patient_phenotypes.csv
    archive = zipfile.ZipFile(zip_path)
    for name in archive.namelist():
        if name.endswith(EXAMPLE_CASE):
            doc = json.loads(archive.read(name))
            rows = []
            for feature in doc.get("phenotypicFeatures", []):
                rows.append({"hpo_id": feature["type"]["id"],
                             "excluded": bool(feature.get("excluded", False))})
            return pd.DataFrame(rows)
    return None


def main(hpo_dir, zip_path):
    # Load the HPO files once
    mapping, report = gpm.load_gene_phenotype_mapping(hpo_dir + "/phenotype_to_genes.txt")
    ic = ps.compute_information_content(mapping)
    ancestors = ps.build_ancestors(ps.load_term_parents(hpo_dir + "/hp.obo"))
    ontology = hpo_parser.load_hpo_ontology(hpo_dir + "/hp.obo")
    names = read_term_names(hpo_dir + "/hp.obo")
    counts = count_genes_per_term(mapping)
    n_genes = len(mapping)
    print("Genes in the HPO file:", n_genes)
    print("Largest possible IC = ln(number of genes):", round(math.log(n_genes), 2))

    # Example 1: IC from general to specific
    print("\n## Example 1: information content (IC) of a term and the terms above it\n")
    print("| Term | Genes with the term (of " + str(n_genes) + ") | IC |")
    print("|---|---|---|")
    for term in TERM_CHAIN:
        print("| " + names[term] + " | " + str(counts.get(term, 0)) + " | " + str(round(ic[term], 2)) + " |")

    # Example 2: the CRELD1 patient
    table = read_example_case(zip_path)
    if table is None:
        print("Example case not found in", zip_path)
        return
    terms, term_report = hpo_parser.prepare_patient_terms(table, ontology)
    gene_terms = mapping[EXAMPLE_GENE]
    print("\n## Example 2: " + EXAMPLE_CASE + " (gene " + EXAMPLE_GENE + ")\n")
    print("Present HPO terms:", len(terms), "| HPO terms of " + EXAMPLE_GENE + ":", len(gene_terms))

    # symptoms sorted from common (low IC) to rare (high IC)
    rows = []
    for term in terms:
        rows.append({"symptom": names.get(term, term), "genes_with_it": counts.get(term, 0),
                     "IC": round(ic.get(term, 0.0), 2), "gene_has_it": term in gene_terms})
    symptoms = pd.DataFrame(rows).sort_values("genes_with_it", ascending=False)
    print(symptoms.to_markdown(index=False))

    # scores of all genes for this patient
    scores = ps.score_all_genes(terms, mapping, ancestors, ic)
    jaccard = scores["jaccard"]
    resnik = scores["hpo_resnik"]

    # Jaccard: rank of CRELD1 (average rank for ties, as in the benchmark) and the best Jaccard gene
    jaccard_rank = jaccard.rank(ascending=False, method="average")[EXAMPLE_GENE]
    best_gene = jaccard.idxmax()
    shared_with_best = len(set(terms) & mapping[best_gene])
    print("\nJaccard of " + EXAMPLE_GENE + ":", round(jaccard[EXAMPLE_GENE], 4), "| rank:", jaccard_rank, "of", n_genes)
    print("Best Jaccard gene:", best_gene, "| score:", round(jaccard[best_gene], 3),
          "| its HPO terms:", len(mapping[best_gene]), "| shared with the patient:", shared_with_best, "of", len(terms))

    # Resnik: raw, scaled and rank (ties share the average rank)
    resnik_rank = resnik.rank(ascending=False, method="average")[EXAMPLE_GENE]
    n_same = int((resnik == resnik[EXAMPLE_GENE]).sum())
    print("Resnik of " + EXAMPLE_GENE + ":", round(resnik[EXAMPLE_GENE], 2),
          "| scaled (Resnik / ln N):", round(resnik[EXAMPLE_GENE] / math.log(n_genes), 2),
          "| rank:", resnik_rank, "| genes with the same score:", n_same)


if __name__ == "__main__":
    if len(sys.argv) != 3:
        print("Usage: python -m modules.phenotype_example HPO_FOLDER PHENOPACKET_ZIP")
        sys.exit(1)
    main(sys.argv[1], sys.argv[2])
