"""Phenotype analysis: gives every variant an HPO similarity score (Task 3).

What this file does, in one picture:
    annotated_variants.csv   (from the annotation step: which gene each variant is in)
    patient_phenotypes.csv   (the patient's symptoms as HPO codes)
    phenotype_to_genes.txt   (which symptoms are known for each gene)
    hp.obo                   (the HPO dictionary, used to check the codes)
              |
              v
    hpo_similarity.csv       (one row per variant: how well the patient's symptoms
                              match the symptoms of the gene that variant is in)

How the score is made:
1. Clean the patient's HPO codes (hpo_parser.py).
2. For every different gene in the variant table, compare the patient's codes
   with the gene's codes (phenotype_jaccard.py, Jaccard 0..1).
3. Also score the patient against every gene of the HPO file: Resnik, scaled
   Resnik, SimGIC and percentiles (phenotype_ic_similarity.py).
4. For the genes of the variants: p-value of the Resnik score from random
   term sets (phenotype_ic_similarity.py).
5. Copy the gene's scores to every variant that is in that gene.

Important rules:
- Missing stays missing. A variant without a gene, or a gene that HPO does not
  know, gets an EMPTY score (NA) and a reason in hpo_status. It never gets 0,
  because 0 would mean "we compared and nothing matched".
- The score belongs to the gene. Two variants in the same gene always get the
  same score. HPO cannot tell them apart.
- We use the column "gene" (the gene Ensembl VEP picked for the variant).
  The column "genes_affected" lists all overlapping genes, but one variant
  should have one score, so we do not use it here.
- This module expects ONE patient per table. The sample_id is taken from the
  annotated table so that the next steps can join the tables safely.
"""

import json
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

from modules.gene_phenotype_mapping import (
    hpo_file_provenance,
    load_disease_names,
    load_gene_disease_mapping,
    load_gene_phenotype_mapping,
    normalize_gene_symbol,
)
from modules.hpo_parser import load_hpo_ontology, prepare_patient_terms
from modules.phenotype_ic_similarity import (
    build_ancestors,
    compute_information_content,
    load_term_parents,
    resnik_pvalues,
    score_all_genes,
)
from modules.phenotype_jaccard import score_gene

# The project folder is one level above modules/
PROJECT_DIR = Path(__file__).resolve().parents[1]

# Default file locations (all relative to the project folder)
DEFAULT_ANNOTATED = PROJECT_DIR / "data" / "processed" / "annotated_variants.csv"
DEFAULT_PHENOTYPES = PROJECT_DIR / "data" / "processed" / "patient_phenotypes.csv"
DEFAULT_GENE_FILE = PROJECT_DIR / "data" / "raw" / "phenotype_to_genes.txt"
DEFAULT_OBO = PROJECT_DIR / "data" / "raw" / "hp.obo"
# Optional: genes_to_disease.txt (HPO download). Only adds the disease columns, no score uses it.
DEFAULT_DISEASE_FILE = PROJECT_DIR / "data" / "raw" / "genes_to_disease.txt"
# Optional: phenotype.hpoa (HPO download). Only used to show disease names instead of codes.
DEFAULT_DISEASE_NAMES_FILE = PROJECT_DIR / "data" / "raw" / "phenotype.hpoa"
DEFAULT_OUTPUT = PROJECT_DIR / "data" / "processed" / "hpo_similarity.csv"

# The columns of the output file, in this order
# hpo_similarity (plain Jaccard) is the score defined in the proposal.
# hpo_resnik_percentile is the input H for Module 4.
# The IC-based scores (Resnik, SimGIC, percentiles, p-value) come from phenotype_ic_similarity.py.
OUTPUT_COLUMNS = [
    "sample_id", "variant_key", "hpo_gene",
    # the three main scores side by side: Jaccard, Resnik (raw), Resnik (0-1 scaled)
    "hpo_similarity", "hpo_resnik", "hpo_resnik_norm",
    "hpo_resnik_percentile", "hpo_resnik_pvalue", "hpo_percentile", "hpo_simgic", "hpo_simgic_percentile",
    "patient_hpo_count", "gene_hpo_count", "intersection_count", "shared_terms",
    # extra information from genes_to_disease.txt (not a score; NA when the file or the gene is missing)
    "hpo_disease_count", "hpo_diseases", "hpo_disease_names",
    "hpo_status", "hpo_missing_flag", "hpo_version",
]

# The IC-based columns (from score_all_genes() and resnik_pvalues())
EXTRA_SCORE_COLUMNS = ["hpo_percentile", "hpo_simgic", "hpo_simgic_percentile",
                       "hpo_resnik", "hpo_resnik_norm", "hpo_resnik_percentile", "hpo_resnik_pvalue"]

# Columns that the annotated table must have, otherwise we cannot continue
REQUIRED_COLUMNS = ["sample_id", "variant_key", "gene"]


def calculate_hpo_similarity(annotated, patient_terms, mapping, hpo_version=None, gene_scores=None,
                             disease_mapping=None, disease_names=None):
    # Build the HPO similarity table: one row per variant of the annotated table.
    #   annotated     : DataFrame from the annotation step
    #   patient_terms : clean list of HPO codes (from hpo_parser.prepare_patient_terms)
    #   mapping       : dict gene -> set of HPO codes (from gene_phenotype_mapping)
    #   hpo_version   : text written into every row, so the result can be traced back
    #   gene_scores   : optional DataFrame from phenotype_ic_similarity.score_all_genes()
    #                   (IC-based scores for all genes). If it is None, the
    #                   IC-based columns stay empty (NA) and the Jaccard score
    #                   is still delivered.
    #   disease_mapping : optional dict gene -> list of disease ids (from
    #                   load_gene_disease_mapping). If it is None the two disease
    #                   columns stay empty (NA). They are information only, no score uses them.

    # --- Safety checks: stop with a clear message instead of a confusing error later ---
    missing_columns = []                  # required columns we cannot find
    for column in REQUIRED_COLUMNS:       # check every required column
        if column not in annotated.columns:
            missing_columns.append(column)
    if missing_columns:
        raise ValueError("The annotated table has no column(s): " + ", ".join(missing_columns))
    if len(annotated) == 0:
        raise ValueError("The annotated table is empty, nothing to score.")

    # This pipeline works with one patient at a time. If there were two patients
    # in one table, the scores would be mixed up, so we stop.
    samples = annotated["sample_id"].dropna().unique()
    if len(samples) != 1:
        raise ValueError("Expected exactly one sample_id in the annotated table, found "
                         + str(len(samples)) + ": " + str(list(samples)[:5]))
    sample_id = samples[0]

    # --- Score every DIFFERENT gene only once (a gene can appear in many variants) ---
    # The cache is a dictionary: gene name -> result of score_gene().
    cache = {}
    gene_per_row = []
    for raw_gene in annotated["gene"]:
        gene = normalize_gene_symbol(raw_gene)    # strip spaces, upper case, None if empty
        gene_per_row.append(gene)
        if gene not in cache:
            cache[gene] = score_gene(patient_terms, mapping, gene)

    # --- Copy the gene's result to each variant row ---
    rows = []
    for variant_key, gene in zip(annotated["variant_key"], gene_per_row):
        result = cache[gene]
        # Disease information: NA when we have no disease file or the gene is not in it (never 0)
        disease_count = None
        disease_text = None
        disease_name_text = None
        if disease_mapping is not None and gene in disease_mapping:
            disease_count = len(disease_mapping[gene])
            disease_text = ";".join(disease_mapping[gene])
            if disease_names is not None:
                readable = []                            # one name per disease id, same order as the ids
                for disease_id in disease_mapping[gene]:
                    # use the name if phenotype.hpoa has it, otherwise keep the code
                    name = disease_names.get(disease_id, disease_id)
                    if name not in readable:             # OMIM and ORPHA can give the same name twice
                        readable.append(name)
                disease_name_text = "; ".join(readable)
        rows.append({
            "sample_id": sample_id,
            "variant_key": variant_key,
            "hpo_gene": gene,
            "hpo_similarity": result["hpo_similarity"],
            "patient_hpo_count": result["patient_hpo_count"],
            "gene_hpo_count": result["gene_hpo_count"],
            "intersection_count": result["intersection_count"],
            "shared_terms": result["shared_terms"],
            "hpo_disease_count": disease_count,
            "hpo_diseases": disease_text,
            "hpo_disease_names": disease_name_text,
            "hpo_status": result["hpo_status"],
            # True means "no score could be made for this variant"
            "hpo_missing_flag": result["hpo_similarity"] is None,
            "hpo_version": hpo_version,
        })

    table = pd.DataFrame(rows, columns=OUTPUT_COLUMNS)

    # IC-based scores: look the gene up in gene_scores. They are only filled
    # for rows with hpo_status "ok"; every other row stays NA (never 0).
    for column in EXTRA_SCORE_COLUMNS:
        if gene_scores is not None and column in gene_scores.columns:
            table[column] = table["hpo_gene"].map(gene_scores[column])
            table[column] = table[column].where(table["hpo_status"] == "ok")
        else:
            table[column] = float("nan")

    # Make the number columns real numbers. None becomes empty (NA), not 0.
    table["hpo_similarity"] = pd.to_numeric(table["hpo_similarity"], errors="coerce")
    for column in EXTRA_SCORE_COLUMNS:
        table[column] = pd.to_numeric(table[column], errors="coerce")
    for column in ["patient_hpo_count", "gene_hpo_count", "intersection_count", "hpo_disease_count"]:
        table[column] = pd.array(table[column], dtype="Int64")

    # The output must have exactly one row for each input row
    if len(table) != len(annotated):
        raise ValueError("Row count changed: " + str(len(annotated)) + " in, " + str(len(table)) + " out.")
    return table


def run_phenotype_analysis(annotated_path=DEFAULT_ANNOTATED,
                           phenotypes_path=DEFAULT_PHENOTYPES,
                           gene_file=DEFAULT_GENE_FILE,
                           obo_path=DEFAULT_OBO,
                           output_path=DEFAULT_OUTPUT,
                           disease_file=DEFAULT_DISEASE_FILE,
                           disease_names_file=DEFAULT_DISEASE_NAMES_FILE):
    # The whole task from files to file. Returns the finished table.

    # Step 1: read the annotated variants (output of the annotation step)
    annotated_path = Path(annotated_path)
    if not annotated_path.exists():
        raise FileNotFoundError(str(annotated_path) + " not found. Run the annotation step first.")
    annotated = pd.read_csv(annotated_path)

    # Step 2: read the HPO dictionary and the patient's symptoms, and clean the codes
    ontology = load_hpo_ontology(obo_path)
    patient_terms, term_report = prepare_patient_terms(phenotypes_path, ontology)

    # Step 3: read the gene -> symptoms file
    mapping, mapping_report = load_gene_phenotype_mapping(gene_file)

    # Step 3b: optional disease information (gene -> disease ids). Missing file = columns stay NA.
    disease_mapping = None
    if disease_file is not None and Path(disease_file).exists():
        disease_mapping = load_gene_disease_mapping(disease_file)
    else:
        print("Note: genes_to_disease.txt not found, the disease columns stay empty (NA).")
    disease_names = None
    if disease_mapping is not None and disease_names_file is not None and Path(disease_names_file).exists():
        disease_names = load_disease_names(disease_names_file)
    elif disease_mapping is not None:
        print("Note: phenotype.hpoa not found, hpo_disease_names stays empty (NA); the codes are still written.")

    # Step 4a: IC-based scores for ALL genes (Resnik, SimGIC, percentiles).
    # These are optional extras. If something goes wrong here (for example hp.obo
    # cannot be read for the hierarchy), we still deliver the Jaccard score
    # and write the reason into the provenance file instead of stopping.
    extra_error = None
    gene_scores = None
    try:
        ancestors = build_ancestors(load_term_parents(obo_path))
        information_content = compute_information_content(mapping)
        gene_scores = score_all_genes(patient_terms, mapping, ancestors, information_content)
        # p-value of the Resnik score, only for the genes of this patient's variants
        # (random sets are slow for all 5,000+ genes, and only these genes are reported)
        genes_to_test = []
        for raw_gene in annotated["gene"]:
            gene = normalize_gene_symbol(raw_gene)
            if gene in gene_scores.index and gene not in genes_to_test:
                genes_to_test.append(gene)
        observed = gene_scores["hpo_resnik"].to_dict()
        p_values = resnik_pvalues(patient_terms, genes_to_test, mapping, ancestors,
                                  information_content, observed)
        gene_scores["hpo_resnik_pvalue"] = pd.Series(p_values, dtype="float64")
    except Exception as error:                       # keep the Jaccard score alive
        extra_error = type(error).__name__ + ": " + str(error)
        print("WARNING: IC-based scores could not be calculated (" + extra_error + "). "
              "Only the Jaccard score is written.")

    # Step 4b: calculate the Jaccard score and combine everything into one table
    table = calculate_hpo_similarity(annotated, patient_terms, mapping,
                                     hpo_version=ontology["version"], gene_scores=gene_scores,
                                     disease_mapping=disease_mapping, disease_names=disease_names)

    # Step 5: save the table (empty cells mean "not available")
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(output_path, index=False)

    # Step 6: save a small "where did this come from" file next to the table
    patient_terms_info = {}               # report about the patient's terms, without the long lists
    for key, value in term_report.items():          # go through the whole report
        if key not in ("dropped", "replaced"):      # skip the two long lists (counted separately)
            patient_terms_info[key] = value

    status_counts = {}                    # how many variants have each hpo_status (ok, NA, ...)
    for key, value in table["hpo_status"].value_counts().items():
        status_counts[str(key)] = int(value)        # plain text key and plain number for the JSON file

    provenance = {
        "created_utc": datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M"),
        "hpo_ontology_version": ontology["version"],
        "gene_file": hpo_file_provenance(gene_file),
        "method": "Jaccard similarity: patient present HPO terms vs. HPO terms of the gene "
                  "(gene file already includes the more general terms); excluded terms ignored",
        "ic_scores": "hpo_simgic = IC-weighted Jaccard; hpo_resnik = Resnik best-match "
                             "average (patient term -> most informative more-general term the gene has); "
                             "hpo_resnik_norm = hpo_resnik / ln(number of genes); "
                             "*_percentile = fraction of all HPO genes with a lower score; "
                             "hpo_resnik_pvalue = share of 1,000 random term sets (same size as the patient's) "
                             "with a Resnik score >= the real one, only for the genes of the variants. "
                             "IC = -ln(genes with term / all genes), computed from the gene file. "
                             "Validated on Phenopacket Store, see docs/phenotype_similarity.md.",
        "gene_disease_file": None if disease_mapping is None else hpo_file_provenance(disease_file),
        "disease_names_file": None if disease_names is None else hpo_file_provenance(disease_names_file),
        "ic_scores_error": extra_error,
        "n_genes_compared": 0 if gene_scores is None else int(len(gene_scores)),
        "patient_terms": patient_terms_info,
        "n_dropped_terms": len(term_report["dropped"]),
        "n_replaced_terms": len(term_report["replaced"]),
        "rows": int(len(table)),
        "hpo_status_counts": status_counts,
    }
    provenance_path = output_path.with_name(output_path.stem + "_provenance.json")
    provenance_path.write_text(json.dumps(provenance, indent=2), encoding="utf-8")

    # Step 7: print a short summary for the person running the pipeline
    print("HPO similarity:", len(table), "variants,", int(table["hpo_gene"].nunique()), "different genes")
    print("  patient HPO terms used:", len(patient_terms), "| HPO version:", ontology["version"])
    print("  scored:", int((~table["hpo_missing_flag"]).sum()),
          "| not available (NA):", int(table["hpo_missing_flag"].sum()))
    print("  status:", provenance["hpo_status_counts"])
    print("  saved:", output_path)
    return table


def run_phenotype_step(**paths):
    # Safe wrapper for main.py: the HPO step must never stop the whole pipeline.
    # (Work Breakdown 4.3: on a problem -> say what happened -> continue.)
    # It accepts the same keyword arguments as run_phenotype_analysis().
    # Returns (table, None) when it worked, or (None, message) when it did not.
    #
    # Three kinds of problems, three different messages:
    #   FileNotFoundError : an input file is missing (annotation not run yet, HPO file not downloaded)
    #   ValueError        : the input exists but is wrong (missing column, two patients in one table, empty table)
    #   anything else     : unexpected bug; we still continue, but the message shows the error type
    try:
        table = run_phenotype_analysis(**paths)
        return table, None
    except FileNotFoundError as error:
        message = "SKIPPED (file missing): " + str(error)
    except ValueError as error:
        message = "SKIPPED (input problem): " + str(error)
    except Exception as error:                       # keep the pipeline alive
        message = "FAILED (" + type(error).__name__ + "): " + str(error)

    print("HPO step - " + message)
    print("  The pipeline continues. The HPO score of every variant must be treated as NA.")

    # A file from an EARLIER run would look like a valid result. Warn about it.
    output_path = Path(paths.get("output_path", DEFAULT_OUTPUT))
    if output_path.exists():
        modified = datetime.fromtimestamp(output_path.stat().st_mtime).strftime("%Y-%m-%d %H:%M")
        print("  WARNING: an OLD " + output_path.name + " from " + modified
              + " still exists. Do not use it as the result of this run.")
    return None, message


# Public HPO files, downloaded from one fixed HPO release so everybody gets the same scores.
HPO_RELEASE = "v2026-12-09"
HPO_DOWNLOAD_URL = ("https://github.com/obophenotype/human-phenotype-ontology/releases/download/"
                    + HPO_RELEASE + "/")
HPO_FILES = ["hp.obo", "phenotype_to_genes.txt", "genes_to_disease.txt", "phenotype.hpoa"]


def download_missing_hpo_files(raw_dir=PROJECT_DIR / "data" / "raw"):
    # Download the HPO files that are not in data/raw yet (about 60 MB in total, only once).
    # The files are in .gitignore, so they never go to GitHub.
    # No internet: we only print a message; the step then works as before (skips or leaves NA).
    raw_dir = Path(raw_dir)
    raw_dir.mkdir(parents=True, exist_ok=True)
    for name in HPO_FILES:
        path = raw_dir / name
        if path.exists():                          # already there -> do not download again
            continue
        print("Downloading " + name + " (HPO release " + HPO_RELEASE + ") ...")
        temporary = raw_dir / (name + ".part")     # write to a temporary name first,
        try:                                       # so a broken download never looks like a real file
            urllib.request.urlretrieve(HPO_DOWNLOAD_URL + name, temporary)
            temporary.rename(path)
        except Exception as error:
            if temporary.exists():
                temporary.unlink()
            print("Could not download " + name + ": " + str(error))


def run_settings(run_test=True, run_ega=True, download_hpo=True):
    # Called by main.py. Runs the HPO step for the datasets that are switched on.
    # Test data (Phenopacket Store patient) is only used to check that the pipeline runs.
    # EGA data stays in data/processed/ega/ (input AND output), it is never stored in GitHub.
    if download_hpo:
        download_missing_hpo_files()
    processed = PROJECT_DIR / "data" / "processed"
    jobs = []                                              # (title, folder) pairs
    if run_test:
        jobs.append(("Test data (GRCh38, pipeline check only)", processed))
    if run_ega:
        jobs.append(("EGA data (GRCh37)", processed / "ega"))

    for title, folder in jobs:
        print("\n--- " + title + " ---")
        annotated_path = folder / "annotated_variants.csv"
        if not annotated_path.exists():
            print("Skipped: " + str(annotated_path.relative_to(PROJECT_DIR))
                  + " not found (run the annotation step first).")
            continue
        # annotated_path, phenotypes_path and output_path are all in the SAME folder,
        # so the EGA result can never end up in the test folder.
        run_phenotype_step(annotated_path=annotated_path,
                           phenotypes_path=folder / "patient_phenotypes.csv",
                           output_path=folder / "hpo_similarity.csv")
    return 0
