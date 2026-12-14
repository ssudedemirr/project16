"""Module 2: merge Ensembl VEP, gnomAD and ClinVar into one table.

Input: candidate_variants.csv, the output of Module 1's variant filtering
(test: data/processed/, EGA: data/processed/ega/).

main.py calls:
    from modules import variant_annotation
    variant_annotation.run_settings(run_test=True, run_ega=False)

Each dataset writes annotated_variants.csv (+ _provenance.json) next to
its candidate file, so EGA output always stays in data/processed/ega/.

Or from the command line (run from the repo root):
    python -m modules.variant_annotation             # uses the settings below
    python -m modules.variant_annotation data/processed/candidate_variants.csv \
        data/processed/annotated_variants.csv

Output: every input column + the annotation columns + two flag columns:
- missing_data_flag: True if any annotation is missing for that variant
- missing_fields:    which ones and why, e.g. 'gnomad_af(not_found)'
- annotation_sources / annotation_date: where and when each row was annotated

Missing annotations stay NA. They are never filled with 0 or 'benign'.

A provenance file <output>_provenance.json records the API, the
dataset/release and the query date, as the Work Breakdown asks.

DATA RULE: if the input is EGA data, the output is EGA-derived too.
Write it under data/processed/ega/ (gitignored) and never commit it.
"""

import json
import sys
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

from modules.api_utils import normalize_variants
from modules.clinvar_annotation import CLINVAR_COLUMNS, annotate_with_clinvar
from modules.ensembl_annotation import (ENSEMBL_COLUMNS, VEP_SERVERS,
                                        annotate_with_vep, vep_version)
from modules.gnomad_annotation import (GNOMAD_COLUMNS, GNOMAD_DATASETS,
                                       GNOMAD_URL, annotate_with_gnomad)

# ---- Settings (used when no file names are given) ----
RUN_TEST_DATA = True    # test data: data/processed/candidate_variants.csv
RUN_EGA = True          # EGA data: data/processed/ega/candidate_variants.csv
                        # (skipped if the file is not on this computer)
PROJECT_DIR = Path(__file__).resolve().parents[1]
PROCESSED_DIR = PROJECT_DIR / "data" / "processed"
EGA_DIR = PROCESSED_DIR / "ega"
INPUT_NAME = "candidate_variants.csv"
OUTPUT_NAME = "annotated_variants.csv"

# Columns that Module 2 writes. If the input already has them (the variant
# filter adds a first version), they are removed and queried again, so that
# every row of the output comes from one query with one provenance file.
ANNOTATION_COLUMNS = (["variant_key"] + ENSEMBL_COLUMNS + GNOMAD_COLUMNS
                      + CLINVAR_COLUMNS + ["missing_fields", "missing_data_flag",
                                           "annotation_sources", "annotation_date"])


def _missing_fields(row):
    missing = []
    if row.get("vep_status") != "ok":
        missing.append(f"vep({row.get('vep_status')})")
    else:
        if pd.isna(row.get("consequence")):
            missing.append("consequence")
        if pd.isna(row.get("gene")):
            missing.append("gene")
    if pd.isna(row.get("gnomad_af")):
        missing.append(f"gnomad_af({row.get('gnomad_status')})")
    if pd.isna(row.get("clinvar_significance")):
        reason = row.get("clinvar_match")
        if pd.isna(reason):
            reason = row.get("clinvar_status")
        missing.append(f"clinvar({reason})")
    return ";".join(missing)


def add_missing_flags(table):
    table["missing_fields"] = table.apply(_missing_fields, axis=1)
    table["missing_data_flag"] = table["missing_fields"] != ""
    return table


def annotate_variants(variants, genome_build=None, provenance_path=None):
    """Annotate Module 1's variant table with VEP, gnomAD and ClinVar.

    variants:        DataFrame from Module 1 (clean_variants.csv,
                     known_gene_variants.csv, ...)
    genome_build:    only needed if the table has no genome_build column
    provenance_path: where to write the provenance JSON (optional)

    Returns the annotated DataFrame (one row per input row and ALT allele).
    """
    table = normalize_variants(variants, genome_build)
    query_date = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    builds = sorted(table["genome_build"].unique())

    print(f"Annotating {table['variant_key'].nunique()} unique variants "
          f"({', '.join(builds)})")
    print("  Ensembl VEP ...")
    vep = annotate_with_vep(table)
    print("  gnomAD ...")
    gnomad = annotate_with_gnomad(table)
    print("  ClinVar ...")
    clinvar = annotate_with_clinvar(table)

    annotated = (table
                 .merge(vep, left_on="variant_key", right_index=True, how="left")
                 .merge(gnomad, left_on="variant_key", right_index=True, how="left")
                 .merge(clinvar, left_on="variant_key", right_index=True, how="left"))
    annotated = add_missing_flags(annotated)
    annotated["annotation_sources"] = [
        f"VEP:{VEP_SERVERS[b].split('//')[1]};gnomAD:{GNOMAD_DATASETS[b]};"
        f"ClinVar:NCBI-eutils" for b in annotated["genome_build"]]
    annotated["annotation_date"] = query_date

    if provenance_path:
        provenance = {
            "query_date": query_date,
            "genome_builds": builds,
            "matching_method": ("exact chromosome, position, REF and ALT; "
                                "multi-allelic ALT split into one row per "
                                "allele; 'chr' prefix removed"),
            "ensembl_vep": {b: {"server": VEP_SERVERS[b],
                                "endpoint": "POST /vep/homo_sapiens/region",
                                "version": vep_version(b)} for b in builds},
            "gnomad": {b: {"api": GNOMAD_URL, "dataset": GNOMAD_DATASETS[b]}
                       for b in builds},
            "clinvar": {"api": "NCBI E-utilities esearch + esummary, db=clinvar",
                        "note": "ClinVar is updated weekly; query_date "
                                "identifies the release used"},
            "counts": {
                "rows": int(len(annotated)),
                "unique_variants": int(annotated["variant_key"].nunique()),
                "rows_with_missing_data": int(annotated["missing_data_flag"].sum()),
                "vep_status": annotated["vep_status"].value_counts().to_dict(),
                "gnomad_status": annotated["gnomad_status"].value_counts().to_dict(),
                "clinvar_match": annotated["clinvar_match"].value_counts().to_dict(),
            },
        }
        with open(provenance_path, "w", encoding="utf-8") as handle:
            json.dump(provenance, handle, indent=2, default=str)
    return annotated


def strip_annotation(variants):
    """Remove annotation columns that are already in the input table."""
    old = [c for c in ANNOTATION_COLUMNS if c in variants.columns]
    return variants.drop(columns=old)


def annotate_file(input_path, output_path):
    """Read a candidate CSV, annotate it and write OUTPUT + provenance."""
    input_path, output_path = Path(input_path), Path(output_path)
    if not input_path.exists():
        print(f"Input file not found: {input_path}")
        return 1
    # Module 1 rule: read chromosome and sample_id as text
    variants = pd.read_csv(input_path, dtype={"chromosome": str, "sample_id": str,
                                              "case_id": str})
    if len(variants) == 0:
        print(f"{input_path} has no variants: nothing to annotate.")
        return 1
    variants = strip_annotation(variants)
    print(f"Input: {input_path.name} ({len(variants)} rows)")
    output_path.parent.mkdir(parents=True, exist_ok=True)
    provenance = output_path.with_name(output_path.stem + "_provenance.json")
    annotated = annotate_variants(variants, provenance_path=provenance)
    annotated.to_csv(output_path, index=False)
    print(f"Wrote {len(annotated)} rows to {output_path}")
    print(f"Rows with missing annotation: {int(annotated['missing_data_flag'].sum())}")
    print(f"Provenance: {provenance}")
    return 0


def run_settings(run_test=None, run_ega=None):
    """Annotate the candidate files of the datasets that are switched on.

    Without arguments the settings at the top of this file are used;
    main.py passes its own switches.
    """
    if run_test is None:
        run_test = RUN_TEST_DATA
    if run_ega is None:
        run_ega = RUN_EGA
    jobs = []
    if run_test:
        jobs.append(("Test data (GRCh38)", PROCESSED_DIR))
    if run_ega:
        jobs.append(("EGA data (GRCh37)", EGA_DIR))
    for title, folder in jobs:
        print(f"\n--- {title} ---")
        input_path = folder / INPUT_NAME
        if not input_path.exists():
            print(f"Skipped: {input_path.relative_to(PROJECT_DIR)} not found "
                  "(run the variant filtering first).")
            continue
        annotate_file(input_path, folder / OUTPUT_NAME)
    return 0


def main(argv):
    if len(argv) == 1:
        return run_settings()
    if len(argv) != 3:
        print("Usage: python -m modules.variant_annotation [INPUT.csv OUTPUT.csv]")
        return 1
    return annotate_file(argv[1], argv[2])


if __name__ == "__main__":
    sys.exit(main(sys.argv))
