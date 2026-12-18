"""
Re-runs ONLY the scoring/ranking step (modules/scoring.py) for the EGA cases.
Nothing upstream (Modul 1-3) is re-run. One run per case, one output file:

    <case folder>/ranked_variants_new.csv

The original ranked_variants.csv is never touched.
The answer key (reported_variants.csv) is used ONLY after scoring, to print the
rank of the causal variant. It never enters the scoring itself.

It also writes <case folder>/ranked_variants_alpha0.csv (the same scoring without
coverage penalty), used only for comparison in Module 5.

Usage (from the project root):  python run_scoring.py
"""

import os

import numpy as np
import pandas as pd

from modules import scoring

RUNS_DIR = os.path.join("data", "processed", "ega_runs")

# Scoring settings used for the new output.
#   coverage_alpha : missing-evidence penalty, 0 = off, 0.5 = used here
#   (the original keep rule is unchanged: clinical OR HPO score required)
COVERAGE_ALPHA = 0.5
OUTPUT_NAME = "ranked_variants_new.csv"


def default_case_folders():
    # Case 4 was run by hand: use ega_runs/case4_IC if it was moved there, else data/processed/ega
    case4 = os.path.join(RUNS_DIR, "case4_IC")
    if not os.path.isdir(case4):
        case4 = os.path.join("data", "processed", "ega")
    return {
        "case1": os.path.join(RUNS_DIR, "case1_IC"),
        "case2": os.path.join(RUNS_DIR, "case2_IC"),
        "case4": case4,
    }


def reported_rank(ranked_df, truth_df):
    """Return (rank, final_score) of the best-ranked reported variant, or (NaN, NaN) if not ranked."""
    if ranked_df is None or ranked_df.empty or truth_df is None or truth_df.empty:
        return np.nan, np.nan

    r = ranked_df.copy()
    r["_chrom"] = r["chromosome"].astype(str).str.replace(r"^chr", "", case=False, regex=True)
    r["_pos"] = pd.to_numeric(r["position"], errors="coerce")

    best_rank, best_score = np.nan, np.nan
    for _, t in truth_df.iterrows():
        hit = r[
            (r["_chrom"] == str(t["chromosome"]).replace("chr", ""))
            & (r["_pos"] == int(t["position"]))
            & (r["reference_allele"] == t["reference_allele"])
            & (r["alternate_allele"] == t["alternate_allele"])
        ]
        if not hit.empty:
            rk = int(hit["rank"].min())
            if np.isnan(best_rank) or rk < best_rank:
                best_rank = rk
                best_score = float(hit.loc[hit["rank"].idxmin(), "final_score"])
    return best_rank, best_score


def main(case_folders=None):
    case_folders = case_folders or default_case_folders()
    results = []

    for case, folder in case_folders.items():
        annotated = os.path.join(folder, "annotated_variants.csv")
        if not os.path.exists(annotated):
            print(f"[{case}] skipped: {annotated} not found")
            continue

        print(f"\n=== {case} ===")
        ranked = scoring.run_scoring_pipeline(
            annotated_csv_path=annotated,
            hpo_similarity_csv_path=os.path.join(folder, "hpo_similarity.csv"),
            output_csv_path=os.path.join(folder, OUTPUT_NAME),
            coverage_alpha=COVERAGE_ALPHA,
        )

        truth_csv = os.path.join(folder, "reported_variants.csv")
        truth_df = pd.read_csv(truth_csv, dtype={"chromosome": str}) if os.path.exists(truth_csv) else None
        rk, sc = reported_rank(ranked, truth_df)
        rk_text = "not ranked" if np.isnan(rk) else int(rk)
        print(f"  Reported variant rank: {rk_text} (final_score={sc})")

        # the same scoring without coverage penalty, only for comparison (Module 5)
        ranked_alpha0 = scoring.run_scoring_pipeline(
            annotated_csv_path=annotated,
            hpo_similarity_csv_path=os.path.join(folder, "hpo_similarity.csv"),
            output_csv_path=os.path.join(folder, "ranked_variants_alpha0.csv"),
            coverage_alpha=0.0,
        )
        rk0, sc0 = reported_rank(ranked_alpha0, truth_df)
        rk0_text = "not ranked" if np.isnan(rk0) else int(rk0)
        results.append((case, len(ranked), rk_text, rk0_text))

    print("\n" + "=" * 50)
    for case, n, rk, rk0 in results:
        print(f"{case}: ranked {n} variants, reported variant rank = {rk} (without coverage penalty: {rk0})")
    return results


if __name__ == "__main__":
    main()