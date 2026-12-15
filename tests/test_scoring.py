"""
Task 4b: Unit tests for the variant prioritization scoring module (`modules/scoring.py`).

Purpose:
    Validates the core invariants of the weighted scoring pipeline, including:
    1. Weight normalization (ensuring default feature weights sum to 1.0).
    2. Descending rank ordering based on `final_score`.
    3. Fair weight re-normalization when partial metrics are missing (`NaN`).

Usage:
    Run from the project root directory via pytest or directly with Python:
        $ pytest tests/test_scoring.py
        $ python tests/test_scoring.py
"""

import numpy as np
import pandas as pd

# Import scoring configurations and main calculation function from the local module.
from modules.scoring import DEFAULT_WEIGHTS, compute_weighted_scores


def test_weights_sum_to_one():
    """Check that the default scoring weights sum up to 1.0."""
    total_weight = sum(DEFAULT_WEIGHTS.values())
    assert np.isclose(total_weight, 1.0), f"Weights should sum to 1.0, got {total_weight}"


def test_rank_order():
    """Check that variants are ranked in descending order based on final_score."""
    sample_data = pd.DataFrame({
        "sample_id": ["P1", "P1", "P1"],
        "gene": ["GENE_LOW", "GENE_HIGH", "GENE_MID"],
        "FILTER": ["PASS", "PASS", "PASS"],
        "clinical_score": [0.20, 0.95, 0.50],
        "hpo_resnik_percentile": [0.10, 0.90, 0.50],
        "functional_score": [0.30, 0.95, 0.65],
        "rarity_score": [0.40, 1.00, 0.80],
    })

    scored_df = compute_weighted_scores(sample_data)

    assert scored_df.iloc[0]["gene"] == "GENE_HIGH"
    assert scored_df.iloc[0]["rank"] == 1
    assert scored_df["final_score"].is_monotonic_decreasing


def test_na_handling():
    """Check that missing (NaN) metrics are re-normalized fairly instead of treated as 0."""
    sample_data = pd.DataFrame({
        "sample_id": ["P1", "P1"],
        "gene": ["GENE_COMPLETE", "GENE_MISSING_CLINVAR"],
        "FILTER": ["PASS", "PASS"],
        "clinical_score": [0.80, np.nan],
        "hpo_resnik_percentile": [0.80, 0.80],
        "functional_score": [0.80, 0.80],
        "rarity_score": [0.80, 0.80],
    })

    scored_df = compute_weighted_scores(sample_data)

    score_complete = scored_df.loc[scored_df["gene"] == "GENE_COMPLETE", "final_score"].iloc[0]
    score_missing = scored_df.loc[scored_df["gene"] == "GENE_MISSING_CLINVAR", "final_score"].iloc[0]

    assert not np.isnan(score_missing), "final_score should not be NaN when partial data is missing"
    assert np.isclose(score_complete, 0.80)
    assert np.isclose(score_missing, 0.80)


if __name__ == "__main__":
    test_weights_sum_to_one()
    test_rank_order()
    test_na_handling()
    print("All scoring unit tests passed successfully!")
