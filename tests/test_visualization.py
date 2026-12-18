"""Unit tests for Module 5 (modules/visualization.py).

Small fake tables are used, so no EGA data is needed.
Checks:
- the variant key is built like in Module 2
- the causal variant is marked only if it is in the answer key
- the parts of the stacked bar add up to final_score, and a missing (NA) score gives 0
- run_case writes all output files

Run from the project folder:
    python -m pytest tests/test_visualization.py -v
"""

import os
import pandas as pd

from modules import visualization as viz


# Small fake tables

def small_table():
    """Ranked table with 3 variants; the second one has no ClinVar score (NA)."""
    return pd.DataFrame({
        "rank": [1, 2, 3],
        "gene": ["GENE_A", "GENE_B", "GENE_C"],
        "position": [100, 200, 300],
        "variant_key": ["1_100_A_G", "2_200_C_T", "3_300_G_A"],
        "clinical_score": [0.9, None, 0.4],
        "functional_score": [0.95, 0.65, 0.65],
        "rarity_score": [1.0, 0.85, 0.65],
        "hpo_resnik_percentile": [0.8, 0.5, 0.99],
        "hpo_similarity": [0.1, None, 0.3],
        "final_score": [0.9, 0.6, 0.55],
    })


def small_answer_key():
    """Answer key with one variant: the third row of small_table."""
    return pd.DataFrame({
        "gene": ["GENE_C"],
        "chromosome": [3],
        "position": [300],
        "reference_allele": ["G"],
        "alternate_allele": ["A"],
    })


# Tests

def test_make_key():
    assert viz.make_key(3, 300, "G", "A") == "3_300_G_A"


def test_mark_causal_only_answer_key():
    ranked = viz.mark_causal(small_table(), small_answer_key())
    assert list(ranked["is_causal"]) == [False, False, True]


def test_no_answer_key_nothing_marked():
    ranked = viz.mark_causal(small_table(), None)
    assert ranked["is_causal"].sum() == 0


def test_contributions_add_up_to_final_score():
    ranked = small_table()
    for i in range(len(ranked)):
        parts = viz.contributions(ranked.iloc[i])
        total = sum(parts.values())
        assert abs(total - ranked.iloc[i]["final_score"]) < 0.0001  # small rounding difference is ok


def test_missing_score_gives_zero_part():
    parts = viz.contributions(small_table().iloc[1])  # clinical_score is NA
    assert parts["clinical"] == 0


def test_run_case_makes_outputs(tmp_path):
    # tmp_path is a temporary folder from pytest, it is deleted after the test
    folder = str(tmp_path)
    small_table().to_csv(folder + "/ranked_variants.csv", index=False)
    small_answer_key().to_csv(folder + "/reported_variants.csv", index=False)
    out = folder + "/out"

    viz.run_case(folder, folder, out, "test")

    # no sensitivity files here, so sensitivity_plot.png is not expected
    for name in ["top_variants.png", "score_distribution.png",
                 "final_results.csv", "results_summary.md"]:
        assert os.path.exists(out + "/" + name)