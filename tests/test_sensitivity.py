import os
import sys
import numpy as np
import pandas as pd
import pytest
from scipy.stats import spearmanr

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from modules.sensitivity_analysis import (
    BASELINE_WEIGHTS, WEIGHT_SCENARIOS, build_all_scenarios, compute_scores,
    build_na_effect_table, check_baseline_matches_file, compute_topk_overlap,
    mark_causal, rank_variants, renormalize_weights, run_sensitivity,
)


def make_df():
    """Small synthetic score table with two variants missing a criterion and one causal variant."""
    return pd.DataFrame({
        "variant_id": ["v1", "v2", "v3", "v4", "v5"],
        "clinical_score":        [0.9, np.nan, 0.5, 0.2, 0.7],
        "functional_score":      [0.9, 0.8, 0.6, 0.3, np.nan],
        "rarity_score":          [1.0, 1.0, 0.8, 0.5, 0.9],
        "hpo_resnik_percentile": [0.8, 0.9, 0.4, 0.1, 0.6],
        "is_causal":             [False, False, True, False, False],
    })


# --- Weighting & renormalization ---
def test_renormalized_weights_sum_to_one():
    assert sum(renormalize_weights({"C": 2, "F": 1, "P": 1, "H": 0}).values()) == pytest.approx(1.0)


def test_renormalize_rejects_zero_total():
    with pytest.raises(ValueError):
        renormalize_weights({"C": 0, "F": 0, "P": 0, "H": 0})


def test_all_scenarios_sum_to_one_and_loco_drops_one_criterion():
    for name, weights, _ in build_all_scenarios():
        assert sum(weights.values()) == pytest.approx(1.0), name
        if name.startswith("LOCO_no_"):
            assert weights[name.split("_")[-1]] == 0.0


# --- Spearman & Top-k overlap ---
def test_identical_rankings_give_spearman_one():
    ranks = rank_variants(compute_scores(make_df(), BASELINE_WEIGHTS))
    rho, _ = spearmanr(ranks, ranks)
    assert rho == pytest.approx(1.0)


def test_reversed_rankings_give_spearman_minus_one():
    ranks = pd.Series([1, 2, 3, 4, 5])
    rho, _ = spearmanr(ranks, ranks[::-1].reset_index(drop=True))
    assert rho == pytest.approx(-1.0)


def test_topk_overlap_basic_and_never_above_one_with_ties():
    a = pd.Series([1, 2, 3, 3, 5])
    assert compute_topk_overlap(a, a, 3) == 1.0
    b = pd.Series([5, 4, 3, 2, 1])
    assert compute_topk_overlap(a, b, 2) == 0.0
    assert compute_topk_overlap(a, a, 3) <= 1.0


# --- Missing-data handling ---
def test_renorm_does_not_treat_na_as_zero():
    df = make_df().iloc[[1]]  # v2: missing clinical_score
    renorm = compute_scores(df, BASELINE_WEIGHTS, "renorm", coverage_alpha=0.0).iloc[0]
    zero = compute_scores(df, BASELINE_WEIGHTS, "zero", coverage_alpha=0.0).iloc[0]
    expected = (0.15 * 0.8 + 0.20 * 1.0 + 0.30 * 0.9) / 0.65
    assert renorm == pytest.approx(expected)
    assert zero < renorm


def test_coverage_penalty_scales_score_by_available_weight_share():
    df = make_df().iloc[[1]]  # v2: clinical (0.35) missing -> available weight 0.65
    plain = compute_scores(df, BASELINE_WEIGHTS, "renorm", coverage_alpha=0.0).iloc[0]
    penalised = compute_scores(df, BASELINE_WEIGHTS, "renorm", coverage_alpha=0.5).iloc[0]
    assert penalised == pytest.approx(plain * 0.65 ** 0.5)


def test_na_as_zero_equals_renorm_with_alpha_one():
    df = make_df()
    zero = compute_scores(df, BASELINE_WEIGHTS, "zero", coverage_alpha=0.0)
    alpha1 = compute_scores(df, BASELINE_WEIGHTS, "renorm", coverage_alpha=1.0)
    assert np.allclose(zero, alpha1)


def test_all_na_variant_gets_nan_score_and_last_rank():
    df = make_df()
    df.loc[0, ["clinical_score", "functional_score", "rarity_score", "hpo_resnik_percentile"]] = np.nan
    scores = compute_scores(df, BASELINE_WEIGHTS)
    assert np.isnan(scores[0])
    assert rank_variants(scores)[0] == len(df)


def test_na_effect_table_lists_only_variants_with_missing_criteria():
    eff = build_na_effect_table(make_df())
    assert set(eff["variant_id"]) == {"v2", "v5"}
    assert (eff["score_na_zero"] <= eff["score_no_penalty"]).all()
    assert (eff["score_renorm"] <= eff["score_no_penalty"]).all()


# --- QC penalty ---
def test_qc_penalty_halves_score_only_for_real_filter_fail_or_missing_gt():
    df = make_df().iloc[[0, 0, 0]].reset_index(drop=True)
    df["filter_pass"] = [True, False, False]
    df["filter_missing"] = [False, False, True]  # Row 3: FILTER '.' -> no penalty
    df["missing_gt"] = [False, False, False]
    s = compute_scores(df, BASELINE_WEIGHTS)
    assert s[1] == pytest.approx(s[0] * 0.5)
    assert s[2] == pytest.approx(s[0])


# --- End-to-end pipeline ---
def test_run_sensitivity_baseline_row_and_causal_rank():
    table, ranks = run_sensitivity(make_df(), k=3)
    base = table[table.scenario == "Baseline"].iloc[0]
    assert base.spearman_vs_baseline == pytest.approx(1.0)
    assert base.top3_overlap == 1.0
    assert len(table) == len(build_all_scenarios())
    assert "best_causal_rank" in table.columns
    assert len(ranks) == 5

# --- Baseline consistency and answer key ---
def test_baseline_matches_scoring_py_final_score():
    df = make_df()
    df["final_score"] = compute_scores(df, BASELINE_WEIGHTS)
    assert check_baseline_matches_file(df) == pytest.approx(0.0, abs=1e-9)


def test_mark_causal_matches_chrom_pos_ref_alt_only():
    df = pd.DataFrame({"chromosome": ["15", "15"], "position": [100, 200],
                       "reference_allele": ["A", "C"], "alternate_allele": ["G", "T"]})
    truth = pd.DataFrame({"chromosome": ["chr15"], "position": [200],
                          "reference_allele": ["C"], "alternate_allele": ["T"]})
    assert list(mark_causal(df, truth)["is_causal"]) == [False, True]
