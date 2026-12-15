"""
Sensitivity Analysis Module (Module 4b)

Evaluates the stability of Module 4a (scoring.py) variant rankings across:
1. Alternative weighting scenarios (Baseline, Equal, Phenotype-first, Clinical-first)
2. Leave-One-Criterion-Out (LOCO) analysis with re-normalized weights
3. Missing-data handling policies ('renorm' over available criteria vs. 'zero' imputation)

Outputs:
- results/sensitivity_table.csv     : Spearman correlation, Top-k overlap, and best causal rank
- results/sensitivity_ranks.csv     : Per-variant rankings across all scenarios (for visualization)
- results/sensitivity_na_effect.csv : Variant-level score and rank shifts under NA=0 vs. renorm
"""

import os
import sys
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

CRITERIA_COLUMNS = {
    "C": "clinical_score",
    "F": "functional_score",
    "P": "rarity_score",
    "H": "hpo_resnik_percentile",
}

BASELINE_WEIGHTS = {"C": 0.35, "F": 0.15, "P": 0.20, "H": 0.30}

WEIGHT_SCENARIOS = {
    "Baseline":        BASELINE_WEIGHTS,
    "Equal":           {"C": 0.25, "F": 0.25, "P": 0.25, "H": 0.25},
    "Phenotype-first": {"C": 0.20, "F": 0.15, "P": 0.15, "H": 0.50},
    "Clinical-first":  {"C": 0.50, "F": 0.15, "P": 0.15, "H": 0.20},
}

QC_PENALTY = 0.50


def renormalize_weights(weights):
    """Re-normalize positive criterion weights so their sum equals 1.0."""
    total = sum(weights.values())
    if total <= 0:
        raise ValueError("Weight total must be positive.")
    return {crit: w / total for crit, w in weights.items()}


def compute_scores(df, weights, na_policy="renorm"):
    """
    Compute weighted prioritization scores per variant.
    - 'renorm': uses only available (non-NaN) criteria and re-normalizes weights.
    - 'zero'  : treats missing criteria as 0.0 (comparative baseline only).
    Applies the 0.50 QC penalty matching scoring.py on failed FILTER or missing genotype.
    """
    if na_policy not in ("renorm", "zero"):
        raise ValueError("na_policy must be 'renorm' or 'zero'.")

    scores = []
    for _, row in df.iterrows():
        weighted_sum = 0.0
        available_weight = 0.0

        for crit, col_name in CRITERIA_COLUMNS.items():
            val = row[col_name]
            if pd.notna(val):
                weighted_sum += weights[crit] * float(val)
                available_weight += weights[crit]
            elif na_policy == "zero":
                available_weight += weights[crit]

        if available_weight == 0.0:
            final_val = np.nan
        else:
            final_val = weighted_sum / available_weight

        if pd.notna(final_val):
            failed_filter = (row.get("filter_pass") == False) and (row.get("filter_missing") == False)
            if failed_filter or (row.get("missing_gt") == True):
                final_val = final_val * QC_PENALTY

        scores.append(final_val)

    return pd.Series(scores, index=df.index)


def rank_variants(scores):
    """Rank variants descending (1 = highest priority); place NaN scores at the bottom."""
    return scores.rank(ascending=False, method="min", na_option="bottom").astype(int)


def compute_topk_overlap(ranks_base, ranks_scen, k):
    """Compute fraction of baseline top-k variants retained in scenario top-k (tie-safe)."""
    k_eff = min(k, len(ranks_base))
    top_base = set(ranks_base[ranks_base <= k_eff].index)
    top_scen = set(ranks_scen[ranks_scen <= k_eff].index)
    if not top_base:
        return 0.0
    return len(top_base & top_scen) / len(top_base)


def build_all_scenarios():
    """Assemble weighting scenarios, LOCO scenarios, and NA-as-zero comparison."""
    scenarios = [(name, w, "renorm") for name, w in WEIGHT_SCENARIOS.items()]
    for crit_to_drop in ["C", "F", "P", "H"]:
        reduced = BASELINE_WEIGHTS.copy()
        reduced[crit_to_drop] = 0.0
        scenarios.append((f"LOCO_no_{crit_to_drop}", renormalize_weights(reduced), "renorm"))
    scenarios.append(("NA_as_zero", BASELINE_WEIGHTS, "zero"))
    return scenarios


def run_sensitivity(df, k=5):
    """Run all sensitivity scenarios and return (summary_table, per_variant_ranks)."""
    scenarios = build_all_scenarios()
    baseline_scores = compute_scores(df, BASELINE_WEIGHTS, na_policy="renorm")
    baseline_ranks = rank_variants(baseline_scores)

    id_col = "variant_key" if "variant_key" in df.columns else "variant_id"
    k_used = min(k, len(df))
    summary_rows = []
    ranks_df = pd.DataFrame({"variant_id": df[id_col]})

    for name, weights, policy in scenarios:
        scen_scores = compute_scores(df, weights, na_policy=policy)
        scen_ranks = rank_variants(scen_scores)
        ranks_df[name] = scen_ranks

        rho, _ = spearmanr(baseline_ranks, scen_ranks)
        overlap = compute_topk_overlap(baseline_ranks, scen_ranks, k=k_used)

        row = {
            "scenario": name,
            "na_policy": policy,
            "w_C": round(weights["C"], 4),
            "w_F": round(weights["F"], 4),
            "w_P": round(weights["P"], 4),
            "w_H": round(weights["H"], 4),
            "spearman_vs_baseline": round(float(rho), 4),
            f"top{k_used}_overlap": round(overlap, 4),
        }

        if "is_causal" in df.columns and df["is_causal"].astype(bool).any():
            causal_mask = df["is_causal"].astype(bool)
            row["best_causal_rank"] = int(scen_ranks[causal_mask].min())

        summary_rows.append(row)

    return pd.DataFrame(summary_rows), ranks_df


def build_na_effect_table(df):
    """Compare available-case renormalization vs. NA=0 for variants with missing criteria."""
    id_col = "variant_key" if "variant_key" in df.columns else "variant_id"
    s_re = compute_scores(df, BASELINE_WEIGHTS, na_policy="renorm")
    s_zero = compute_scores(df, BASELINE_WEIGHTS, na_policy="zero")
    na_effect = pd.DataFrame({
        "variant_id": df[id_col],
        "n_missing": df[list(CRITERIA_COLUMNS.values())].isna().sum(axis=1),
        "score_renorm": s_re,
        "score_na_zero": s_zero,
        "rank_renorm": rank_variants(s_re),
        "rank_na_zero": rank_variants(s_zero),
    })
    return na_effect[na_effect["n_missing"] > 0].reset_index(drop=True)


if __name__ == "__main__":
    if len(sys.argv) > 1:
        input_path = sys.argv[1]
    elif os.path.exists("data/processed/ranked_variants.csv"):
        input_path = "data/processed/ranked_variants.csv"
    elif os.path.exists("results/ranked_variants.csv"):
        input_path = "results/ranked_variants.csv"
    else:
        raise FileNotFoundError(
            "ranked_variants.csv not found. Usage: python -m modules.sensitivity_analysis <csv_path>"
        )

    df_input = pd.read_csv(input_path)
    k_default = 3 if len(df_input) < 10 else 10

    summary_table, variant_ranks = run_sensitivity(df_input, k=k_default)
    na_effect_table = build_na_effect_table(df_input)

    os.makedirs("results", exist_ok=True)
    summary_table.to_csv("results/sensitivity_table.csv", index=False)
    variant_ranks.to_csv("results/sensitivity_ranks.csv", index=False)
    na_effect_table.to_csv("results/sensitivity_na_effect.csv", index=False)
    print(summary_table.to_string(index=False))