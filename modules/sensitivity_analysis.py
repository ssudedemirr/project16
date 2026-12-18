"""
Sensitivity Analysis Module (Module 4b)

Evaluates the stability of Module 4a (scoring.py) variant rankings across:
1. Alternative weighting scenarios (Baseline, Equal, Phenotype-first, Clinical-first)
2. Leave-One-Criterion-Out (LOCO) analysis with re-normalized weights
3. Missing-data handling: 'renorm' + coverage penalty (as in scoring.py), renorm without
   penalty (earlier scoring, alpha = 0) and 'zero' imputation (comparison only)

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
COVERAGE_ALPHA = 0.5   # must match scoring.py (coverage_alpha used for the final ranking)


def renormalize_weights(weights):
    """Re-normalize positive criterion weights so their sum equals 1.0."""
    total = sum(weights.values())
    if total <= 0:
        raise ValueError("Weight total must be positive.")
    return {crit: w / total for crit, w in weights.items()}


def compute_scores(df, weights, na_policy="renorm", coverage_alpha=COVERAGE_ALPHA):
    """
    Compute weighted prioritization scores per variant.
    - 'renorm': uses only available (non-NaN) criteria and re-normalizes weights.
    - 'zero'  : treats missing criteria as 0.0 (comparative baseline only).
    Coverage penalty (as in scoring.py): score * (available weight / total weight) ** coverage_alpha.
    Note: 'zero' is the same as renorm with coverage_alpha = 1.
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

        if coverage_alpha > 0 and pd.notna(final_val):
            final_val = final_val * (available_weight / sum(weights.values())) ** coverage_alpha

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
    """Assemble (name, weights, options) for weighting, LOCO and missing-data scenarios."""
    main = {"na_policy": "renorm", "coverage_alpha": COVERAGE_ALPHA}
    scenarios = [(name, w, main) for name, w in WEIGHT_SCENARIOS.items()]
    for crit_to_drop in ["C", "F", "P", "H"]:
        reduced = BASELINE_WEIGHTS.copy()
        reduced[crit_to_drop] = 0.0
        scenarios.append((f"LOCO_no_{crit_to_drop}", renormalize_weights(reduced), main))
    # Missing-data comparisons (baseline weights): without coverage penalty, and NA = 0
    scenarios.append(("No_coverage_penalty", BASELINE_WEIGHTS, {"na_policy": "renorm", "coverage_alpha": 0.0}))
    scenarios.append(("NA_as_zero", BASELINE_WEIGHTS, {"na_policy": "zero", "coverage_alpha": 0.0}))
    return scenarios


def run_sensitivity(df, k=5):
    """Run all sensitivity scenarios and return (summary_table, per_variant_ranks)."""
    scenarios = build_all_scenarios()
    baseline_scores = compute_scores(df, BASELINE_WEIGHTS)
    baseline_ranks = rank_variants(baseline_scores)

    id_col = "variant_key" if "variant_key" in df.columns else "variant_id"
    k_used = min(k, len(df))
    summary_rows = []
    ranks_df = pd.DataFrame({"variant_id": df[id_col]})

    for name, weights, options in scenarios:
        scen_scores = compute_scores(df, weights, **options)
        scen_ranks = rank_variants(scen_scores)
        ranks_df[name] = scen_ranks

        rho, _ = spearmanr(baseline_ranks, scen_ranks)
        overlap = compute_topk_overlap(baseline_ranks, scen_ranks, k=k_used)

        row = {
            "scenario": name,
            "na_policy": options["na_policy"],
            "coverage_alpha": options["coverage_alpha"],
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
    """Variants with missing criteria: baseline (renorm + coverage penalty) vs. no penalty vs. NA = 0."""
    id_col = "variant_key" if "variant_key" in df.columns else "variant_id"
    s_base = compute_scores(df, BASELINE_WEIGHTS)
    s_nopen = compute_scores(df, BASELINE_WEIGHTS, "renorm", coverage_alpha=0.0)
    s_zero = compute_scores(df, BASELINE_WEIGHTS, "zero", coverage_alpha=0.0)
    na_effect = pd.DataFrame({
        "variant_id": df[id_col],
        "n_missing": df[list(CRITERIA_COLUMNS.values())].isna().sum(axis=1),
        "score_renorm": s_base,          # = scoring.py final_score (renorm + coverage penalty)
        "score_no_penalty": s_nopen,
        "score_na_zero": s_zero,
        "rank_renorm": rank_variants(s_base),
        "rank_no_penalty": rank_variants(s_nopen),
        "rank_na_zero": rank_variants(s_zero),
    })
    return na_effect[na_effect["n_missing"] > 0].reset_index(drop=True)


def check_baseline_matches_file(df, tol=1e-6):
    """Compare our Baseline score with final_score of scoring.py; return max difference (None if no column)."""
    if "final_score" not in df.columns:
        return None
    diff = (compute_scores(df, BASELINE_WEIGHTS) - pd.to_numeric(df["final_score"], errors="coerce")).abs().max()
    if diff > tol:
        print(f"WARNING: Baseline differs from final_score in the file (max diff {diff:.4f}). "
              "Check weights / coverage_alpha, or re-run scoring.py.")
    return diff


def mark_causal(df, truth_df):
    """Add is_causal from the answer key (reported_variants.csv). Evaluation only, never used for scoring."""
    chrom = df["chromosome"].astype(str).str.replace("chr", "", regex=False)
    keys = chrom + "_" + df["position"].astype(int).astype(str) + "_" + df["reference_allele"] + "_" + df["alternate_allele"]
    truth_keys = {
        f"{str(t.chromosome).replace('chr', '')}_{int(t.position)}_{t.reference_allele}_{t.alternate_allele}"
        for t in truth_df.itertuples()
    }
    out = df.copy()
    out["is_causal"] = keys.isin(truth_keys)
    return out


if __name__ == "__main__":
    # Usage: python -m modules.sensitivity_analysis [ranked_csv] [output_folder] [reported_variants_csv]
    if len(sys.argv) > 1:
        input_path = sys.argv[1]
    elif os.path.exists("data/processed/ranked_variants.csv"):
        input_path = "data/processed/ranked_variants.csv"
    elif os.path.exists("results/ranked_variants.csv"):
        input_path = "results/ranked_variants.csv"
    else:
        raise FileNotFoundError(
            "ranked_variants.csv not found. Usage: python -m modules.sensitivity_analysis "
            "<ranked_csv> [output_folder] [reported_variants_csv]"
        )
    out_dir = sys.argv[2] if len(sys.argv) > 2 else "results"
    truth_path = sys.argv[3] if len(sys.argv) > 3 else os.path.join(os.path.dirname(input_path), "reported_variants.csv")

    df_input = pd.read_csv(input_path, dtype={"chromosome": str})
    if "is_causal" not in df_input.columns and os.path.exists(truth_path):
        df_input = mark_causal(df_input, pd.read_csv(truth_path, dtype={"chromosome": str}))
    check_baseline_matches_file(df_input)
    k_default = 3 if len(df_input) < 10 else 10

    summary_table, variant_ranks = run_sensitivity(df_input, k=k_default)
    na_effect_table = build_na_effect_table(df_input)

    os.makedirs(out_dir, exist_ok=True)
    summary_table.to_csv(os.path.join(out_dir, "sensitivity_table.csv"), index=False)
    variant_ranks.to_csv(os.path.join(out_dir, "sensitivity_ranks.csv"), index=False)
    na_effect_table.to_csv(os.path.join(out_dir, "sensitivity_na_effect.csv"), index=False)
    print(summary_table.to_string(index=False))
