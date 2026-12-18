

"""
Variant Prioritization & Scoring Module (Module 4a)

Merges Module 2 (annotated_variants.csv) and Module 3 (hpo_similarity.csv) outputs
on variant_key, scores each variant across four normalized [0, 1] evidence
dimensions, and generates a weighted candidate ranking:

1. clinical_score (w = 0.35): ClinVar significance base score * clinvar_stars
   multiplier (0.85 + 0.0375 * clinvar_stars)
2. phenotype (w = 0.30): HPO IC-weighted Resnik percentile
   (column hpo_resnik_percentile) from Module 3
3. rarity_score (w = 0.20): Stepwise rarity score from max(gnomad_af,
   gnomad_popmax_af) (AF == 0 or not_found -> 1.0, missing NA -> NaN)
4. functional_score (w = 0.15): Ensembl VEP worst consequence severity score
   (with VEP IMPACT fallback)

Missing Data (NA) & QC Handling:
- Missing sub-scores are preserved as NaN (never imputed as 0), and weights
  are dynamically re-normalized across available criteria per variant.
- Missing components are tracked via available_criteria_count and score_missing_flag.
- Output: Ranked variant table saved to data/processed/ranked_variants with
  final_score and rank columns.
"""

"""Note: Because raw Jaccard similarity produced uninformative/compressed values, phenotype
weighting uses hpo_resnik_percentile. Raw Jaccard (hpo_similarity) is kept in the merged table 
for comparison but is not used in final_score, because it is low for genes with many HPO terms (see docs/phenotype_similarity.md)."""


import os
import numpy as np
import pandas as pd


# 1. Default criterion weights (sum = 1.00) grounded in ACMG/AMP evidence hierarchy,
# in (Richards et al., 2015) and phenotype-driven prioritization (Smedley et al., 2015)
# These scores determine each evidence component's relative contribution to final_score.

DEFAULT_WEIGHTS = {
    "clinical": 0.35,
    "phenotype": 0.30,
    "rarity": 0.20,
    "functional": 0.15,
}

# 2. Maps ClinVar 'clinvar_significance' labels (from Module 2: annotated_variants.csv) to [0, 1] base scores.
# Heuristic normalization of the 5-tier ACMG/AMP classification scale (Richards et al., 2015),
#later scaled by 'clinvar_stars' (0-4 review status).

CLINVAR_BASE_SCORES = {
    "pathogenic": 1.00,
    "pathogenic/likely pathogenic": 0.92,
    "likely pathogenic": 0.85,
    "risk factor": 0.60,
    "association": 0.55,
    "drug response": 0.55,
    "uncertain significance": 0.45,
    "conflicting interpretations of pathogenicity": 0.45,
    "conflicting classifications of pathogenicity": 0.45,
    "likely benign": 0.15,
    "benign/likely benign": 0.08,
    "benign": 0.00,
}


# 3. Severity scores [0, 1] assigned to Ensembl VEP consequence terms.
VEP_CONSEQUENCE_SCORES = {
    "transcript_ablation": 1.00,
    "splice_acceptor_variant": 0.95,
    "splice_donor_variant": 0.95,
    "stop_gained": 0.95,
    "frameshift_variant": 0.95,
    "stop_lost": 0.90,
    "start_lost": 0.90,
    "inframe_insertion": 0.70,
    "inframe_deletion": 0.70,
    "missense_variant": 0.65,
    "splice_region_variant": 0.45,
    "synonymous_variant": 0.20,
    "5_prime_utr_variant": 0.20,
    "3_prime_utr_variant": 0.20,
    "intron_variant": 0.10,
    "intergenic_variant": 0.00,
}

# 4. Fallback severity scores [0, 1] for Ensembl VEP's four standard IMPACT tiers (HIGH, MODERATE, LOW, MODIFIER),
# used when the specific consequence term is missing or unrecognized.
VEP_IMPACT_SCORES = {
    "HIGH": 0.90,
    "MODERATE": 0.65,
    "LOW": 0.25,
    "MODIFIER": 0.10,
}


# Converts Module 2 ClinVar annotations into a [0.0, 1.0] clinical pathogenicity score,
# scaling by review stars and ignoring position-only or unconfirmed matches
def compute_clinical_score(clinvar_significance, clinvar_stars=np.nan, clinvar_match=np.nan):
    if pd.notna(clinvar_match):
        match_text = str(clinvar_match).strip().lower()
        if match_text in ("position_only", "not_found", "skipped_symbolic"):
            return np.nan

    if pd.isna(clinvar_significance):
        return np.nan

    sig_text = str(clinvar_significance).strip().lower().replace("_", " ")
    base_score = CLINVAR_BASE_SCORES.get(sig_text)

    if base_score is None:
        parts = sig_text.replace("|", ",").split(",")
        scores = [CLINVAR_BASE_SCORES[p.strip()] for p in parts if p.strip() in CLINVAR_BASE_SCORES]
        if scores:
            base_score = max(scores)

    if base_score is None:
        return np.nan

    stars = 0.0
    if pd.notna(clinvar_stars):
        try:
            stars = min(max(float(clinvar_stars), 0.0), 4.0)
        except (ValueError, TypeError):
            stars = 0.0

    score = base_score * (0.85 + 0.0375 * stars)
    return min(max(score, 0.0), 1.0)


# Quantifies predicted molecular disruption from Ensembl VEP consequence or IMPACT tier
def compute_functional_score(consequence, impact=np.nan):
    if pd.notna(consequence):
        terms = str(consequence).lower().replace("&", ",").split(",")
        scores = [VEP_CONSEQUENCE_SCORES[t.strip()] for t in terms if t.strip() in VEP_CONSEQUENCE_SCORES]
        if scores:
            return float(max(scores))

    if pd.notna(impact):
        impact_key = str(impact).strip().upper()
        if impact_key in VEP_IMPACT_SCORES:
            return float(VEP_IMPACT_SCORES[impact_key])

    return np.nan


# Converts gnomAD allele frequencies into a [0.0, 1.0] rarity score using the higher of
# global AF and subpopulation max AF (popmax) to penalize common polymorphisms
def compute_rarity_score(gnomad_af, gnomad_status=np.nan, gnomad_popmax_af=np.nan):
    status_text = str(gnomad_status).strip().lower() if pd.notna(gnomad_status) else ""
    if status_text.startswith("api_error") or status_text == "skipped_symbolic":
        return np.nan
    if status_text == "not_found":
        return 1.0

    af_values = []
    for raw_af in (gnomad_af, gnomad_popmax_af):
        if pd.notna(raw_af):
            try:
                val = float(raw_af)
                if not np.isnan(val) and val >= 0.0:
                    af_values.append(val)
            except (ValueError, TypeError):
                pass

    if not af_values:
        return np.nan

    effective_af = max(af_values)
    if effective_af == 0.0:
        return 1.0
    elif effective_af <= 1e-5:
        return 0.95
    elif effective_af <= 1e-4:
        return 0.85
    elif effective_af <= 1e-3:
        return 0.65
    elif effective_af <= 1e-2:
        return 0.30
    elif effective_af <= 5e-2:
        return 0.10
    return 0.0


# Merges Module 2 variant annotations with Module 3 HPO phenotype scores via variant_key
def merge_annotations_and_hpo(annotated_df, hpo_df):
    left_df = annotated_df.copy()
    if hpo_df is None or hpo_df.empty:
        return left_df

    right_df = hpo_df.drop_duplicates(subset=["variant_key"], keep="first").copy()
    left_df["variant_key"] = left_df["variant_key"].astype(str)
    right_df["variant_key"] = right_df["variant_key"].astype(str)

    hpo_columns = [
        "hpo_similarity",
        "hpo_percentile",
        "hpo_simgic",
        "hpo_simgic_percentile",
        "hpo_resnik",
        "hpo_resnik_norm",
        "hpo_resnik_percentile",
        "hpo_resnik_pvalue",
        "hpo_status",
        "hpo_missing_flag",
    ]
    cols_to_add = [col for col in hpo_columns if col in right_df.columns]
    return pd.merge(left_df, right_df[["variant_key"] + cols_to_add], on="variant_key", how="left")


# Computes sub-scores for each variant, re-normalizes weights when annotations are missing,
# applies QC penalties, and ranks variants from highest to lowest priority
def compute_weighted_scores(
    merged_df,
    weights=None,
    hpo_column="hpo_resnik_percentile",
    qc_penalty_factor=0.50,
    exclude_failed_qc=False,
    coverage_alpha=0.0,
):
    coverage_alpha = float(coverage_alpha)
    if weights is None:
        weights = DEFAULT_WEIGHTS
    if abs(sum(weights.values()) - 1.0) > 1e-6:
        raise ValueError(f"Weights must sum to 1.0, got {sum(weights.values())}")

    scored_df = merged_df.copy()

    clinical_scores, functional_scores, rarity_scores = [], [], []
    for _, row in scored_df.iterrows():
        clinical_scores.append(compute_clinical_score(
            row.get("clinvar_significance"),
            row.get("clinvar_stars"),
            row.get("clinvar_match"),
        ))
        functional_scores.append(compute_functional_score(
            row.get("consequence"),
            row.get("impact"),
        ))
        rarity_scores.append(compute_rarity_score(
            row.get("gnomad_af"),
            row.get("gnomad_status"),
            row.get("gnomad_popmax_af"),
        ))

    scored_df["clinical_score"] = clinical_scores
    scored_df["functional_score"] = functional_scores
    scored_df["rarity_score"] = rarity_scores

    if hpo_column in scored_df.columns:
        scored_df[hpo_column] = pd.to_numeric(scored_df[hpo_column], errors="coerce").clip(0.0, 1.0)
    else:
        scored_df[hpo_column] = np.nan
        
    valid_mask = scored_df["clinical_score"].notna() | scored_df["hpo_resnik_percentile"].notna()
    scored_df = scored_df.loc[valid_mask].copy()

    if scored_df.empty:
        scored_df["final_score"] = pd.Series(dtype=float)
        scored_df["available_criteria_count"] = pd.Series(dtype=int)
        scored_df["score_missing_flag"] = pd.Series(dtype=bool)
        scored_df["rank"] = pd.Series(dtype=int)
        return scored_df

    criterion_map = {
        "clinical": "clinical_score",
        "phenotype": hpo_column,
        "rarity": "rarity_score",
        "functional": "functional_score",
    }

    final_scores = []
    available_counts = []
    for _, row in scored_df.iterrows():
        weighted_sum = 0.0
        available_weight = 0.0
        count = 0

        for criterion, col_name in criterion_map.items():
            val = row[col_name]
            if pd.notna(val):
                weighted_sum += weights[criterion] * float(val)
                available_weight += weights[criterion]
                count += 1

        available_counts.append(count)
        final_val = np.nan if available_weight == 0.0 else (weighted_sum / available_weight)

        # Coverage penalty: scale by (share of total weight that has evidence) ** alpha.
        # alpha = 0 -> off (original behaviour); larger alpha -> stronger penalty for missing evidence.
        if coverage_alpha > 0 and pd.notna(final_val):
            final_val = final_val * (available_weight / sum(weights.values())) ** coverage_alpha

        if pd.notna(final_val) and not exclude_failed_qc:
            failed_filter = (row.get("filter_pass") == False) and (row.get("filter_missing") == False)
            if failed_filter or (row.get("missing_gt") == True):
                final_val = final_val * qc_penalty_factor

        final_scores.append(final_val)

    scored_df["final_score"] = final_scores
    scored_df["available_criteria_count"] = available_counts
    scored_df["score_missing_flag"] = scored_df["available_criteria_count"] < 4

    scored_df = scored_df.sort_values(
        by=["final_score", "clinical_score", hpo_column, "rarity_score", "functional_score"],
        ascending=False,
        na_position="last",
    ).reset_index(drop=True)

    scored_df["rank"] = scored_df["final_score"].rank(method="min", ascending=False, na_option="bottom").astype(int)
    return scored_df


# Entry point for Module 4: automatically runs Module 3 HPO analysis if its CSV is missing,
# merges Module 2 and Module 3 tables, scores variants, and writes ranked CSV
def run_scoring_pipeline(
    annotated_csv_path="data/processed/annotated_variants.csv",
    hpo_similarity_csv_path="data/processed/hpo_similarity.csv",
    output_csv_path="data/processed/ranked_variants.csv",
    weights=None,
    hpo_column="hpo_resnik_percentile",
    coverage_alpha=0.0,
):
    annotated_df = pd.read_csv(annotated_csv_path, dtype={"chromosome": str, "sample_id": str})

    # If Module 3 output is not generated yet, automatically run the Module 3 module to create it
    if not os.path.exists(hpo_similarity_csv_path):
        try:
            from modules.phenotype_analysis import run_phenotype_step
            print(f"{hpo_similarity_csv_path} not found. Running Module 3 HPO module automatically...")
            run_phenotype_step(
                annotated_path=annotated_csv_path,
                phenotypes_path=os.path.join(os.path.dirname(annotated_csv_path), "patient_phenotypes.csv"),
                output_path=hpo_similarity_csv_path,
            )
            
            
        except Exception as err:
            print(f"Warning: Could not run Module 3 HPO module automatically ({err}).")
           

    if os.path.exists(hpo_similarity_csv_path):
        hpo_df = pd.read_csv(hpo_similarity_csv_path, dtype={"chromosome": str, "sample_id": str})
    else:
        print(f"Warning: {hpo_similarity_csv_path} still unavailable. Proceeding with {hpo_column} = NaN.")
        hpo_df = None

    merged_df = merge_annotations_and_hpo(annotated_df, hpo_df)
    ranked_df = compute_weighted_scores(
        merged_df,
        weights=weights,
        hpo_column=hpo_column,
        coverage_alpha=coverage_alpha,
    )

    output_dir = os.path.dirname(output_csv_path)
    if output_dir:
        os.makedirs(output_dir, exist_ok=True)

    ranked_df.to_csv(output_csv_path, index=False)

    print(f"  Input variants : {len(annotated_df)}")
    print(f"  Scored variants: {len(ranked_df)} (partial/missing criteria: {int(ranked_df['score_missing_flag'].sum()) if 'score_missing_flag' in ranked_df.columns else 0})")
    if not ranked_df.empty and "final_score" in ranked_df.columns:
        top = ranked_df.iloc[0]
        gene_label = top.get("gene_symbol") or top.get("gene") or top.get("variant_key", "N/A")
        print(f"  Top candidate  : {gene_label} (final_score={top['final_score']:.4f}, rank={int(top['rank'])})")
    print(f"  Saved          : {output_csv_path}")
    return ranked_df


def run_settings(run_test=True, run_ega=False, coverage_alpha=0.0):
    jobs = []
    if run_test:
        jobs.append(("Test data (pipeline check only)", "data/processed"))
    if run_ega:
        jobs.append(("EGA data", "data/processed/ega"))

    for label, folder in jobs:
        annotated = os.path.join(folder, "annotated_variants.csv")
        if not os.path.exists(annotated):
            print(f"  {label}: skipped ({annotated} not found)")
            continue
        print(f"--- {label} ---")
        run_scoring_pipeline(
            annotated_csv_path=annotated,
            hpo_similarity_csv_path=os.path.join(folder, "hpo_similarity.csv"),
            output_csv_path=os.path.join(folder, "ranked_variants.csv"),
            coverage_alpha=coverage_alpha,
        )
        # the same scoring without coverage penalty, only for comparison (Module 5)
        run_scoring_pipeline(
            annotated_csv_path=annotated,
            hpo_similarity_csv_path=os.path.join(folder, "hpo_similarity.csv"),
            output_csv_path=os.path.join(folder, "ranked_variants_alpha0.csv"),
            coverage_alpha=0.0,
        )

    

if __name__ == "__main__":
    run_settings(run_test=True, run_ega=False, coverage_alpha=0.5)   # same as main.py (COVERAGE_ALPHA = 0.5)
