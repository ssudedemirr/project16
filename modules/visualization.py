"""Module 5: visualization and results (Task 5).

Reads the outputs of the other modules and makes the plots, final_results.csv
and results_summary.md for each case. It does not score or rank anything.

Input (one folder per case):
- ranked_variants.csv: Module 4a (scoring.py), final ranking
- ranked_variants_alpha0.csv: earlier ranking without coverage penalty (optional)
- reported_variants.csv: answer key, Module 1 (optional)
- sensitivity_ranks.csv, sensitivity_table.csv: Module 4b (optional)
If an optional file is missing, that step is skipped with a message.

Output (one folder per case):
- top_variants.png: top 10 variants, part of each criterion in final_score
- sensitivity_plot.png: rank of the top candidates in each weight scenario
- score_distribution.png: score of every variant by final rank (final_score, Resnik percentile)
- final_results.csv: main columns, missing_data_flag, is_causal, rank_alpha0
- results_summary.md: top variants, causal rank, sensitivity, missing data, limitations

Important rules:
- The causal variant is marked ONLY if it is in reported_variants.csv (verified answer key).
- Missing values stay NA. They are never set to 0 or 'benign'. The number of NA
  values is shown on the plot axes and in results_summary.md.
- The criterion weights are read from scoring.py (DEFAULT_WEIGHTS), not written here.

Run from the project folder:
    python -m modules.visualization
Tests:
    python -m pytest tests/test_visualization.py -v

DATA RULE: EGA outputs go to results/ega/<case>/ (gitignored). Never commit them.
"""

import os
import pandas as pd
import matplotlib
matplotlib.use("Agg")  # save plots as files, no window
import matplotlib.pyplot as plt

from modules.scoring import DEFAULT_WEIGHTS


# 1. Settings

TOP_N = 10  # number of variants in the bar chart

# criterion -> column in ranked_variants.csv (phenotype = Resnik percentile, like scoring.py)
SCORE_COLUMNS = {
    "clinical": "clinical_score",
    "phenotype": "hpo_resnik_percentile",
    "rarity": "rarity_score",
    "functional": "functional_score",
}

# criterion -> bar color
COLORS = {
    "clinical": "#257de0",
    "phenotype": "#f47230",
    "rarity": "#00b894",
    "functional": "#f2a600",
}


# 2. Read the input files

def read_csv_if_exists(path):
    """Read a CSV file. If it does not exist, print a message and return None."""
    if os.path.exists(path):
        return pd.read_csv(path)
    print("  Not found:", path)
    return None


def read_inputs(data_folder, sensitivity_folder):
    """Read the five input files of one case."""
    ranked = read_csv_if_exists(data_folder + "/ranked_variants.csv")
    ranked_old = read_csv_if_exists(data_folder + "/ranked_variants_alpha0.csv")
    reported = read_csv_if_exists(data_folder + "/reported_variants.csv")
    sens_ranks = read_csv_if_exists(sensitivity_folder + "/sensitivity_ranks.csv")
    sens_table = read_csv_if_exists(sensitivity_folder + "/sensitivity_table.csv")
    return ranked, ranked_old, reported, sens_ranks, sens_table


# 3. Mark the causal variant (only from reported_variants.csv)

def make_key(chromosome, position, ref, alt):
    """Build the variant key like Module 2: chromosome_position_ref_alt."""
    return str(chromosome) + "_" + str(position) + "_" + str(ref) + "_" + str(alt)


def mark_causal(ranked, reported):
    """Add the column is_causal: True only for the variants in reported_variants.csv."""
    ranked["is_causal"] = False
    if reported is None:
        return ranked
    for i in range(len(reported)):
        row = reported.iloc[i]
        # build the same key as in ranked_variants.csv to find the variant
        key = make_key(row["chromosome"], row["position"],
                       row["reference_allele"], row["alternate_allele"])
        ranked.loc[ranked["variant_key"] == key, "is_causal"] = True
    return ranked


def causal_keys(ranked):
    """List of the variant keys marked as causal."""
    keys = []
    for i in range(len(ranked)):
        if ranked.iloc[i]["is_causal"] == True:
            keys.append(ranked.iloc[i]["variant_key"])
    return keys


# 4. Plot 1: top variants (stacked bar)

def contributions(row):
    """Split final_score into the part of each criterion. A missing (NA) criterion gives 0."""
    parts = {}
    total = 0
    for name in SCORE_COLUMNS:
        value = row[SCORE_COLUMNS[name]]
        if pd.isna(value):
            parts[name] = 0
        else:
            parts[name] = DEFAULT_WEIGHTS[name] * value
        total = total + parts[name]
    # scale the parts so that the bar height is equal to final_score
    for name in parts:
        if total > 0:
            parts[name] = parts[name] / total * row["final_score"]
    return parts


def plot_top_variants(ranked, out_file):
    """Stacked bar chart of the top variants, causal variant in red."""
    top = ranked.sort_values("rank").head(TOP_N)

    # label: rank, gene and position
    labels = []
    for i in range(len(top)):
        row = top.iloc[i]
        labels.append("#" + str(row["rank"]) + " " + str(row["gene"]) + "\n" + str(row["position"]))
    x = list(range(len(top)))
    bottom = [0] * len(top)  # start of the next part of each bar

    plt.figure(figsize=(11, 5))
    for name in SCORE_COLUMNS:
        heights = []
        for i in range(len(top)):
            heights.append(contributions(top.iloc[i])[name])
        plt.bar(x, heights, bottom=bottom, color=COLORS[name], label=name, edgecolor="white")
        for i in range(len(bottom)):
            bottom[i] = bottom[i] + heights[i]

    for i in range(len(top)):
        if top.iloc[i]["is_causal"] == True:
            plt.text(i, bottom[i] + 0.02, "causal", ha="center", color="red", fontsize=9)

    plt.xticks(x, labels, fontsize=8)
    plt.ylim(0, 1.1)
    plt.ylabel("final_score")
    plt.title("Top " + str(len(top)) + " variants: contribution of each criterion")
    plt.legend()
    plt.tight_layout()
    plt.savefig(out_file, dpi=150)
    plt.close()
    print("  Saved:", out_file)


# 5. Plot 2: rank in the weight scenarios (Module 4b)

def plot_sensitivity(sens_ranks, ranked, out_file):
    """Rank of the top 5 baseline variants and the causal variant in every scenario."""
    scenarios = list(sens_ranks.columns[1:])  # first column is variant_id
    keys = causal_keys(ranked)

    # gene names from ranked_variants.csv
    gene_of = {}
    for i in range(len(ranked)):
        gene_of[ranked.iloc[i]["variant_key"]] = ranked.iloc[i]["gene"]

    plt.figure(figsize=(11, 5))
    for i in range(len(sens_ranks)):
        row = sens_ranks.iloc[i]
        variant = row["variant_id"]
        # top 5 in Baseline + causal variant
        if row["Baseline"] <= 5 or variant in keys:
            ranks = []
            for s in scenarios:
                ranks.append(row[s])
            label = str(gene_of.get(variant)) + " " + variant[:20]
            if variant in keys:
                plt.plot(scenarios, ranks, "o-", color="red", linewidth=3, label=label + " (causal)")
            else:
                plt.plot(scenarios, ranks, "o-", label=label)

    plt.gca().invert_yaxis()  # rank 1 at the top
    plt.xticks(rotation=30, ha="right", fontsize=8)
    plt.ylabel("rank (1 = best)")
    plt.title("Rank across weight scenarios")
    plt.legend(fontsize=7, loc="upper left", bbox_to_anchor=(1.01, 1))
    plt.grid(axis="y", alpha=0.3)
    plt.tight_layout()
    plt.savefig(out_file, dpi=150)
    plt.close()
    print("  Saved:", out_file)


# 6. Plot 3: score of every variant by its final rank (final_score and Resnik percentile)

def plot_score_distribution(ranked, out_file):
    """Score of every variant, ordered by final rank; the causal variant is a red, labelled point.

    x axis: final rank (1 = best), y axis: the score. One point per variant, so the reader can see
    exactly where the causal variant is and how many variants are above it.
    Panels: final_score and the phenotype score used in the scoring (Resnik percentile).
    Jaccard is not shown: it is not used in the scoring (it is compared with Resnik in Module 3).
    """
    columns = ["final_score", "hpo_resnik_percentile"]
    titles = ["Total score", "HPO Resnik percentile (phenotype score)"]
    # name of the value in the label of the causal point (not a p-value)
    value_names = ["final score", "Resnik percentile"]
    data = ranked.sort_values("rank")

    plt.figure(figsize=(10, 4))
    for k in range(2):
        col = columns[k]
        plt.subplot(1, 2, k + 1)
        # all variants as grey points; NA values are not drawn, their number is written on the axis
        n_missing = data[col].isna().sum()
        others = data[(data["is_causal"] == False) & data[col].notna()]
        plt.scatter(others["rank"], others[col], color="#9e9e9e", s=25, label="other variants")
        # causal variant(s) as red points with a label
        causal = data[data["is_causal"] == True]
        first = True
        offset = -34   # first label below the point
        for i in range(len(causal)):
            row = causal.iloc[i]
            if pd.isna(row[col]):
                continue
            label = None
            if first:
                label = "causal variant"
                first = False
            plt.scatter(row["rank"], row[col], color="red", s=70, zorder=3, label=label)
            plt.annotate("causal variant\nrank " + str(row["rank"]) + " of " + str(len(data))
                         + "\n" + value_names[k] + " " + str(round(row[col], 3)),
                         (row["rank"], row[col]), textcoords="offset points", xytext=(8, offset),
                         color="red", fontsize=8)
            offset = 10 if offset < 0 else -34   # next causal label on the other side, so labels do not overlap
        plt.title(titles[k])
        plt.xlabel("final rank (1 = best)   |   " + str(n_missing) + " NA in " + col)
        plt.ylabel(col)
        plt.xticks(range(1, len(data) + 1, max(1, len(data) // 10)))
        plt.grid(axis="y", alpha=0.3)
        plt.margins(x=0.15, y=0.4)   # space around the points for the labels
        if col == "hpo_resnik_percentile":
            plt.yticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])   # a percentile is never above 1
        plt.legend(fontsize=7, loc="best")   # matplotlib puts the legend where it covers the fewest points
    plt.suptitle("Where is the causal variant among all " + str(len(data)) + " candidates?")
    plt.tight_layout()
    plt.savefig(out_file, dpi=150)
    plt.close()
    print("  Saved:", out_file)


# 7. final_results.csv

def save_final_results(ranked, ranked_old, out_file):
    """Save the main columns and the earlier rank (alpha = 0)."""
    # add the earlier rank so both rankings can be compared
    if ranked_old is not None:
        old_rank = {}  # variant_key -> earlier rank
        for i in range(len(ranked_old)):
            old_rank[ranked_old.iloc[i]["variant_key"]] = ranked_old.iloc[i]["rank"]
        rank_alpha0 = []
        for i in range(len(ranked)):
            rank_alpha0.append(old_rank.get(ranked.iloc[i]["variant_key"]))
        ranked["rank_alpha0"] = rank_alpha0

    columns = ["rank", "rank_alpha0", "gene", "variant_key", "consequence", "clinvar_significance",
               "gnomad_af", "clinical_score", "functional_score", "rarity_score",
               "hpo_resnik_percentile", "final_score",
               "missing_data_flag", "missing_fields", "is_causal"]
    # keep only the columns that exist
    keep = []
    for c in columns:
        if c in ranked.columns:
            keep.append(c)
    ranked.sort_values("rank")[keep].to_csv(out_file, index=False)
    print("  Saved:", out_file)


# 8. results_summary.md

def write_summary(ranked, sens_ranks, sens_table, case_name, out_file):
    """Write a short summary: top variants, causal rank, sensitivity, missing data."""
    f = open(out_file, "w", encoding="utf-8")
    f.write("# Results summary: " + case_name + "\n\n")
    f.write("Scored variants: " + str(len(ranked)) + "\n\n")

    f.write("## Top 5 candidates\n\n")
    f.write("| Rank | Gene | Variant | final_score |\n|---|---|---|---|\n")
    top = ranked.sort_values("rank").head(5)
    for i in range(len(top)):
        row = top.iloc[i]
        f.write("| " + str(row["rank"]) + " | " + str(row["gene"]) + " | " + row["variant_key"]
                + " | " + str(round(row["final_score"], 3)) + " |\n")

    f.write("\n## Known causal variant\n\n")
    causal = ranked[ranked["is_causal"] == True]
    if len(causal) == 0:
        f.write("No verified causal variant: nothing is marked in the plots.\n")
    for i in range(len(causal)):
        row = causal.iloc[i]
        text = "- " + str(row["gene"]) + " " + row["variant_key"] + ": rank " + str(row["rank"])
        text = text + " of " + str(len(ranked))
        text = text + ", final_score " + str(round(row["final_score"], 4))
        if "available_criteria_count" in ranked.columns:
            text = text + ", criteria " + str(row["available_criteria_count"]) + " of 4"
        if "rank_alpha0" in ranked.columns:
            text = text + " (without coverage penalty: rank " + str(row["rank_alpha0"]) + ")"
        f.write(text + "\n")

    f.write("\n## Sensitivity of the ranking (Module 4b)\n\n")
    if sens_table is None:
        f.write("No sensitivity results for this case.\n")
    else:
        keys = causal_keys(ranked)
        f.write("| Scenario | Spearman | Top-k overlap | Causal rank |\n|---|---|---|---|\n")
        # the overlap column is called top3_overlap or top10_overlap (it depends on the number of variants)
        overlap_col = None
        for c in sens_table.columns:
            if c.startswith("top") and c.endswith("_overlap"):
                overlap_col = c
        for i in range(len(sens_table)):
            row = sens_table.iloc[i]
            # rank of every causal variant in this scenario (a case can have more than one)
            causal_ranks = []
            for j in range(len(sens_ranks)):
                if sens_ranks.iloc[j]["variant_id"] in keys:
                    causal_ranks.append(str(sens_ranks.iloc[j][row["scenario"]]))
            causal_text = "NA"
            if len(causal_ranks) > 0:
                causal_text = ", ".join(causal_ranks)
            overlap_text = "NA"
            if overlap_col is not None:
                overlap_text = str(row[overlap_col])
            f.write("| " + row["scenario"] + " | " + str(row["spearman_vs_baseline"]) + " | "
                    + overlap_text + " | " + causal_text + " |\n")
        f.write("\nNote: the Baseline scenario of Module 4b is the final ranking "
                "(coverage penalty, alpha = 0.5).\n")

    f.write("\n## Missing data\n\n")
    for name in SCORE_COLUMNS:
        col = SCORE_COLUMNS[name]
        n_na = ranked[col].isna().sum()
        f.write("- " + name + " (" + col + "): " + str(n_na) + " of " + str(len(ranked)) + " are NA\n")
    if "available_criteria_count" in ranked.columns:
        n_full = (ranked["available_criteria_count"] == 4).sum()
        f.write("- Variants with all four criteria: " + str(n_full) + " of " + str(len(ranked)) + "\n")
    f.write("- Missing values stay NA. They are never set to 0 or 'benign'.\n")

    f.write("\n## Limitations\n\n")
    f.write("- The coverage penalty (alpha = 0.5) was chosen after looking at these cases, "
            "so it is not an independent validation. Both rankings are shown.\n")
    f.write("- Only a few cases; the weights are a choice of the team.\n")
    f.write("- EGA results are controlled-access data and are not shared on GitHub.\n")
    f.close()
    print("  Saved:", out_file)


# 9. Run one case

def run_case(data_folder, sensitivity_folder, out_folder, case_name):
    """Read the inputs of one case and make the five outputs."""
    print("---", case_name, "---")
    ranked, ranked_old, reported, sens_ranks, sens_table = read_inputs(data_folder, sensitivity_folder)
    if ranked is None:
        print("  Skipped: no ranked_variants.csv")
        return
    os.makedirs(out_folder, exist_ok=True)

    ranked = mark_causal(ranked, reported)
    plot_top_variants(ranked, out_folder + "/top_variants.png")
    if sens_ranks is not None:
        plot_sensitivity(sens_ranks, ranked, out_folder + "/sensitivity_plot.png")
    plot_score_distribution(ranked, out_folder + "/score_distribution.png")
    save_final_results(ranked, ranked_old, out_folder + "/final_results.csv")
    write_summary(ranked, sens_ranks, sens_table, case_name, out_folder + "/results_summary.md")


if __name__ == "__main__":
    # test patient (public data)
    run_case("data/processed", "results", "results", "Test patient (CRELD1)")

    # EGA cases (results/ega/ is in .gitignore)
    for case in ["case1_IC", "case2_IC", "case4_IC"]:
        folder = "data/processed/ega_runs/" + case
        run_case(folder, folder, "results/ega/" + case, case)