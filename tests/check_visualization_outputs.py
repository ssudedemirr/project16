"""Checks that the Module 5 outputs of one case agree with their input files.

Module 5 (modules/visualization.py) does not compute scores; it copies numbers from other files.
This script checks every copied number against the file it comes from.
It prints only PASS / FAIL and counts, never gene names or positions, so the output of an
EGA case can be shared safely.

Run from the repo root, after python -m modules.visualization:
    python tests/check_visualization_outputs.py data/processed results results
    python tests/check_visualization_outputs.py data/processed/ega_runs/case1_IC data/processed/ega_runs/case1_IC results/ega/case1_IC
(1: folder with ranked_variants.csv, 2: folder with the sensitivity files, 3: folder with the Module 5 outputs)
"""

import os
import sys

# make the project folder importable, so 'from modules import ...' works when this file is run directly
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import pandas as pd

from modules import visualization as vis


def show_result(name, is_ok):
    # Print PASS or FAIL. Returns 1 if the check failed, 0 if it passed.
    if is_ok:
        print("PASS:", name)
        return 0
    print("FAIL:", name)
    return 1


def main(data_folder, sensitivity_folder, out_folder):
    ranked = pd.read_csv(os.path.join(data_folder, "ranked_variants.csv"))
    alpha0 = pd.read_csv(os.path.join(data_folder, "ranked_variants_alpha0.csv"))
    reported = pd.read_csv(os.path.join(data_folder, "reported_variants.csv"))
    sens_table = pd.read_csv(os.path.join(sensitivity_folder, "sensitivity_table.csv"))
    sens_ranks = pd.read_csv(os.path.join(sensitivity_folder, "sensitivity_ranks.csv"))
    final = pd.read_csv(os.path.join(out_folder, "final_results.csv"))
    summary = open(os.path.join(out_folder, "results_summary.md"), encoding="utf-8").read()
    failed = 0

    # 1) the causal variants are exactly the variants of the answer key
    keys = []
    for i in range(len(reported)):
        row = reported.iloc[i]
        keys.append(vis.make_key(row["chromosome"], row["position"], row["reference_allele"], row["alternate_allele"]))
    marked = list(final.loc[final["is_causal"] == True, "variant_key"])
    failed = failed + show_result("causal variants = answer key (" + str(len(keys)) + " variant(s))",
                                  sorted(marked) == sorted(keys))

    # 2) ranks in final_results.csv = ranks in the two ranking files
    rank_of = {}
    rank0_of = {}
    for i in range(len(ranked)):
        rank_of[ranked.iloc[i]["variant_key"]] = ranked.iloc[i]["rank"]
    for i in range(len(alpha0)):
        rank0_of[alpha0.iloc[i]["variant_key"]] = alpha0.iloc[i]["rank"]
    same_rank = True
    same_rank0 = True
    for i in range(len(final)):
        key = final.iloc[i]["variant_key"]
        if final.iloc[i]["rank"] != rank_of.get(key):
            same_rank = False
        if final.iloc[i]["rank_alpha0"] != rank0_of.get(key):
            same_rank0 = False
    failed = failed + show_result("rank column = ranked_variants.csv", same_rank)
    failed = failed + show_result("rank_alpha0 column = ranked_variants_alpha0.csv", same_rank0)

    # 3) the line of each causal variant in results_summary.md
    for n in range(len(keys)):
        row = ranked[ranked["variant_key"] == keys[n]]
        if len(row) == 0:
            failed = failed + show_result("causal variant " + str(n + 1) + " is in the ranking", False)
            continue
        row = row.iloc[0]
        line = (keys[n] + ": rank " + str(row["rank"]) + " of " + str(len(ranked))
                + ", final_score " + str(round(row["final_score"], 4))
                + ", criteria " + str(row["available_criteria_count"]) + " of 4"
                + " (without coverage penalty: rank " + str(rank0_of.get(keys[n])) + ")")
        failed = failed + show_result("summary line of causal variant " + str(n + 1), line in summary)
        print("      rank", row["rank"], "of", len(ranked), "| without coverage penalty:", rank0_of.get(keys[n]),
              "| criteria", row["available_criteria_count"], "of 4")

    # 4) every row of the sensitivity table in results_summary.md
    overlap_col = None
    for c in sens_table.columns:
        if c.startswith("top") and c.endswith("_overlap"):
            overlap_col = c
    for i in range(len(sens_table)):
        row = sens_table.iloc[i]
        ranks = []
        for j in range(len(sens_ranks)):
            if sens_ranks.iloc[j]["variant_id"] in keys:
                ranks.append(str(sens_ranks.iloc[j][row["scenario"]]))
        line = ("| " + row["scenario"] + " | " + str(row["spearman_vs_baseline"]) + " | "
                + str(row[overlap_col]) + " | " + ", ".join(ranks) + " |")
        failed = failed + show_result("sensitivity row " + row["scenario"], line in summary)

    # 5) number of variants with all four criteria
    n_full = (ranked["available_criteria_count"] == 4).sum()
    failed = failed + show_result("variants with all four criteria (" + str(n_full) + ")",
                                  "Variants with all four criteria: " + str(n_full) + " of " + str(len(ranked)) in summary)

    # 6) the parts of each bar in top_variants.png add up to final_score
    biggest_difference = 0
    for i in range(len(ranked)):
        parts = vis.contributions(ranked.iloc[i])
        total = 0
        for name in parts:
            total = total + parts[name]
        difference = abs(total - ranked.iloc[i]["final_score"])
        if difference > biggest_difference:
            biggest_difference = difference
    failed = failed + show_result("bar parts add up to final_score", biggest_difference < 1e-9)

    # 7) the three plots exist
    for name in ["top_variants.png", "sensitivity_plot.png", "score_distribution.png"]:
        failed = failed + show_result(name + " saved", os.path.exists(os.path.join(out_folder, name)))

    print()
    if failed == 0:
        print("All checks passed.")
    else:
        print(failed, "check(s) failed.")


if __name__ == "__main__":
    if len(sys.argv) != 4:
        print(__doc__)
        sys.exit(1)
    main(sys.argv[1], sys.argv[2], sys.argv[3])
