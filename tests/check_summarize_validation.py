"""Simple checks for the Module 3 benchmark summary (modules/summarize_validation.py).
No download is needed: the checks use a small hand-made table of 10 cases.

Run from the repo root:
    python tests/check_summarize_validation.py

Each check prints PASS or FAIL. The last line shows how many checks failed.

The hand-made table: Resnik ranks the causal gene first in all 10 cases,
SimGIC and Jaccard rank it lower in most cases. Because the table is small and
made by hand, the correct answers can be counted by eye and compared with the code.
"""

import os
import sys

# make the project folder importable, so 'from modules import ...' works when this file is run directly
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import pandas as pd

from modules import summarize_validation as sv


def make_fake_cases():
    # 10 cases with the rank of the causal gene for each method.
    # Only the columns that the checked functions need are filled in.
    data = pd.DataFrame()
    data["used"] = [True, True, True, True, True, True, True, True, True, True]
    data["gene"] = ["G1", "G2", "G3", "G4", "G5", "G6", "G7", "G8", "G9", "G10"]
    data["n_terms"] = [5, 5, 5, 5, 5, 5, 5, 5, 5, 5]
    data["gene_size"] = [10, 20, 30, 40, 50, 60, 70, 80, 90, 100]
    data["rank_resnik"] = [1, 1, 1, 1, 1, 1, 1, 1, 1, 1]
    data["rank_simgic"] = [1, 2, 5, 8, 12, 20, 30, 40, 50, 60]
    data["rank_jaccard"] = [3, 4, 9, 15, 25, 40, 60, 80, 100, 120]
    return data


def show_result(name, expected, found):
    # Compare the expected value with the value found by the code and print the result.
    # Returns 1 if the check failed and 0 if it passed, so the failed checks can be counted.
    if expected == found:
        print("PASS:", name)
        return 0
    else:
        print("FAIL:", name, "| expected:", expected, "| found:", found)
        return 1


def check_top_share():
    # Ranks [1, 3, 20, 2]: 3 of 4 cases are in the top 10 -> 75%
    found = sv.top_share([1, 3, 20, 2], 10)
    return show_result("top-10 share of [1, 3, 20, 2]", 75.0, found)


def check_wilcoxon_counts():
    # Resnik vs SimGIC in the fake table:
    # case 1: both rank 1 -> tie; cases 2-10: Resnik rank 1, SimGIC rank 2 or lower -> Resnik better
    # So: Resnik better in 9 cases, never worse, 1 tie
    table = sv.wilcoxon_table(make_fake_cases())
    row = table[table["comparison"] == "resnik vs simgic"].iloc[0]

    failed = 0
    failed = failed + show_result("Resnik better than SimGIC", 9, int(row["A_better"]))
    failed = failed + show_result("Resnik worse than SimGIC", 0, int(row["A_worse"]))
    failed = failed + show_result("ties", 1, int(row["ties"]))
    return failed


def check_bonferroni():
    # The corrected p-value is the raw p-value times 3 (kept at most 1).
    # So it must not be smaller than the raw p-value and not larger than 1.
    table = sv.wilcoxon_table(make_fake_cases())

    failed = 0
    for i in range(len(table)):
        raw = float(table.iloc[i]["p_one_sided"])
        corrected = float(table.iloc[i]["p_bonferroni"])
        is_ok = corrected >= raw and corrected <= 1.0
        name = "Bonferroni p-value for " + table.iloc[i]["comparison"]
        failed = failed + show_result(name, True, is_ok)
    return failed


def check_top10_difference():
    # Resnik: 10 of 10 cases in the top 10 (100%)
    # SimGIC: ranks 1, 2, 5, 8 are in the top 10 -> 4 of 10 cases (40%)
    # Difference: 100 - 40 = 60 percentage points
    data = make_fake_cases()
    diff, low, high = sv.top10_difference(data["rank_resnik"], data["rank_simgic"])

    failed = 0
    failed = failed + show_result("top-10 difference", 60.0, round(diff, 1))
    failed = failed + show_result("difference is inside its 95% CI", True, low <= diff and diff <= high)
    return failed


def check_figures():
    # Both figures should be saved as files.
    # A temporary folder is used and removed at the end, so no files are left behind.
    folder = "check_figures_output"
    os.makedirs(folder, exist_ok=True)
    topk_file = os.path.join(folder, "topk.png")
    wilcoxon_file = os.path.join(folder, "wilcoxon.png")

    sv.plot_topk(make_fake_cases(), topk_file)
    sv.plot_wilcoxon(make_fake_cases(), wilcoxon_file)

    failed = 0
    failed = failed + show_result("top-k figure saved", True, os.path.exists(topk_file))
    failed = failed + show_result("Wilcoxon figure saved", True, os.path.exists(wilcoxon_file))

    # remove the test files and the folder again
    os.remove(topk_file)
    os.remove(wilcoxon_file)
    os.rmdir(folder)
    return failed


if __name__ == "__main__":
    # Run all checks and add up the number of failed checks
    total_failed = 0
    total_failed = total_failed + check_top_share()
    total_failed = total_failed + check_wilcoxon_counts()
    total_failed = total_failed + check_bonferroni()
    total_failed = total_failed + check_top10_difference()
    total_failed = total_failed + check_figures()

    print()
    if total_failed == 0:
        print("All checks passed.")
    else:
        print(total_failed, "check(s) failed.")
