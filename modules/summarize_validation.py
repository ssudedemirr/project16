"""Benchmark of Module 3: Jaccard, SimGIC and Resnik are compared on public Phenopacket Store
cases with a known causal gene. Only public data is used (no EGA data). The results are
used only to choose the phenotype measure; no other module reads them.

Why a separate benchmark: the EGA data has only three cases, which is too few to compare
three methods. The Phenopacket Store has thousands of published cases with a known causal
gene, and these cases were not used to build the pipeline.

How to run (from the repo root):

  In the terminal:
    python -m modules.summarize_validation data/processed/validation/per_case.csv 144
  In Jupyter (the tables and figures are shown under the cell):
    from modules import summarize_validation as sv
    sv.main("data/processed/validation/per_case.csv", 144, show=True)

  144 = median number of HPO terms per gene in the HPO file (2026-12-09 release).
  An output folder can be given as a third value; the default is results/benchmark.

Output files (in results/benchmark/):
    benchmark_summary.md        all tables below in one file (the same text as on the screen)
    benchmark_ranks.csv         top 1 / 10 / 50 share, median rank and MRR for each method
    benchmark_wilcoxon.csv      Wilcoxon test for each pair of methods
    benchmark_gene_size.csv     how much the scores depend on the size of the gene
    benchmark_topk.png          share of cases with the causal gene in the top 1 / 10 / 50
    benchmark_wilcoxon.png      for each pair of methods: in how many cases each method ranked
                                the causal gene higher (the data behind the Wilcoxon test)
"""
import os
import sys

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import wilcoxon

# Default folder for the output files
OUT_DIR = os.path.join("results", "benchmark")

# The three phenotype similarity methods that are compared
METHODS = ["jaccard", "simgic", "resnik"]
# Method names as they are written in the figures
NAMES = {"jaccard": "Jaccard", "simgic": "SimGIC", "resnik": "Resnik"}
# One fixed color per method, used in the top-k figure
COLORS = {"jaccard": "#257de0", "simgic": "#f47230", "resnik": "#00b894"}
# Pairs for the Wilcoxon test (method A, method B): is A better than B?
PAIRS = [("resnik", "jaccard"), ("resnik", "simgic"), ("simgic", "jaccard")]
# Colors for the Wilcoxon figure: A better, same rank, A worse
OUTCOME_COLORS = {"better": "#3b5ba5", "tie": "#c8c8c8", "worse": "#c0504d"}


def top_share(ranks, k):
    # Percentage of cases where the causal gene is in the top k.
    # Example: ranks [1, 3, 20, 2] and k = 10 -> 3 of 4 cases -> 75.0
    ranks = np.asarray(ranks)
    return (ranks <= k).mean() * 100


def top10_ci(ranks, reps=2000, seed=1):
    # 95% bootstrap interval for the top-10 share.
    # Bootstrap: draw the same number of cases again at random (with replacement),
    # compute the top-10 share, and repeat this 2000 times.
    # The middle 95% of these 2000 values is the interval.
    rng = np.random.default_rng(seed)  # fixed seed -> same result every run
    ranks = np.asarray(ranks)
    n = len(ranks)
    values = []
    for i in range(reps):
        pick = rng.integers(0, n, n)  # positions of the cases drawn in this round
        values.append(top_share(ranks[pick], 10))
    lo, hi = np.percentile(values, [2.5, 97.5])
    return lo, hi


def rank_table(df):
    # One row per method: how often the causal gene is near the top of the list.
    # top1/top10/top50: % of cases with the causal gene in the top 1, 10 or 50
    # median_rank: the middle rank over all cases (lower is better)
    # MRR (mean reciprocal rank): average of 1/rank, rank 1 -> 1.0, rank 2 -> 0.5, ...
    rows = []
    for m in METHODS:
        ranks = df["rank_" + m].to_numpy()
        lo, hi = top10_ci(ranks)
        rows.append({"method": m,
                     "top1_%": top_share(ranks, 1),
                     "top10_%": top_share(ranks, 10),
                     "top10_95%CI": f"{lo:.1f}-{hi:.1f}",
                     "top50_%": top_share(ranks, 50),
                     "median_rank": np.median(ranks),
                     "MRR": (1 / ranks).mean()})
    return pd.DataFrame(rows).round(3)


def top10_difference(rank_a, rank_b, reps=2000, seed=1):
    # Difference in top-10 share (percentage points) between method A and method B,
    # with a 95% paired bootstrap interval (the same cases are drawn for both methods).
    in_top_a = np.asarray(rank_a) <= 10  # True if the causal gene is in the top 10
    in_top_b = np.asarray(rank_b) <= 10
    diff = (in_top_a.mean() - in_top_b.mean()) * 100
    rng = np.random.default_rng(seed)
    n = len(in_top_a)
    values = []
    for i in range(reps):
        pick = rng.integers(0, n, n)  # one bootstrap sample of cases
        values.append((in_top_a[pick].mean() - in_top_b[pick].mean()) * 100)
    lo, hi = np.percentile(values, [2.5, 97.5])
    return diff, lo, hi


def p_text(p):
    # Write a p-value as text, for example 5.7e-112.
    # With thousands of cases a p-value can be smaller than the smallest number the computer
    # can store (about 1e-308); it is then stored as 0. Writing "0" would be wrong, so "< 1e-300" is written.
    if p == 0:
        return "< 1e-300"
    return f"{p:.1e}"


def wilcoxon_table(df):
    # Wilcoxon signed-rank test for paired data: both methods rank the causal gene in the
    # same cases, so the two ranks of one case form a pair.
    # For each case the test looks at the difference between the two ranks:
    # which method was better, and by how much. Then it checks whether one method is
    # better in more cases (and by larger differences) than expected by chance.
    # One-sided test: method A gives lower (better) ranks than method B.
    # A rank-based test is used because the ranks are not normally distributed.
    # Cases with equal ranks (ties) are left out by the test.
    # Bonferroni correction: three comparisons are made, so each p-value is multiplied
    # by 3 (and kept at most 1). This lowers the chance of a false positive result.
    rows = []
    for pair in PAIRS:
        a = pair[0]
        b = pair[1]
        rank_a = df["rank_" + a]
        rank_b = df["rank_" + b]
        result = wilcoxon(rank_a, rank_b, alternative="less")
        p_corrected = min(1.0, result.pvalue * len(PAIRS))
        diff, lo, hi = top10_difference(rank_a, rank_b)
        rows.append({"comparison": a + " vs " + b,
                     "A_better": int((rank_a < rank_b).sum()),  # A ranked the gene higher
                     "A_worse": int((rank_a > rank_b).sum()),   # B ranked the gene higher
                     "ties": int((rank_a == rank_b).sum()),     # same rank
                     "p_one_sided": p_text(result.pvalue),
                     "p_bonferroni": p_text(p_corrected),
                     "top10_diff_pp": round(diff, 1),
                     "top10_diff_95%CI": f"{lo:.1f} to {hi:.1f}"})
    return pd.DataFrame(rows)


def finish_figure(out_file, show):
    # Save the figure as a png file.
    # show=True: also show it on the screen (for example under a Jupyter cell).
    # show=False: only save it and close it (used in the terminal and in the checks).
    plt.savefig(out_file, dpi=150, bbox_inches="tight")  # "tight" cuts the empty space around the figure
    print("saved", out_file)
    if show:
        plt.show()
    else:
        plt.close()


def plot_topk(df, out_file, show=False):
    # Grouped bar chart: share of cases with the causal gene in the top 1, 10 and 50.
    ks = [1, 10, 50]
    width = 0.26  # width of one bar
    plt.figure(figsize=(7, 4))
    for i in range(len(METHODS)):
        m = METHODS[i]
        ranks = df["rank_" + m].to_numpy()
        for j in range(len(ks)):
            share = top_share(ranks, ks[j])
            x = j + (i - 1) * width  # bars of one k next to each other
            label = None
            if j == 0:
                label = NAMES[m]  # one legend entry per method
            plt.bar(x, share, width, color=COLORS[m], label=label, edgecolor="white")
            plt.text(x, share + 1, str(round(share)), ha="center", fontsize=8)  # value above the bar
    plt.xticks(range(len(ks)), ["top 1", "top 10", "top 50"])
    plt.ylabel("cases with the causal gene (%)")
    plt.ylim(0, 100)
    plt.title("Rank of the causal gene (" + str(len(df)) + " Phenopacket Store cases)")
    plt.legend(frameon=False)
    plt.tight_layout()
    finish_figure(out_file, show)


def plot_wilcoxon(df, out_file, show=False):
    # One horizontal bar per comparison (for example "resnik vs jaccard").
    # The bar is split into three parts:
    #   blue  = cases where the first method ranked the causal gene higher
    #   gray  = cases with the same rank
    #   red   = cases where the second method ranked the causal gene higher
    # These are the paired results used by the Wilcoxon test.
    # The Bonferroni-corrected p-value is written at the end of each bar.
    table = wilcoxon_table(df)
    n_cases = len(df)

    plt.figure(figsize=(8, 3.2))
    for i in range(len(table)):
        row = table.iloc[i]
        better = row["A_better"]
        ties = row["ties"]
        worse = row["A_worse"]

        # the three parts of the bar are drawn one after the other (left = start position)
        plt.barh(i, better, color=OUTCOME_COLORS["better"], edgecolor="white", height=0.6)
        plt.barh(i, ties, left=better, color=OUTCOME_COLORS["tie"], edgecolor="white", height=0.6)
        plt.barh(i, worse, left=better + ties, color=OUTCOME_COLORS["worse"], edgecolor="white", height=0.6)

        # number of cases written in the middle of each part (only if the part is wide enough)
        parts = [(better, 0, "white"), (ties, better, "black"), (worse, better + ties, "white")]
        for part in parts:
            count = part[0]
            start = part[1]
            text_color = part[2]
            if count >= n_cases * 0.04:
                plt.text(start + count / 2, i, str(count), ha="center", va="center",
                         color=text_color, fontsize=9)

        # p-value after the end of the bar
        plt.text(n_cases * 1.02, i, "p = " + row["p_bonferroni"], va="center", fontsize=9)

    # names of the comparisons on the y axis, for example "Resnik vs Jaccard"
    names = []
    for pair in PAIRS:
        names.append(NAMES[pair[0]] + " vs " + NAMES[pair[1]])
    plt.yticks(range(len(table)), names)
    plt.gca().invert_yaxis()  # first comparison at the top

    plt.xlim(0, n_cases * 1.22)  # leave space on the right for the p-values
    plt.xlabel("number of cases (" + str(n_cases) + " Phenopacket Store cases)")
    plt.title("Wilcoxon signed-rank test: which method ranks the causal gene higher?")

    # legend: one entry for each part of the bar (empty bars are used only for the labels)
    plt.barh(0, 0, color=OUTCOME_COLORS["better"], label="first method better")
    plt.barh(0, 0, color=OUTCOME_COLORS["tie"], label="same rank")
    plt.barh(0, 0, color=OUTCOME_COLORS["worse"], label="second method better")
    plt.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.45, -0.28), ncol=3, fontsize=9)

    plt.tight_layout()
    finish_figure(out_file, show)


def write_line(lines, text):
    # Print one piece of text on the screen and keep it in the list "lines",
    # so the same text can be saved to benchmark_summary.md at the end.
    print(text)
    lines.append(text)


def main(path, genome_median, out_dir=OUT_DIR, show=False):
    # path: per_case.csv written by validate_phenotype_scores.py
    # out_dir: folder for the output files (created if it does not exist)
    # show: True in Jupyter to show the figures under the cell
    os.makedirs(out_dir, exist_ok=True)
    lines = []  # all printed text, saved to benchmark_summary.md at the end

    # Read the per-case results; "used" = the case could be scored
    df = pd.read_csv(path)
    used = df[df["used"]].copy()
    write_line(lines, "# Module 3 benchmark: Jaccard, SimGIC and Resnik on Phenopacket Store cases\n")
    write_line(lines, f"cases in sample: {len(df)}, scored (>=1 present term, exactly one causal gene in HPO file): {len(used)}")
    write_line(lines, f"distinct causal genes: {used['gene'].nunique()}, median patient terms: {used['n_terms'].median():.0f}\n")

    # 1) How often each method puts the causal gene near the top
    ranks = rank_table(used)
    ranks.to_csv(os.path.join(out_dir, "benchmark_ranks.csv"), index=False)
    write_line(lines, "## Rank of the causal gene (all cases)\n")
    write_line(lines, ranks.to_markdown(index=False) + "\n")

    # 2) Paired comparison of the methods
    tests = wilcoxon_table(used)
    tests.to_csv(os.path.join(out_dir, "benchmark_wilcoxon.csv"), index=False)
    write_line(lines, "## Paired comparison of the methods (Wilcoxon signed-rank)\n")
    write_line(lines, tests.to_markdown(index=False) + "\n")

    # 3) The same rank table for patients with few, medium and many HPO terms
    #    (only groups with at least 30 cases are shown)
    groups = [(1, 4, "1-4 terms"), (5, 9, "5-9 terms"), (10, 999, ">=10 terms")]
    for group in groups:
        lo = group[0]
        hi = group[1]
        label = group[2]
        sub = used[(used["n_terms"] >= lo) & (used["n_terms"] <= hi)]
        if len(sub) >= 30:
            write_line(lines, f"### {label} (n={len(sub)})\n")
            write_line(lines, rank_table(sub).to_markdown(index=False) + "\n")

    # 4) Gene size: do the scores depend on how many HPO terms a gene has?
    #    A positive Spearman value means large genes get higher scores.
    rows = []
    for m in METHODS:
        rho = used["rho_size_" + m]
        rows.append({"method": m,
                     "median_spearman_score_vs_gene_size": rho.median(),
                     "IQR": f"{rho.quantile(.25):.2f} to {rho.quantile(.75):.2f}",
                     "median_size_of_top50_genes": used["top50_median_size_" + m].median()})
    size_table = pd.DataFrame(rows).round(3)
    size_table.to_csv(os.path.join(out_dir, "benchmark_gene_size.csv"), index=False)
    write_line(lines, "## Gene size dependence (per case, then summarized)\n")
    write_line(lines, size_table.to_markdown(index=False))
    write_line(lines, f"\n(median gene size over all genes in the HPO file: {genome_median})")

    # 5) Causal gene size vs rank: does a large causal gene help or hurt each method?
    #    The cases are split into 4 equal groups by the size of the causal gene.
    used["size_bin"] = pd.qcut(used["gene_size"], 4, duplicates="drop")
    rank_columns = []
    for m in METHODS:
        rank_columns.append("rank_" + m)
    by_size = used.groupby("size_bin", observed=True)[rank_columns].median().round(1)
    write_line(lines, "\n## Rank of the causal gene by size of the causal gene (median rank)\n")
    write_line(lines, by_size.to_markdown() + "\n")

    # 6) Limits of the test set
    #    a) Are the causal genes larger than an average gene? (larger genes help Resnik)
    #    b) Top-10 share only for cases whose causal gene is not larger than the median gene
    #    c) How much of the test set comes from the 10 most frequent causal genes?
    write_line(lines, "## Limits of the test set\n")
    median_all = float(genome_median)
    write_line(lines, f"- median size of the causal genes: {used['gene_size'].median():.0f} "
                      f"(median over all genes in the HPO file: {median_all:.0f})")
    small = used[used["gene_size"] <= median_all]
    text = f"- cases with a causal gene of {median_all:.0f} terms or fewer: {len(small)}; top-10 share:"
    for m in METHODS:
        text = text + f" {m} {top_share(small['rank_' + m], 10):.1f}%"
    write_line(lines, text)
    gene_counts = used["gene"].value_counts()
    top10_genes_share = gene_counts.head(10).sum() / len(used) * 100
    write_line(lines, f"- the 10 most frequent causal genes make up {top10_genes_share:.1f}% of the cases\n")

    # 7) Save all printed text in one file
    summary_file = os.path.join(out_dir, "benchmark_summary.md")
    with open(summary_file, "w") as handle:
        handle.write("\n".join(lines).rstrip() + "\n")   # one line break at the end of the file
    print("saved", summary_file)

    # 8) Figures
    plot_topk(used, os.path.join(out_dir, "benchmark_topk.png"), show)
    plot_wilcoxon(used, os.path.join(out_dir, "benchmark_wilcoxon.png"), show)


if __name__ == "__main__":
    # Terminal use: python -m modules.summarize_validation per_case.csv 144 [OUT_FOLDER]
    if len(sys.argv) not in (3, 4):
        print("Usage: python -m modules.summarize_validation per_case.csv MEDIAN_GENE_SIZE [OUT_FOLDER]")
        sys.exit(1)
    out_folder = OUT_DIR
    if len(sys.argv) == 4:
        out_folder = sys.argv[3]
    main(sys.argv[1], sys.argv[2], out_folder)
