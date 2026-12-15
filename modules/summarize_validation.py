"""Summarize per_case.csv written by validate_phenotype_scores.py (prints Markdown tables).

Usage: python -m modules.summarize_validation per_case.csv MEDIAN_GENE_SIZE
(MEDIAN_GENE_SIZE = median number of HPO terms per gene in the HPO file, 144 for the 2026-12-09 release)
"""
import sys

import numpy as np
import pandas as pd

METHODS = ["jaccard", "simgic", "resnik"]


def ci_boot(x, fn, reps=2000, seed=1):
    # 95% bootstrap interval over cases
    rng = np.random.default_rng(seed)
    x = np.asarray(x)
    vals = [fn(x[rng.integers(0, len(x), len(x))]) for _ in range(reps)]
    return np.percentile(vals, [2.5, 97.5])


def rank_table(df):
    rows = []
    for m in METHODS:
        r = df[f"rank_{m}"].to_numpy()
        top = lambda k: (r <= k).mean() * 100
        lo, hi = ci_boot(r, lambda v: (v <= 10).mean() * 100)
        rows.append({"method": m, "top1_%": top(1), "top10_%": top(10),
                     "top10_95%CI": f"{lo:.1f}-{hi:.1f}", "top50_%": top(50),
                     "median_rank": np.median(r), "MRR": (1 / r).mean()})
    return pd.DataFrame(rows).round(3)


def main(path, genome_median):
    df = pd.read_csv(path)
    used = df[df["used"]]
    print(f"cases in sample: {len(df)}, scored (>=1 present term, exactly one causal gene in HPO file): {len(used)}")
    print(f"distinct causal genes: {used['gene'].nunique()}, median patient terms: {used['n_terms'].median():.0f}\n")
    print("## Rank of the causal gene (all cases)\n")
    print(rank_table(used).to_markdown(index=False), "\n")
    for lo, hi, label in [(1, 4, "1-4 terms"), (5, 9, "5-9 terms"), (10, 999, ">=10 terms")]:
        sub = used[(used["n_terms"] >= lo) & (used["n_terms"] <= hi)]
        if len(sub) >= 30:
            print(f"### {label} (n={len(sub)})\n")
            print(rank_table(sub).to_markdown(index=False), "\n")
    print("## Gene size dependence (per case, then summarized)\n")
    rows = []
    for m in METHODS:
        rows.append({"method": m,
                     "median_spearman_score_vs_gene_size": used[f"rho_size_{m}"].median(),
                     "IQR": f"{used[f'rho_size_{m}'].quantile(.25):.2f} to {used[f'rho_size_{m}'].quantile(.75):.2f}",
                     "median_size_of_top50_genes": used[f"top50_median_size_{m}"].median()})
    print(pd.DataFrame(rows).round(3).to_markdown(index=False))
    print(f"\n(median gene size over all genes in the HPO file: {genome_median})")
    # causal gene size vs rank: does a large causal gene help or hurt each method?
    print("\n## Rank of the causal gene by size of the causal gene (median rank)\n")
    used = used.copy()
    used["size_bin"] = pd.qcut(used["gene_size"], 4, duplicates="drop")
    print(used.groupby("size_bin", observed=True)[[f"rank_{m}" for m in METHODS]].median().round(1).to_markdown())


if __name__ == "__main__":
    if len(sys.argv) != 3:
        print("Usage: python -m modules.summarize_validation per_case.csv MEDIAN_GENE_SIZE")
        sys.exit(1)
    main(sys.argv[1], sys.argv[2])
