"""
Validation of the three HPO scores on Phenopacket Store cases with a known diagnosis.

What it does (two questions):
  1. Rank test: for every case, score ALL genes of the HPO file with Jaccard, simGIC
     and Resnik and look at the rank of the reported causal gene (1 = best).
     Summary: top-1 / top-10 / top-50 share, median rank, MRR (mean of 1/rank).
  2. Size test: how do the scores depend on the number of HPO terms of a gene?
     Per case: Spearman correlation between score and gene size, and the median
     size of the 50 best-scoring genes.

Only public data is used (Phenopacket Store release zip). No EGA data.

Usage (all cases, as in docs/phenotype_similarity.md; about 25 minutes with 2 workers):
    python -m modules.validate_phenotype_scores --zip data/raw/all_phenopackets.zip \
        --hpo-dir data/raw --out data/processed/validation --n 0 --workers 2
(--n 1000 --seed 3 gives a quick random sample of 1,000 cases instead)
Then make the tables and figures:
    python -m modules.summarize_validation data/processed/validation/per_case.csv 144
"""
import argparse
import json
import random
import sys
import time
import zipfile
from multiprocessing import Pool
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from modules import gene_phenotype_mapping as gpm          # noqa: E402
from modules import hpo_parser                              # noqa: E402
from modules import phenotype_ic_similarity as ps                 # noqa: E402

STATE = {}


def read_case(doc):
    # Present HPO terms and the set of causal gene symbols of one phenopacket
    rows = [{"hpo_id": f["type"]["id"], "excluded": bool(f.get("excluded", False))}
            for f in doc.get("phenotypicFeatures", []) if f.get("type", {}).get("id")]
    genes = set()
    for interp in doc.get("interpretations", []):
        for item in interp.get("diagnosis", {}).get("genomicInterpretations", []):
            if item.get("interpretationStatus", "CAUSATIVE") not in ("CAUSATIVE", "UNKNOWN_STATUS"):
                continue
            vd = item.get("variantInterpretation", {}).get("variationDescriptor", {})
            sym = gpm.normalize_gene_symbol(vd.get("geneContext", {}).get("symbol"))
            if sym:
                genes.add(sym)
    return pd.DataFrame(rows, columns=["hpo_id", "excluded"]), genes


def init_worker(hpo_dir):
    hpo_dir = Path(hpo_dir)
    STATE["onto"] = hpo_parser.load_hpo_ontology(hpo_dir / "hp.obo")
    STATE["mapping"], _ = gpm.load_gene_phenotype_mapping(hpo_dir / "phenotype_to_genes.txt")
    STATE["anc"] = ps.build_ancestors(ps.load_term_parents(hpo_dir / "hp.obo"))
    STATE["ic"] = ps.compute_information_content(STATE["mapping"])
    genes = list(STATE["mapping"])
    STATE["genes"] = genes
    STATE["size"] = pd.Series({g: len(STATE["mapping"][g]) for g in genes})


def one_case(args):
    case_id, doc = args
    table, genes = read_case(doc)
    terms, rep = hpo_parser.prepare_patient_terms(table, STATE["onto"])
    genes = {g for g in genes if g in STATE["mapping"]}
    if not terms or len(genes) != 1:
        return {"case": case_id, "used": False, "n_terms": len(terms), "n_genes": len(genes)}
    gene = next(iter(genes))
    sc = ps.score_all_genes(terms, STATE["mapping"], STATE["anc"], STATE["ic"])
    out = {"case": case_id, "used": True, "gene": gene, "n_terms": len(terms),
           "gene_size": int(STATE["size"][gene])}
    size = STATE["size"].reindex(sc.index)
    for name, col in (("jaccard", "jaccard"), ("simgic", "hpo_simgic"), ("resnik", "hpo_resnik")):
        v = sc[col]
        # average rank for ties, 1 = best score
        rank = float(v.rank(ascending=False, method="average")[gene])
        out[f"rank_{name}"] = rank
        out[f"rho_size_{name}"] = float(v.rank().corr(size.rank()))  # Spearman = Pearson on ranks
        out[f"top50_median_size_{name}"] = float(size[v.nlargest(50).index].median())
    # Extra variant: Jaccard after expanding the PATIENT terms to all their more general terms too
    # (the main score does not expand the patient; the gene sets already include them)
    expanded = set()
    for t in terms:
        expanded |= STATE["anc"].get(t, {t})
    jx = pd.Series({g: ps.jaccard(expanded, gs) for g, gs in STATE["mapping"].items()}, dtype="float64")
    out["rank_jaccard_expanded"] = float(jx.rank(ascending=False, method="average")[gene])
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--zip", required=True)
    ap.add_argument("--hpo-dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--n", type=int, default=600)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--workers", type=int, default=2)
    # --offset/--limit let a long run be split into slices (file per_case_<offset>.csv)
    ap.add_argument("--offset", type=int, default=0)
    ap.add_argument("--limit", type=int, default=0)
    a = ap.parse_args()

    with zipfile.ZipFile(a.zip) as z:
        names = sorted(n for n in z.namelist() if n.endswith(".json"))
        rng = random.Random(a.seed)
        pick = names if a.n <= 0 or a.n >= len(names) else rng.sample(names, a.n)
        if a.limit > 0:
            pick = pick[a.offset:a.offset + a.limit]
        jobs = [(n, json.loads(z.read(n))) for n in pick]
    print(f"cases in release: {len(names)}, scored sample: {len(jobs)}", flush=True)

    t0 = time.time()
    rows = []
    with Pool(a.workers, initializer=init_worker, initargs=(a.hpo_dir,)) as pool:
        for i, r in enumerate(pool.imap_unordered(one_case, jobs, chunksize=2), 1):
            rows.append(r)
            if i % 25 == 0:
                print(f"{i}/{len(jobs)} done, {time.time() - t0:.0f}s", flush=True)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    # the cases finish in a random order (parallel workers), so sort them by case name:
    # the same input then always gives the same file and the same bootstrap intervals
    df = pd.DataFrame(rows).sort_values("case").reset_index(drop=True)
    fname = f"per_case_{a.offset}.csv" if a.limit > 0 else "per_case.csv"
    df.to_csv(out / fname, index=False)
    print("saved", out / fname, "used:", int(df["used"].sum()), "of", len(df))


if __name__ == "__main__":
    main()
