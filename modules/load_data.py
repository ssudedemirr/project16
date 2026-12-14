# modules/load_data.py
from pathlib import Path
import pandas as pd

PROJECT_DIR = Path(__file__).resolve().parent.parent
DTYPES = {"chromosome": str, "sample_id": str}


DEFAULT_HINT = ("Run 'python main.py' first "
                "(for 'ega' you also need the EGA files and the Ensembl lookup in Step 7).")


def _read_csv(path, hint=DEFAULT_HINT, **kwargs):
    """Read a CSV made by main.py, with a clear error if it is missing."""
    if not path.exists():
        raise FileNotFoundError(str(path) + " not found. " + hint)
    return pd.read_csv(path, **kwargs)


def load_data(dataset="test"):
    """Read the CSV files made by main.py. dataset = 'test' or 'ega'.

    Returns a dict:
      candidates        candidate_variants.csv: the variants that passed the variant
                        filtering, with the VEP, gnomAD and ClinVar columns
                        (test: GRCh38; ega: GRCh37). Read it, do not call the
                        APIs again. gnomad_af NA means "not in gnomAD", not 0.
      phenotypes        HPO terms that are present (excluded == False)
      known_genes       genes of the answer key
      answer_key        reported_variants.csv (variant-level, for both datasets)
      phenopacket_genes EGA only: gene symbols listed in the Phenopacket.
                        They can differ from the answer key; None for the test data.
    """
    folder = PROJECT_DIR / "data" / "processed"
    if dataset not in ("test", "ega"):
        raise ValueError("dataset must be 'test' or 'ega'")
    base = folder / "ega" if dataset == "ega" else folder

    phenotypes = _read_csv(base / "patient_phenotypes.csv")
    # use only present HPO terms (an empty, header-only file is fine)
    phenotypes = phenotypes[~phenotypes["excluded"].astype(bool)]

    answer_key = _read_csv(base / "reported_variants.csv", dtype=DTYPES)
    known_genes = sorted(answer_key["gene"].dropna().unique())

    if dataset == "ega":
        hint = ("Run 'python main.py' with FILTER_EGA = True "
                "(needs the EGA files and takes hours).")
        # Phenopacket gene list can differ from the dataset documentation (answer key)
        phenopacket_genes = _read_csv(base / "known_genes.csv")["gene_symbol"].tolist()
    else:
        hint = "Run 'python main.py' first (RUN_FILTER = True)."
        phenopacket_genes = None
    candidates = _read_csv(base / "candidate_variants.csv", hint=hint, dtype=DTYPES)

    return {"candidates": candidates, "phenotypes": phenotypes,
            "known_genes": known_genes, "answer_key": answer_key,
            "phenopacket_genes": phenopacket_genes}
