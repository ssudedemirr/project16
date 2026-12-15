"""Task 3, step 1: build the gene -> HPO terms mapping.

It reads HPO's `phenotype_to_genes.txt` and returns a dictionary:

    {"CRELD1": frozenset({"HP:0001631", "HP:0001680", ...}), ...}

The input file (public, see README for the download):
- Tab-separated, 5 columns: hpo_id, hpo_name, ncbi_gene_id, gene_symbol,
  disease_id. We only need hpo_id and gene_symbol.
- One row = one (gene, term, disease) link. The same gene/term pair appears
  once per disease, so we collapse them with a set.
- HPO already adds the more general terms to each gene (for example, a gene
  linked to "Proximal lower limb muscle weakness" is also listed under
  "Limb muscle weakness" and "Muscle weakness").
- Only genes with a known disease are in the file, so a gene that is missing
  is "unknown", not "has no phenotypes" (see phenotype_analysis.py).

Status values returned by get_gene_terms():
- "ok"              the gene was found and has HPO terms
- "no_gene"         the variant has no gene symbol (e.g. intergenic variant)
- "gene_not_in_hpo" the gene symbol is not in the HPO file
"""

import hashlib
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

# The only two columns we need from the file (the others are ignored).
REQUIRED_COLUMNS = ["hpo_id", "gene_symbol"]

# A valid HPO identifier looks like HP:0001562 (the letters HP, a colon, 7 digits).
HPO_ID_PATTERN = r"^HP:\d{7}$"


def normalize_gene_symbol(symbol):
    """Return the gene symbol without spaces and in upper case, so "creld1 " matches "CRELD1".

    Returns None if there is nothing usable (None, NaN, empty text).
    """
    if symbol is None or pd.isna(symbol):
        return None
    cleaned = str(symbol).strip().upper()
    return cleaned if cleaned else None


def load_gene_phenotype_mapping(path):
    """Read phenotype_to_genes.txt and return (mapping, report).

    mapping: gene symbol (upper case) -> frozenset of HPO ids.
    report: counts of what was read and dropped (for logs and README).
    Raises FileNotFoundError if the file is missing, ValueError if a column
    is missing or nothing is left.
    """
    path = Path(path)

    # 1) The file must exist. Stop early with a message that names the file.
    if not path.exists():
        raise FileNotFoundError(
            f"HPO file not found: {path}. Download phenotype_to_genes.txt "
            "from the HPO GitHub release and put it in data/raw/.")

    # 2) Read only the header first, so a wrong file gives a clear error
    #    (for example someone passes genes_to_phenotype.txt by mistake).
    header = pd.read_csv(path, sep="\t", nrows=0).columns
    missing = []                          # required columns we cannot find
    for column in REQUIRED_COLUMNS:       # check every required column
        if column not in header:          # is it missing in the file?
            missing.append(column)        # yes -> write it down for the error message
    if missing:
        raise ValueError(
            f"{path.name} has no column(s) {missing}. "
            f"Columns found: {list(header)}")

    # 3) Read the two columns we need. sep="\t" because the file is
    #    tab-separated (not comma-separated). dtype=str keeps IDs as text.
    table = pd.read_csv(path, sep="\t", usecols=REQUIRED_COLUMNS, dtype=str)
    rows_read = len(table)

    # 4) Drop rows where the term or the gene is empty (cannot be used).
    table = table.dropna(subset=REQUIRED_COLUMNS)
    rows_after_missing = len(table)

    # 5) Standardise gene symbols and drop symbols that became empty.
    table["gene_symbol"] = table["gene_symbol"].map(normalize_gene_symbol)
    table = table.dropna(subset=["gene_symbol"])

    # 6) Keep only well-formed HPO ids (HP:0000000). Count what we drop,
    #    so a bad file is visible and not silently "cleaned".
    is_valid = table["hpo_id"].str.match(HPO_ID_PATTERN)
    n_invalid = int((~is_valid).sum())
    table = table[is_valid]

    if table.empty:
        raise ValueError(f"No usable gene/HPO rows left in {path.name}.")

    # 7) Group by gene. frozenset = a set that cannot be changed by accident,
    #    and duplicates (same term from several diseases) disappear here.
    mapping = {gene: frozenset(terms)
               for gene, terms in table.groupby("gene_symbol")["hpo_id"]}

    report = {
        "rows_read": rows_read,
        "rows_dropped_missing": rows_read - rows_after_missing,
        "rows_dropped_invalid_hpo": n_invalid,
        "n_genes": len(mapping),
        "n_terms": int(table["hpo_id"].nunique()),
    }
    return mapping, report


def load_gene_disease_mapping(path):
    """Read genes_to_disease.txt (optional HPO file) into gene -> disease ids.

    The file has one row per gene-disease link, for example
    "NCBIGene:64170  CARD9  MENDELIAN  OMIM:212050". We only need the gene symbol
    and the disease id (OMIM:... or ORPHA:...). This is extra information for
    the reader. It is NOT used in any score.

    Returns a dictionary: gene symbol (upper case) -> sorted list of disease ids.
    A gene that is not in the file is simply not in the dictionary (unknown, not "no disease").
    """
    table = pd.read_csv(path, sep="\t", dtype=str)
    mapping = {}                                   # gene -> list of disease ids
    for gene, disease in zip(table["gene_symbol"], table["disease_id"]):
        gene = normalize_gene_symbol(gene)         # same cleaning as for the other file
        if gene is None or pd.isna(disease):       # skip rows without gene or disease
            continue
        if gene not in mapping:
            mapping[gene] = []
        if disease not in mapping[gene]:           # every disease only once
            mapping[gene].append(disease)
    for gene in mapping:
        mapping[gene].sort()                       # fixed order, so the output is reproducible
    return mapping


def load_disease_names(path):
    """Read phenotype.hpoa (optional HPO file) into disease id -> disease name.

    The file starts with a few lines beginning with "#" (version etc.), then a
    header line. We only need the columns database_id and disease_name.
    """
    names = {}
    with open(path, encoding="utf-8") as handle:
        header = None
        for line in handle:
            if line.startswith("#"):              # skip the description lines at the top
                continue
            fields = line.rstrip("\n").split("\t")
            if header is None:                    # first line without "#" is the header
                header = fields
                id_col = header.index("database_id")
                name_col = header.index("disease_name")
                continue
            disease_id = fields[id_col]
            if disease_id not in names:           # the same disease appears once per HPO term
                names[disease_id] = fields[name_col]
    return names


def get_gene_terms(mapping, gene_symbol):
    """Return (terms, status). terms is None when the gene is unknown (it must stay NA)."""
    gene = normalize_gene_symbol(gene_symbol)
    if gene is None:
        return None, "no_gene"
    terms = mapping.get(gene)
    if terms is None:
        return None, "gene_not_in_hpo"
    return terms, "ok"


def hpo_file_provenance(path):
    """Describe the HPO file for data_inventory.md and the README.

    The Work Breakdown asks us to record the version of the HPO file we use.
    The file itself has no version line, so we record its name, size,
    modification date and a SHA-256 fingerprint. If someone downloads another
    release later, the fingerprint will differ.
    """
    path = Path(path)
    sha256 = hashlib.sha256()
    with open(path, "rb") as handle:
        # Read in 1 MB pieces so a big file does not fill the memory.
        while True:                           # repeat until we break out
            chunk = handle.read(1024 * 1024)  # read the next 1 MB piece
            if not chunk:                     # empty piece = end of file
                break
            sha256.update(chunk)              # add this piece to the fingerprint
    modified = datetime.fromtimestamp(path.stat().st_mtime, tz=timezone.utc)
    return {
        "file_name": path.name,
        "size_mb": round(path.stat().st_size / 1024 / 1024, 1),
        "modified_utc": modified.strftime("%Y-%m-%d %H:%M"),
        "sha256": sha256.hexdigest(),
    }
