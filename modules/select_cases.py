"""Reproduces how the two test cases were chosen (Module 1).

Usage (run from the project root)
    python -m modules.select_cases store data/raw/all_phenopackets.zip
    python -m modules.select_cases ega   data/raw/ega         # EGA access only

Notes
-----
- store: counts reported causal variants per Phenopacket Store case and lists
  the cases with 2 or more variants.
- ega: for every case phenopacket found, lists the genes it names, how many
  variants it lists and its resolution status. The answer key for the EGA case
  does NOT come from the phenopacket but from the dataset documentation,
  see docs/case_selection.md.
- Index cases (IC) and parents (F/M) are all listed.
- Only counts, file names and gene symbols are printed. No patient rows.
- Run it with "python -m modules.select_cases" (not "python modules/select_cases.py")
  so that it can import the shared helpers from modules/phenotype_parser.py.
"""
import json
import sys
import zipfile
from pathlib import Path

from modules.phenotype_parser import get_resolution_status, unwrap_phenopacket


def reported_genes(doc):
    # Gene symbol of every reported causal variant in one phenopacket
    genes = []
    for interp in doc.get("interpretations", []):
        for item in interp.get("diagnosis", {}).get("genomicInterpretations", []):
            vd = item.get("variantInterpretation", {}).get("variationDescriptor", {})
            genes.append(vd.get("geneContext", {}).get("symbol"))
    return genes


def check_store(zip_path):
    counts = {}
    multi = []
    with zipfile.ZipFile(zip_path) as archive:
        for name in archive.namelist():
            if not name.endswith(".json"):
                continue
            genes = reported_genes(json.loads(archive.read(name)))
            counts[len(genes)] = counts.get(len(genes), 0) + 1
            if len(genes) >= 2:
                multi.append((Path(name).name, sorted(set(map(str, genes))), len(genes)))
    print("Reported variants per case (n_variants: n_cases):", dict(sorted(counts.items())))
    print("Cases with 2 or more variants:", len(multi))
    for file_name, genes, n in multi:
        print("  ", file_name, "| genes:", genes, "| variants:", n)


def check_ega(folder):
    files = sorted(Path(folder).expanduser().rglob("*_phenopacket.json"))
    if not files:
        print("No *_phenopacket.json files found in", folder)
        return
    for path in files:
        doc = json.loads(path.read_text(encoding="utf-8"))
        inner = unwrap_phenopacket(doc)
        genes = sorted({g["symbol"] for g in inner.get("genes", []) if g.get("symbol")})
        n_variants = len(inner.get("variants", []))
        status = get_resolution_status(doc)
        print(path.name, "-> genes:", genes if genes else "none listed",
              "| variants listed:", n_variants, "| status:", status)


if __name__ == "__main__":
    if len(sys.argv) != 3 or sys.argv[1] not in ("store", "ega"):
        print(__doc__)
        sys.exit(1)
    if sys.argv[1] == "store":
        check_store(sys.argv[2])
    else:
        check_ega(sys.argv[2])
