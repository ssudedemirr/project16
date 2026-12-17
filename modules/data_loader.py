"""Project setup, test data, EGA data and output checks (Module 1).

Prepares the files that the annotation, scoring and ranking modules read.

Notes
-----
Two data sources, same column names, different builds:
- Test data (Phenopacket Store, GRCh38) -> data/processed/
- EGA data (Three ndex cases, GRCh37)   -> data/processed/ega/

Test data
- One patient JSON is read from the Phenopacket Store release zip (downloaded
  only if missing; the date and SHA-256 are printed for the report).
- test_causal_only.vcf holds only the causal variants -> parser test.
- test_with_controls.vcf adds N_CONTROLS control variants taken from other
  patients, always in different genes, with a fixed random seed -> first
  ranking test. Controls are disease-reported variants, not common population
  variants, so allele-frequency filtering cannot be tested with them and a few
  controls make ranking easy.

EGA data (controlled access)
- Files are found by name: <case>_<role>.<chrom>.g.vcf.gz and
  <case>_<role>_phenopacket.json, searched recursively under EGA_DIR
  (default data/raw/ega in the project folder, override with the EGA_DIR
  environment variable).
- Case, role, answer key and gene-region fallback are NOT stored in the code.
  They are read from a local JSON file (default data/raw/ega/ega_config.json,
  override with the EGA_CONFIG environment variable). This file is never
  committed; ega_config_example.json shows the format.
- If the files or the config are missing, the EGA steps are skipped (normal for
  teammates without access).
- Only counts, file names, gene symbols (Phenopacket genes, answer-key gene, gene region)
  and the genotype of the answer-key variant are printed. Patient rows are never
  printed unless SHOW_ROWS = True.
- VCF sample IDs, file names and phenopacket IDs use different naming, so
  files are paired by (case number, role).
- The phenopacket gene list can disagree with the dataset documentation. The
  answer key ("truth" in the config file) is therefore entered by hand from the
  documentation, on purpose: it must not be derived from the data being tested.
- Gene coordinates come from the Ensembl REST endpoint that matches the build
  (GRCh38 -> https://rest.ensembl.org, GRCh37 -> https://grch37.rest.ensembl.org).
  A fallback from the config file is used only if Ensembl is unreachable and
  must be verified.

Data policy
- data/raw/ega/ and data/processed/ega/ stay out of GitHub (see .gitignore rules).
- Cite the EGA dataset accession in the report and state that the data are
  controlled-access and not redistributed.
"""

import datetime
import hashlib
import json
import os
import random
import re
import zipfile
from pathlib import Path
from urllib.request import Request, urlopen, urlretrieve

import pandas as pd

from modules.phenotype_parser import (
    get_known_genes,
    get_reported_variants,
    get_resolution_status,
    make_diseases_table,
    make_known_genes_table,
    make_phenotype_table,
    unwrap_phenopacket,
)
from modules.vcf_parser import (
    build_variant_table,
    make_qc_summary,
    normalize_chrom,
    chrom_sort_key,
    write_vcf,
)

# ---------------------------------------------------------------------------
# Settings
# ---------------------------------------------------------------------------
PROJECT_DIR = Path(__file__).resolve().parents[1]

# NOTE: "latest" can change over time; for exact reproducibility use a fixed release tag and cite it in the report.
PHENOPACKET_URL = ("https://github.com/monarch-initiative/phenopacket-store/"
                   "releases/latest/download/all_phenopackets.zip")
TEST_JSON_NAME = "PMID_37947183_Family_F4_individual_P5.json"
N_CONTROLS = 5   # Number of control variants (0 = do not create the controls file)
SEED = 1         # Fixed random seed for reproducible control selection

GITIGNORE_RULES = [
    "data/raw/ega/",
    "data/processed/ega/",
    "data/processed/ega_runs/",
    "data/raw/ega/configs/",
    "data/raw/all_phenopackets.zip",
    "*.vcf",
    "*.vcf.gz",
    "*.g.vcf.gz",
    "*_phenopacket.json",
    "ega_credentials.json",
    "ega_config.json",
    "__pycache__/",
    "*.pyc",
    ".DS_Store",
    "results/ega/"
]

# EGA settings
EGA_DIR = Path(os.environ.get("EGA_DIR", PROJECT_DIR / "data" / "raw" / "ega"))
EGA_CONFIG_FILE = Path(os.environ.get("EGA_CONFIG", EGA_DIR / "ega_config.json"))
EGA_DATASET_ID = "EGAD00001008392"
SHOW_ROWS = False                    # Patient rows are never printed unless this is True

# The EGA case, the answer key and the gene-region fallback live in the local
# config file (EGA_CONFIG_FILE), not in the code. Format: ega_config_example.json
EGA_CONFIG_KEYS = ("case", "role", "truth")
EGA_TRUTH_KEYS = ("gene", "chromosome", "position", "reference_allele",
                  "alternate_allele", "genome_assembly", "genotype")

KEY_COLUMNS = ["chromosome", "position", "reference_allele", "alternate_allele"]
ROLE_ALIASES = {"C": "IC", "IC": "IC", "F": "F", "M": "M"}


# ---------------------------------------------------------------------------
# Step 1 - Folders and .gitignore
# ---------------------------------------------------------------------------
def get_paths(project_dir=PROJECT_DIR):
    project_dir = Path(project_dir)
    raw_dir = project_dir / "data" / "raw"
    processed_dir = project_dir / "data" / "processed"
    return {
        "project_dir": project_dir,
        "raw_dir": raw_dir,
        "processed_dir": processed_dir,
        "ega_raw_dir": raw_dir / "ega",
        "ega_out_dir": processed_dir / "ega",
        "gitignore": project_dir / ".gitignore",
    }


def setup_project(paths):
    # Create the folders and add the .gitignore rules without duplicates
    project_dir = paths["project_dir"]
    folders = [
        paths["raw_dir"], paths["ega_raw_dir"], paths["processed_dir"], paths["ega_out_dir"],
        project_dir / "modules", project_dir / "tests", project_dir / "results",
    ]
    for folder in folders:
        folder.mkdir(parents=True, exist_ok=True)

    gitignore_path = paths["gitignore"]
    if gitignore_path.exists():
        old_rules = gitignore_path.read_text(encoding="utf-8").splitlines()
    else:
        old_rules = []
    for rule in GITIGNORE_RULES:
        if rule not in old_rules:
            old_rules.append(rule)
    gitignore_path.write_text("\n".join(old_rules) + "\n", encoding="utf-8")

    print("Project folder:", project_dir.resolve())
    print(".gitignore rules:", len(old_rules))


# ---------------------------------------------------------------------------
# Step 2 - Phenopacket Store
# ---------------------------------------------------------------------------
def download_phenopacket_store(raw_dir, url=PHENOPACKET_URL):
    zip_path = Path(raw_dir) / "all_phenopackets.zip"
    if not zip_path.exists():
        print("Downloading Phenopacket Store ...")
        urlretrieve(url, zip_path)
    else:
        print("Zip file already exists.")
    return zip_path


def log_zip_info(zip_path):
    print("Downloaded on :", datetime.datetime.fromtimestamp(zip_path.stat().st_mtime))
    print("SHA-256       :", hashlib.sha256(zip_path.read_bytes()).hexdigest())


def extract_phenopacket(zip_path, raw_dir, json_name=TEST_JSON_NAME):
    json_path = Path(raw_dir) / json_name
    if not json_path.exists():
        with zipfile.ZipFile(zip_path) as archive:
            for name in archive.namelist():
                if name.endswith("/" + json_name):
                    json_path.write_bytes(archive.read(name))
                    break
    return json_path


def load_packet(zip_path, raw_dir, json_name=TEST_JSON_NAME):
    json_path = extract_phenopacket(zip_path, raw_dir, json_name)
    with open(json_path, "r", encoding="utf-8") as f:
        packet = json.load(f)
    print("Phenopacket ID :", packet["id"])
    print("Subject ID     :", packet["subject"]["id"])
    print("Top-level keys :", list(packet.keys()))
    return packet


# ---------------------------------------------------------------------------
# Steps 3-5 - Test data: HPO, causal variants, test VCFs, parsing
# ---------------------------------------------------------------------------
def count_found(answer_key, table):
    # Count how many answer-key variants are found in the parsed table
    key = answer_key.copy()
    key["position"] = key["position"].astype(int)
    merged = key.merge(table, on=KEY_COLUMNS)
    return len(merged)


def label_causal(table, reported_variants):
    # Mark the causal variants with is_causal = True
    table = table.copy()
    table["is_causal"] = False
    for _, c in reported_variants.iterrows():
        same = ((table["chromosome"] == c["chromosome"])
                & (table["position"] == int(c["position"]))
                & (table["reference_allele"] == c["reference_allele"])
                & (table["alternate_allele"] == c["alternate_allele"]))
        table.loc[same, "is_causal"] = True
    return table


def select_control_variants(zip_path, json_name, causal_genes, n_controls, seed=SEED):
    # Pick control variants: the first GRCh38 variant of other patients, always outside the causal genes
    control_rows = []
    with zipfile.ZipFile(zip_path) as archive:
        names = []
        for name in archive.namelist():
            if name.endswith(".json") and not name.endswith("/" + json_name):
                names.append(name)
        random.Random(seed).shuffle(names)

        used_positions = set()
        for name in names:
            if len(control_rows) >= n_controls:
                break
            other = json.loads(archive.read(name))
            variants = get_reported_variants(other)
            for _, v in variants.iterrows():
                complete = all([v["chromosome"], v["position"], v["reference_allele"], v["alternate_allele"]])
                if not complete or v["genome_assembly"] != "GRCh38":
                    continue
                if v["gene"] in causal_genes:
                    continue
                key = (v["chromosome"], v["position"], v["reference_allele"], v["alternate_allele"])
                if key in used_positions:
                    continue
                used_positions.add(key)
                row = v.to_dict()
                row["case_id"] = "CONTROL"
                control_rows.append(row)
                break  # At most one control per donor record
    return pd.DataFrame(control_rows)


def prepare_test_data(paths, n_controls=N_CONTROLS, seed=SEED, json_name=TEST_JSON_NAME):
    # Steps 2-5: download, HPO/variant extraction, test VCFs, parsing, QC and parser test
    raw_dir, processed_dir = paths["raw_dir"], paths["processed_dir"]

    zip_path = download_phenopacket_store(raw_dir)
    packet = load_packet(zip_path, raw_dir, json_name)
    log_zip_info(zip_path)

    # HPO table
    patient_phenotypes = make_phenotype_table(packet)
    patient_phenotypes.to_csv(processed_dir / "patient_phenotypes.csv", index=False)
    print("HPO terms total   :", len(patient_phenotypes))
    print("Present (used)    :", int((~patient_phenotypes["excluded"]).sum()))
    print("Excluded (not used):", int(patient_phenotypes["excluded"].sum()))

    # Causal variants (answer key)
    reported_variants = get_reported_variants(packet)
    reported_variants.to_csv(processed_dir / "reported_variants.csv", index=False)
    print("\nCausal variants:", len(reported_variants))

    # VCF 1: causal variants only
    sample_name = packet["subject"]["id"].replace(" ", "_")
    causal_vcf = raw_dir / "test_causal_only.vcf"
    write_vcf(causal_vcf, reported_variants, sample_name)
    print("Written:", causal_vcf.name, "->", len(reported_variants), "variants")

    # VCF 2: causal + control variants
    controls_vcf = raw_dir / "test_with_controls.vcf"
    if n_controls > 0:
        causal_genes = set(reported_variants["gene"].dropna())
        controls = select_control_variants(zip_path, json_name, causal_genes, n_controls, seed)
        both = pd.concat([reported_variants, controls], ignore_index=True)
        write_vcf(controls_vcf, both, sample_name)
        controls.to_csv(raw_dir / "test_controls_list.csv", index=False)
        print("Written:", controls_vcf.name, "->", len(both), "variants",
              "(", len(reported_variants), "causal +", len(controls), "controls )")
        print("Control genes:", sorted(controls["gene"].dropna().unique()))
    else:
        print("N_CONTROLS = 0 -> controls file not created.")

    # Parsing + QC (causal-only VCF)
    clean_variants, bad_lines, stats = build_variant_table(causal_vcf)
    qc_summary = make_qc_summary(clean_variants, len(bad_lines), stats)
    clean_variants.to_csv(processed_dir / "clean_variants.csv", index=False)
    qc_summary.to_csv(processed_dir / "variant_qc_summary.csv", index=False)
    print("Genome build:", stats["build"], "| faulty lines:", len(bad_lines))

    # Parser test
    found = count_found(reported_variants, clean_variants)
    print("PARSER TEST (causal-only VCF): causal variants found =", found, "of", len(reported_variants))

    # Ranking-test file
    with_controls = None
    if n_controls > 0:
        with_controls, _, _ = build_variant_table(controls_vcf)
        with_controls = label_causal(with_controls, reported_variants)
        with_controls.to_csv(processed_dir / "clean_variants_with_controls.csv", index=False)
        print("RANKING-TEST FILE:", len(with_controls), "variants |",
              int(with_controls["is_causal"].sum()), "causal |",
              int((~with_controls["is_causal"]).sum()), "controls")
        print("Saved: clean_variants_with_controls.csv  (use reported_variants.csv as the answer key)")

    return {
        "packet": packet,
        "patient_phenotypes": patient_phenotypes,
        "reported_variants": reported_variants,
        "clean_variants": clean_variants,
        "with_controls": with_controls,
        "found": found,
    }


# ---------------------------------------------------------------------------
# Step 6 - EGA files
# ---------------------------------------------------------------------------
def load_ega_config(path=None):
    # Read the local EGA config (case, role, answer key, fallback regions); None if missing
    path = Path(path) if path is not None else EGA_CONFIG_FILE
    if not path.exists():
        return None
    config = json.loads(path.read_text(encoding="utf-8"))
    missing = [k for k in EGA_CONFIG_KEYS if k not in config]
    missing += ["truth." + k for k in EGA_TRUTH_KEYS if k not in config.get("truth", {})]
    if missing:
        raise ValueError(str(path) + " is missing: " + ", ".join(missing))
    return config


def find_ega_vcfs(folder, case, role):
    # Find <case>_<role>.<chrom>.g.vcf.gz files and sort them by chromosome
    pattern = re.compile(r"^" + case + "_" + role + r"\.(\d+|X|Y|MT?)\.g\.vcf\.gz$", re.IGNORECASE)
    found = {}
    if Path(folder).exists():
        for path in Path(folder).rglob("*.g.vcf.gz"):
            m = pattern.match(path.name)
            if m:
                found[normalize_chrom(m.group(1).upper())] = path
    keys = sorted(found.keys(), key=chrom_sort_key)
    return {k: found[k] for k in keys}


def find_ega_phenopacket(folder, case, role):
    wanted = (case + "_" + role + "_phenopacket.json").lower()
    if Path(folder).exists():
        for path in Path(folder).rglob("*.json"):
            if path.name.lower() == wanted:
                return path
    return None


def parse_case_role(text):
    # 'CaseNC' -> (N, 'IC'); 'caseN_F_phenopacket.json' -> (N, 'F')
    m = re.search(r"case[\s_-]*(\d+)[\s_.-]*(IC|C|F|M)(?![A-Za-z])", str(text), flags=re.IGNORECASE)
    if m:
        return (int(m.group(1)), ROLE_ALIASES[m.group(2).upper()])
    return None


def ega_sample_match(vcf_samples, phenopacket_filename):
    # Every VCF sample must match the (case number, role) from the phenopacket file name
    wanted = parse_case_role(phenopacket_filename)
    if wanted is None:
        return False, "NOT matched: no case number/role in the Phenopacket file name"
    for sample in vcf_samples:
        if parse_case_role(sample) != wanted:
            return False, "NOT matched: VCF sample " + str(sample) + " does not fit " + str(wanted)
    return True, "OK by case number and role (confirm once with the data provider)"


def process_ega(paths, ega_dir=EGA_DIR, show_rows=SHOW_ROWS, config=None):
    # Process the EGA gVCF + phenopacket files; returns None if config or files are missing
    ega_out_dir = paths["ega_out_dir"]

    if config is None:
        config = load_ega_config()
    if config is None:
        print("EGA config not found:", EGA_CONFIG_FILE)
        print("-> Steps 6 and 7 will be skipped (format: ega_config_example.json).")
        return None
    case, role = config["case"], config["role"]
    case_id = case + "_" + role
    truth = config["truth"]
    chromosomes = config.get("chromosomes", [truth["chromosome"]])   # null = all found

    ega_vcfs = find_ega_vcfs(ega_dir, case, role)
    if chromosomes is not None:
        wanted = [normalize_chrom(c) for c in chromosomes]
        ega_vcfs = {c: p for c, p in ega_vcfs.items() if c in wanted}
    ega_json = find_ega_phenopacket(ega_dir, case, role)

    ega_ready = len(ega_vcfs) > 0 and ega_json is not None
    print("EGA folder       :", ega_dir)
    print("gVCF files found :", len(ega_vcfs))
    print("Phenopacket found:", ega_json is not None)
    if not ega_ready:
        print("-> EGA files not found. Steps 6 and 7 will be skipped.")
        return None

    # Phenopacket: HPO terms, diseases, genes
    doc = json.loads(ega_json.read_text(encoding="utf-8"))
    inner = unwrap_phenopacket(doc)

    ega_pheno = make_phenotype_table(doc, case_id=case_id)
    ega_pheno.to_csv(ega_out_dir / "patient_phenotypes.csv", index=False)
    make_diseases_table(doc, case_id).to_csv(ega_out_dir / "patient_diseases.csv", index=False)
    ega_genes = get_known_genes(doc)
    make_known_genes_table(doc, case_id).to_csv(ega_out_dir / "known_genes.csv", index=False)
    status = get_resolution_status(doc)

    # gVCF files: one per chromosome
    tables = []
    total_bad = 0
    builds = set()
    ega_stats = {"ref_blocks_skipped": 0, "hom_ref_dropped": 0}
    for chrom, path in ega_vcfs.items():
        table, bad, s = build_variant_table(path)
        tables.append(table)
        total_bad += len(bad)
        builds.add(s["build"])
        ega_stats["ref_blocks_skipped"] += s["ref_blocks_skipped"]
        ega_stats["hom_ref_dropped"] += s["hom_ref_dropped"]
        print("  chr" + chrom, ":", len(table), "variants |", s["ref_blocks_skipped"], "reference blocks skipped")

    ega_variants = pd.concat(tables, ignore_index=True)

    if len(builds) == 1:
        ega_stats["build"] = list(builds)[0]
    else:
        ega_stats["build"] = "unknown"
        print("WARNING: files report different builds:", builds, "- check by hand!")

    ega_qc = make_qc_summary(ega_variants, total_bad, ega_stats)
    ega_qc.to_csv(ega_out_dir / "variant_qc_summary.csv", index=False)
    ega_variants.to_csv(ega_out_dir / "clean_variants.csv", index=False)   # full EGA table (never commit)

    sample_ok, sample_msg = ega_sample_match(sorted(ega_variants["sample_id"].unique()), ega_json.name)

    present = ega_pheno[~ega_pheno["excluded"]]
    n_pass = int(ega_variants["filter_pass"].sum())
    n_missing = int(ega_variants["filter_missing"].sum())
    n_other = len(ega_variants) - n_pass - n_missing
    print("\nGenome build        :", ega_stats["build"])
    print("Variants in table   :", len(ega_variants), "| PASS:", n_pass,
          "| FILTER missing (.):", n_missing, "| other FILTER:", n_other)
    print("HPO terms           : total", len(ega_pheno), "| present", len(present),
          "| negated", len(ega_pheno) - len(present))
    print("Resolution status   :", status, "| phenopacket gene(s):", ega_genes)
    print("Variants in packet  :", len(inner.get("variants", [])),
          "(0 = phenopacket lists no variants; answer key = dataset documentation)")
    print("Sample match        :", sample_msg)
    if not sample_ok:
        print("WARNING:", sample_msg)
    if truth["gene"] not in ega_genes:
        print("NOTE: Phenopacket gene(s)", ega_genes, "differ from the answer key gene", truth["gene"])
    print("Saved to            :", ega_out_dir.resolve())
    if show_rows:
        print(ega_variants.head())

    return {"variants": ega_variants, "stats": ega_stats, "genes": ega_genes,
            "config": config, "case_id": case_id}


# ---------------------------------------------------------------------------
# Step 7 - Answer-key check
# ---------------------------------------------------------------------------
def lookup_gene_region(symbol, build, fallback=None):
    # Gene coordinates from the build-matched Ensembl REST endpoint; fallback (from the config) on error
    if build == "GRCh37":
        host = "grch37.rest.ensembl.org"
    else:
        host = "rest.ensembl.org"
    url = "https://" + host + "/lookup/symbol/homo_sapiens/" + symbol
    try:
        request = Request(url, headers={"Accept": "application/json"})
        with urlopen(request, timeout=30) as response:
            info = json.load(response)
        region = {"chromosome": normalize_chrom(info["seq_region_name"]),
                  "start": int(info["start"]), "end": int(info["end"])}
        return region, "Ensembl"
    except Exception as error:
        print("Ensembl lookup failed for", symbol, "-", type(error).__name__)
        stored = (fallback or {}).get(build, {}).get(symbol)
        if stored:
            return stored, "stored fallback (verify!)"
        return None, "not available"


def check_ega_truth(ega, paths):
    # Gene region + answer-key (spiked-in variant) check
    if ega is None:
        print("Step 7 skipped: EGA files or config not found.")
        return
    ega_variants, ega_stats = ega["variants"], ega["stats"]
    config, case_id = ega["config"], ega["case_id"]
    ega_out_dir = paths["ega_out_dir"]

    in_gene = None
    gene = config["truth"]["gene"]
    region, source = lookup_gene_region(gene, ega_stats["build"],
                                        config.get("fallback_gene_regions"))
    if region is None:
        print(gene + ": position not available (Ensembl unreachable, no stored fallback)")
    elif region["chromosome"] not in set(ega_variants["chromosome"]):
        print(gene + ": chromosome " + region["chromosome"] + " not loaded (add it to \"chromosomes\" in the EGA config)")
    else:
        in_gene = ega_variants[(ega_variants["chromosome"] == region["chromosome"])
                               & (ega_variants["position"] >= region["start"])
                               & (ega_variants["position"] <= region["end"])]
        in_gene.to_csv(ega_out_dir / "known_gene_variants.csv", index=False)
        print(gene, "chr" + region["chromosome"] + ":" + str(region["start"]) + "-" + str(region["end"]),
              "[" + ega_stats["build"] + ", " + source + "] ->", len(in_gene), "variants",
              "(" + str(int(in_gene["filter_pass"].sum())) + " PASS)")

    # Parser test on real data
    t = {"case_id": case_id, **config["truth"]}
    site = ega_variants[(ega_variants["chromosome"] == t["chromosome"])
                        & (ega_variants["position"] == t["position"])
                        & (ega_variants["reference_allele"] == t["reference_allele"])]
    hit = site[site["alternate_allele"].apply(lambda a: t["alternate_allele"] in str(a).split(","))]
    print("\nPARSER TEST (EGA): spiked-in", t["gene"], "variant found =", len(hit), "of 1")
    print("Genotype in file :", list(hit["genotype"]), "| expected:", t["genotype"])

    pd.DataFrame([t]).to_csv(ega_out_dir / "reported_variants.csv", index=False)

    if in_gene is not None:
        print("\n" + gene + " FILTER summary:")
        print(in_gene["filter"].value_counts(dropna=False))
        print("PASS variants  :", int(in_gene["filter_pass"].sum()))
        print("Missing FILTER :", int(in_gene["filter_missing"].sum()))
        print("Other FILTER   :", int((~in_gene["filter_pass"] & ~in_gene["filter_missing"]).sum()))


# ---------------------------------------------------------------------------
# Step 8 - Output check
# ---------------------------------------------------------------------------
TEST_OUTPUT_FILES = ["patient_phenotypes.csv", "reported_variants.csv", "clean_variants.csv",
                     "variant_qc_summary.csv", "clean_variants_with_controls.csv"]
EGA_OUTPUT_FILES = ["patient_phenotypes.csv", "patient_diseases.csv", "known_genes.csv",
                    "variant_qc_summary.csv", "clean_variants.csv",
                    "known_gene_variants.csv", "reported_variants.csv"]


def check_outputs(paths):
    processed_dir, ega_out_dir = paths["processed_dir"], paths["ega_out_dir"]

    print("TEST outputs (data/processed/):")
    for name in TEST_OUTPUT_FILES:
        print("  ", name, "->", "OK" if (processed_dir / name).exists() else "missing")

    print("\nEGA outputs (data/processed/ega/, NOT for GitHub):")
    for name in EGA_OUTPUT_FILES:
        print("  ", name, "->", "OK" if (ega_out_dir / name).exists() else "missing")

    text = paths["gitignore"].read_text()
    print("\n.gitignore protects EGA folders:",
          "data/raw/ega/" in text and "data/processed/ega/" in text)
