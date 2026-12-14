"""VCF / gVCF reading, genome-build detection, QC tables and test-VCF writing (Module 1).

Reads plain or .gz VCF/gVCF files and returns one standard table that the
annotation, scoring and ranking modules can use.

Notes
-----
- One record per (variant, sample).
- Chromosomes are normalised: no "chr" prefix, "M" becomes "MT".
- gVCF handling: reference blocks (ALT is only <NON_REF> or <*>) are skipped and
  counted; symbolic alleles are removed from ALT (so "T,<NON_REF>" becomes "T").
- Genome build is read from ##reference / ##assembly (hg38, GRCh37, hs37d5, ...),
  then from the chr1 contig length; "unknown" if nothing is found. Annotation
  sources (Ensembl, gnomAD, ClinVar) must use the same build as the file.
- Rows with genotype 0/0 are dropped by default and counted.
- FILTER is never used to drop rows here. Failing values (e.g. LowQual) are kept
  with filter_pass = False. FILTER "." means "not filtered", not "failed"
  (filter_missing = True). The scoring module decides what to do.
- Malformed lines never crash the parser; they are returned in bad_lines as
  (line number, reason).
"""

import gzip
import re
from pathlib import Path

import pandas as pd

# Output schema for parsed variant records
VCF_COLUMNS = ["sample_id", "chromosome", "position", "variant_id",
               "reference_allele", "alternate_allele", "quality", "filter", "genotype"]
# Genotype strings treated as missing or homozygous reference
MISSING_GT = ["./.", ".", ".|.", ""]
HOM_REF_GT = ["0/0", "0|0"]


def normalize_chrom(chrom):
    # Strip any "chr" prefix and standardise the mitochondrial label to "MT"
    chrom = re.sub("^chr", "", str(chrom), flags=re.IGNORECASE)
    if chrom == "M":
        chrom = "MT"
    return chrom


def chrom_sort_key(chrom):
    # Numeric chromosomes first, then X, Y, MT
    if chrom.isdigit():
        return (0, int(chrom))
    if chrom == "X":
        return (1, 0)
    if chrom == "Y":
        return (1, 1)
    return (1, 2)


def clean_alt(alt):
    # Remove symbolic gVCF non-variant alleles such as <NON_REF> and <*>
    kept = []
    for a in alt.split(","):
        if a not in ("<NON_REF>", "<*>"):
            kept.append(a)
    return ",".join(kept)


def read_vcf(path):
    # Parse a plain or gzip-compressed VCF/gVCF: returns (variants, meta, bad_lines, ref_blocks)
    if str(path).endswith(".gz"):
        opener = gzip.open
    else:
        opener = open

    sample_ids = []
    meta = []
    variants = []
    bad_lines = []
    ref_blocks = 0
    header_found = False

    with opener(path, "rt") as file:
        line_no = 0
        for line in file:
            line_no += 1
            line = line.rstrip("\r\n")

            if line.startswith("##"):
                meta.append(line)
                continue
            if line.startswith("#CHROM"):
                sample_ids = line.lstrip("#").split("\t")[9:]
                header_found = True
                continue
            if line.strip() == "":
                continue

            fields = line.split("\t")
            if len(fields) < 8:
                bad_lines.append((line_no, "fewer than 8 columns"))
                continue
            if not fields[1].isdigit():
                bad_lines.append((line_no, "position is not a number"))
                continue

            # Skip gVCF reference blocks that have no real alternate allele
            alt = clean_alt(fields[4])
            if alt == "" or alt == ".":
                ref_blocks += 1
                continue

            format_keys = []
            sample_values = []
            if len(fields) > 9:
                format_keys = fields[8].split(":")
                sample_values = fields[9:]

            # Emit one record per sample
            for sample_id, value in zip(sample_ids, sample_values):
                data = dict(zip(format_keys, value.split(":")))
                variants.append({
                    "sample_id": sample_id,
                    "chromosome": fields[0],
                    "position": int(fields[1]),
                    "variant_id": fields[2],
                    "reference_allele": fields[3],
                    "alternate_allele": alt,
                    "quality": fields[5],
                    "filter": fields[6],
                    "genotype": data.get("GT", "."),
                })

    if not header_found:
        raise ValueError("No #CHROM line found - this does not look like a VCF file.")
    return variants, meta, bad_lines, ref_blocks


def detect_build(meta):
    # Infer GRCh38 vs GRCh37 from ##reference/##assembly lines or the chr1 contig length
    for line in meta:
        if line.startswith("##reference") or line.startswith("##assembly"):
            text = line.lower()
            if re.search("grch_?38|hg38|hs38|b38", text):
                return "GRCh38"
            if re.search("grch_?37|hg19|hg37|hs37|b37|human_g1k_v37", text):
                return "GRCh37"
    for line in meta:
        m = re.match(r"##contig=<ID=(?:chr)?1,.*length=(\d+)", line)
        if m:
            if m.group(1) == "248956422":
                return "GRCh38"
            if m.group(1) == "249250621":
                return "GRCh37"
    return "unknown"


def build_variant_table(path, drop_hom_ref=True):
    # Build the normalised variant table with helper flags, and return QC counters
    variants, meta, bad_lines, ref_blocks = read_vcf(path)
    table = pd.DataFrame(variants, columns=VCF_COLUMNS)
    build = detect_build(meta)

    table["chromosome"] = table["chromosome"].map(normalize_chrom)
    table["position"] = pd.to_numeric(table["position"], errors="coerce")
    table["quality"] = pd.to_numeric(table["quality"], errors="coerce")

    table["genome_build"] = build
    table["filter_pass"] = table["filter"] == "PASS"
    table["filter_missing"] = table["filter"] == "."
    table["missing_gt"] = table["genotype"].isin(MISSING_GT)
    table["hom_ref"] = table["genotype"].isin(HOM_REF_GT)
    table["multi_allelic"] = table["alternate_allele"].astype(str).str.contains(",")

    hom_ref_dropped = 0
    if drop_hom_ref:
        hom_ref_dropped = int(table["hom_ref"].sum())
        table = table[~table["hom_ref"]].reset_index(drop=True)

    stats = {"build": build, "ref_blocks_skipped": ref_blocks, "hom_ref_dropped": hom_ref_dropped}
    return table, bad_lines, stats


def make_qc_summary(table, n_bad_lines, stats):
    # Summarise counts, missing fields, duplicates and QC metrics in a two-column table
    rows = [
        ("Total variants", len(table)),
        ("Missing chromosome", int(table["chromosome"].isna().sum())),
        ("Missing position", int(table["position"].isna().sum())),
        ("Missing genotype", int(table["missing_gt"].sum())),
        ("Duplicate variants", int(table.duplicated(
            subset=["sample_id", "chromosome", "position", "reference_allele", "alternate_allele"]).sum())),
        ("Invalid positions", int((table["position"] <= 0).sum())),
        ("Missing quality", int(table["quality"].isna().sum())),
        ("PASS variants", int(table["filter_pass"].sum())),
        ("Missing FILTER information (.)", int(table["filter_missing"].sum())),
        ("Other FILTER values", int((~table["filter_pass"] & ~table["filter_missing"]).sum())),
        ("Multi-allelic records", int(table["multi_allelic"].sum())),
        ("Faulty lines skipped", n_bad_lines),
        ("Genome build", stats["build"]),
        ("gVCF reference blocks skipped", stats["ref_blocks_skipped"]),
        ("0/0 rows removed", stats["hom_ref_dropped"]),
    ]
    return pd.DataFrame(rows, columns=["check", "result"])


def write_vcf(path, variants, sample_name, build="GRCh38"):
    # Write a minimal VCFv4.2 file from a variant DataFrame, sorted by coordinate
    variants = variants.copy()
    variants["position"] = variants["position"].astype(int)
    variants["sort_key"] = variants["chromosome"].map(chrom_sort_key)
    variants = variants.sort_values(["sort_key", "position"])

    lines = [
        "##fileformat=VCFv4.2",
        "##reference=" + build,
        "##source=TEST_DATA",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + sample_name,
    ]
    for _, row in variants.iterrows():
        lines.append("\t".join([
            str(row["chromosome"]), str(row["position"]), str(row["variant_id"]),
            row["reference_allele"], str(row["alternate_allele"]),
            ".", ".", ".", "GT", row["genotype"],
        ]))

    Path(path).write_text("\n".join(lines) + "\n")
