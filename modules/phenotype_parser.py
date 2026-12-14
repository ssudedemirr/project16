"""Phenopacket JSON parsing: HPO terms, reported variants, diseases and genes (Module 1).

Works for both Phenopacket Store files and EGA phenopacket files.

Notes
-----
- EGA files are wrapped in an extra "phenopacket" key; unwrap_phenopacket()
  handles both layouts.
- Absent phenotypes are written as "excluded" (Phenopacket Store) or "negated"
  (EGA). Both become excluded = True. Downstream modules must use only rows
  with excluded == False; an empty table must not crash the code.
- Reported variants are read from
  interpretations -> diagnosis -> genomicInterpretations. They form the
  "answer key" used later to check the ranking.
- Chromosomes are saved without the "chr" prefix; hg38 / hg19 become
  GRCh38 / GRCh37. Zygosity is mapped to a VCF-style genotype
  (heterozygous 0/1, homozygous 1/1, hemizygous 1/1, unknown -> 0/1).
- The EGA phenopacket lists genes but no variants, so its gene list can
  disagree with the dataset documentation (see docs/case_selection.md).
"""

import re

import pandas as pd

# Map zygosity labels to VCF-style genotype strings
GENOTYPE_CODES = {"heterozygous": "0/1", "homozygous": "1/1", "hemizygous": "1/1"}


def unwrap_phenopacket(doc):
    # EGA files are wrapped in an extra "phenopacket" key; Phenopacket Store files stay as they are
    inner = doc.get("phenopacket")
    if isinstance(inner, dict):
        return inner
    return doc


def is_absent(feature):
    # True if the feature is marked "excluded" (Phenopacket Store) or "negated" (EGA)
    return bool(feature.get("excluded", False) or feature.get("negated", False))


def make_phenotype_table(doc, case_id=None):
    # One row per HPO term: case_id, hpo_id, phenotype, excluded
    pk = unwrap_phenopacket(doc)
    if case_id is None:
        case_id = pk.get("id")
    rows = []
    for feature in pk.get("phenotypicFeatures", []):
        term = feature.get("type", {})
        rows.append({
            "case_id": case_id,
            "hpo_id": term.get("id"),
            "phenotype": term.get("label"),
            "excluded": is_absent(feature),
        })
    return pd.DataFrame(rows, columns=["case_id", "hpo_id", "phenotype", "excluded"])


def get_reported_variants(doc):
    # Causal variants from interpretations -> diagnosis -> genomicInterpretations
    rows = []
    for interpretation in doc.get("interpretations", []):
        for item in interpretation.get("diagnosis", {}).get("genomicInterpretations", []):
            vi = item.get("variantInterpretation", {})
            vd = vi.get("variationDescriptor", {})
            vcf = vd.get("vcfRecord", {})
            gene = vd.get("geneContext", {})
            state = vd.get("allelicState", {}).get("label", "").lower()

            assembly = vcf.get("genomeAssembly", "")
            assembly = {"hg38": "GRCh38", "hg19": "GRCh37"}.get(assembly, assembly)

            rows.append({
                "case_id": doc.get("id"),
                "sample_id": item.get("subjectOrBiosampleId"),
                "variant_id": str(vd.get("id", ".")).replace(" ", "_"),
                "gene": gene.get("symbol"),
                "gene_id": gene.get("valueId"),
                "chromosome": re.sub("^chr", "", str(vcf.get("chrom", "")), flags=re.IGNORECASE),
                "position": vcf.get("pos"),
                "reference_allele": vcf.get("ref"),
                "alternate_allele": vcf.get("alt"),
                "genome_assembly": assembly,
                "genotype": GENOTYPE_CODES.get(state, "0/1"),
                "acmg_classification": vi.get("acmgPathogenicityClassification"),
            })
    return pd.DataFrame(rows)


def make_diseases_table(doc, case_id):
    # Disease diagnoses of the phenopacket: case_id, disease_id, disease_label
    inner = unwrap_phenopacket(doc)
    rows = []
    for d in inner.get("diseases", []):
        rows.append({"case_id": case_id,
                     "disease_id": d.get("term", {}).get("id"),
                     "disease_label": d.get("term", {}).get("label")})
    return pd.DataFrame(rows, columns=["case_id", "disease_id", "disease_label"])


def get_known_genes(doc):
    # Unique gene symbols listed in the phenopacket (sorted list)
    inner = unwrap_phenopacket(doc)
    genes = []
    for g in inner.get("genes", []):
        if g.get("symbol"):
            genes.append(g["symbol"])
    return sorted(set(genes))


def make_known_genes_table(doc, case_id):
    # known_genes.csv layout: case_id, gene_symbol
    return pd.DataFrame({"case_id": case_id, "gene_symbol": get_known_genes(doc)},
                        columns=["case_id", "gene_symbol"])


def get_resolution_status(doc):
    # resolutionStatus of the top-level "interpretation" block (None if absent)
    return (doc.get("interpretation") or {}).get("resolutionStatus")
