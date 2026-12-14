"""Basic tests for Module 1 (pytest).

Run from the project root:  pytest tests/ -v

Notes
-----
- No internet and no EGA data needed; all fixtures are small synthetic files
  created in a temporary folder.
- Covers: faulty lines, gVCF reference blocks / <NON_REF> / 0/0, build
  detection, VCF writing round trip, causal-variant labelling, HPO
  excluded/negated handling, reported-variant extraction and EGA sample matching.
"""

import sys
from pathlib import Path

import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from modules.data_loader import count_found, ega_sample_match, label_causal  # noqa: E402
from modules.phenotype_parser import (  # noqa: E402
    get_reported_variants,
    make_phenotype_table,
    unwrap_phenopacket,
)
from modules.vcf_parser import (  # noqa: E402
    build_variant_table,
    detect_build,
    read_vcf,
    write_vcf,
)


# ---------------------------------------------------------------------------
# VCF parsing
# ---------------------------------------------------------------------------
def test_faulty_lines_reported_not_crashing(tmp_path):
    text = (
        "##fileformat=VCFv4.2\n##reference=GRCh38\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        "chr1\t100\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n"
        "chr3\tabc\t.\tC\tT\t10\tPASS\t.\tGT\t0/1\n"
        "chr4\t400\t.\tC\n"
    )
    path = tmp_path / "basic.vcf"
    path.write_text(text, encoding="utf-8")
    variants, meta, bad, ref_blocks = read_vcf(path)
    assert len(bad) == 2
    assert len(variants) == 1


def test_not_a_vcf_raises(tmp_path):
    path = tmp_path / "bad.vcf"
    path.write_text("hello\n", encoding="utf-8")
    with pytest.raises(ValueError):
        read_vcf(path)


@pytest.fixture
def gvcf_table(tmp_path):
    gvcf = (
        "##fileformat=VCFv4.2\n##reference=file:///x/hsapiens.hs37d5.fasta\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tCase95C\n"
        "3\t1\t.\tA\t<NON_REF>\t.\t.\tEND=99\tGT:DP\t0/0:30\n"
        "3\t100\t.\tC\tT,<NON_REF>\t50\tPASS\t.\tGT:DP\t0/1:20\n"
        "3\t200\t.\tG\tA,C,<NON_REF>\t60\tPASS\t.\tGT:DP\t1/2:20\n"
        "3\t300\t.\tT\tG,<NON_REF>\t10\tLowQual\t.\tGT:DP\t0/0:5\n"
        "3\t400\t.\tA\tG,<NON_REF>\t12\tLowQual\t.\tGT:DP\t0/1:5\n"
    )
    path = tmp_path / "gvcf.vcf"
    path.write_text(gvcf, encoding="utf-8")
    return build_variant_table(path)


def test_gvcf_reference_block_skipped_and_counted(gvcf_table):
    _, _, stats = gvcf_table
    assert stats["ref_blocks_skipped"] == 1


def test_gvcf_non_ref_removed_from_alt(gvcf_table):
    table, _, _ = gvcf_table
    assert list(table["alternate_allele"]) == ["T", "A,C", "G"]


def test_gvcf_hom_ref_removed_and_counted(gvcf_table):
    table, _, stats = gvcf_table
    assert stats["hom_ref_dropped"] == 1
    assert len(table) == 3


def test_gvcf_lowqual_kept_with_filter_pass_false(gvcf_table):
    table, _, _ = gvcf_table
    assert int((~table["filter_pass"]).sum()) == 1


def test_gvcf_hs37d5_gives_grch37(gvcf_table):
    _, _, stats = gvcf_table
    assert stats["build"] == "GRCh37"


# ---------------------------------------------------------------------------
# Genome-build detection
# ---------------------------------------------------------------------------
def test_build_hg38():
    assert detect_build(["##reference=hg38.fa"]) == "GRCh38"


def test_build_unknown_when_nothing_found():
    assert detect_build([]) == "unknown"


def test_build_from_contig_length():
    assert detect_build(["##contig=<ID=chr1,length=248956422>"]) == "GRCh38"
    assert detect_build(["##contig=<ID=1,length=249250621>"]) == "GRCh37"


# ---------------------------------------------------------------------------
# Test-VCF writing + causal-variant lookup
# ---------------------------------------------------------------------------
@pytest.fixture
def reported():
    return pd.DataFrame([
        {"variant_id": "v1", "chromosome": "3", "position": 9940964, "reference_allele": "G",
         "alternate_allele": "A", "genotype": "0/1"},
        {"variant_id": "v2", "chromosome": "3", "position": 9944441, "reference_allele": "CTG",
         "alternate_allele": "C", "genotype": "0/1"},
    ])


def test_written_vcf_roundtrip(tmp_path, reported):
    path = tmp_path / "causal.vcf"
    write_vcf(path, reported, "Sample_1")
    table, bad, stats = build_variant_table(path)
    assert not table["chromosome"].str.startswith("chr").any()
    assert (table["position"] > 0).all()
    assert stats["build"] == "GRCh38"
    assert len(bad) == 0
    assert count_found(reported, table) == len(reported)


def test_label_causal(tmp_path, reported):
    extra = pd.DataFrame([{"variant_id": "c1", "chromosome": "1", "position": 100,
                           "reference_allele": "A", "alternate_allele": "AC", "genotype": "1/1"}])
    path = tmp_path / "with_controls.vcf"
    write_vcf(path, pd.concat([reported, extra], ignore_index=True), "Sample_1")
    table, _, _ = build_variant_table(path)
    labelled = label_causal(table, reported)
    assert int(labelled["is_causal"].sum()) == 2
    assert int((~labelled["is_causal"]).sum()) == 1


# ---------------------------------------------------------------------------
# HPO / Phenopacket
# ---------------------------------------------------------------------------
def test_hpo_excluded_terms_can_be_filtered_out():
    doc = {"id": "x", "phenotypicFeatures": [
        {"type": {"id": "HP:1", "label": "a"}},
        {"type": {"id": "HP:2", "label": "b"}, "excluded": True},
    ]}
    table = make_phenotype_table(doc)
    present = table[~table["excluded"]]
    assert list(present["hpo_id"]) == ["HP:1"]
    assert int(table["excluded"].sum()) == 1


def test_ega_negated_and_wrapper_handled():
    doc = {"phenopacket": {"id": "p", "phenotypicFeatures": [
        {"type": {"id": "HP:1", "label": "a"}, "negated": True},
        {"type": {"id": "HP:2", "label": "b"}},
    ]}}
    assert unwrap_phenopacket(doc)["id"] == "p"
    table = make_phenotype_table(doc, case_id="case95_IC")
    assert list(table["excluded"]) == [True, False]
    assert set(table["case_id"]) == {"case95_IC"}


def test_get_reported_variants_strips_chr_and_maps_genotype():
    doc = {"id": "p1", "interpretations": [{"diagnosis": {"genomicInterpretations": [{
        "subjectOrBiosampleId": "S",
        "variantInterpretation": {
            "acmgPathogenicityClassification": "PATHOGENIC",
            "variationDescriptor": {
                "id": "my variant",
                "geneContext": {"symbol": "GENE", "valueId": "HGNC:1"},
                "allelicState": {"label": "homozygous"},
                "vcfRecord": {"chrom": "chr7", "pos": 10, "ref": "A", "alt": "T", "genomeAssembly": "hg38"},
            }}}]}}]}
    table = get_reported_variants(doc)
    row = table.iloc[0]
    assert row["chromosome"] == "7"
    assert row["genotype"] == "1/1"
    assert row["genome_assembly"] == "GRCh38"
    assert row["variant_id"] == "my_variant"


# ---------------------------------------------------------------------------
# EGA sample matching
# ---------------------------------------------------------------------------
def test_sample_rule_case95c_matches_case95_ic():
    assert ega_sample_match(["Case95C"], "case95_IC_phenopacket.json")[0]


def test_sample_rule_parent_file_not_matched_to_child_vcf():
    assert not ega_sample_match(["Case95C"], "case95_F_phenopacket.json")[0]


def test_sample_rule_other_case_number_not_matched():
    assert not ega_sample_match(["Case95C"], "case5_IC_phenopacket.json")[0]
