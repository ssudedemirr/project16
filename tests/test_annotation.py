"""Unit tests for Module 2 (annotation). No internet needed: every API reply
is a small hand-made (mocked) JSON.

Run from the repo root:
    python -m pytest tests/test_annotation.py -v
or
    python -m unittest tests.test_annotation -v
"""

import unittest
from unittest import mock

import pandas as pd

from modules import api_utils, clinvar_annotation, ensembl_annotation
from modules import gnomad_annotation, variant_annotation
from modules.api_utils import normalize_variants


def fake_response(status=200, payload=None, headers=None):
    response = mock.Mock()
    response.status_code = status
    if payload is not None:
        response.json.return_value = payload
    else:
        response.json.return_value = {}
    response.text = str(payload)
    response.headers = headers or {}
    return response


def one_variant(chrom="11", pos=5227002, ref="T", alt="A", build="GRCh38"):
    table = pd.DataFrame({"chromosome": [chrom], "position": [pos],
                          "reference_allele": [ref], "alternate_allele": [alt],
                          "genome_build": [build], "sample_id": ["TEST1"]})
    return normalize_variants(table)


# ---------------------------------------------------------------- input
class TestNormalize(unittest.TestCase):
    def test_aliases_chr_prefix_and_multiallelic(self):
        raw = pd.DataFrame({"CHROM": ["chr3"], "POS": [100], "REF": ["a"],
                            "ALT": ["G,T"], "genome_build": ["GRCh37"]})
        table = normalize_variants(raw)
        self.assertEqual(list(table["chromosome"]), ["3", "3"])
        self.assertEqual(list(table["alternate_allele"]), ["G", "T"])
        self.assertEqual(list(table["variant_key"]), ["3_100_A_G", "3_100_A_T"])

    def test_missing_build_is_an_error(self):
        raw = pd.DataFrame({"chromosome": ["1"], "position": [5],
                            "reference_allele": ["A"], "alternate_allele": ["C"]})
        with self.assertRaises(ValueError):
            normalize_variants(raw)
        self.assertEqual(normalize_variants(raw, "GRCh38")["genome_build"][0],
                         "GRCh38")

    def test_genome_assembly_column_is_accepted(self):
        # Module 1's reported_variants.csv calls the build column genome_assembly
        raw = pd.DataFrame({"chromosome": ["11"], "position": [5227002],
                            "reference_allele": ["T"], "alternate_allele": ["A"],
                            "genome_assembly": ["GRCh38"]})
        table = normalize_variants(raw)
        self.assertEqual(table["genome_build"][0], "GRCh38")
        self.assertEqual(table["variant_key"][0], "11_5227002_T_A")

    def test_empty_table_is_an_error(self):
        with self.assertRaises(ValueError):
            normalize_variants(pd.DataFrame())


# ---------------------------------------------------------------- retries
@mock.patch("modules.api_utils.time.sleep")
class TestRetry(unittest.TestCase):
    def test_429_then_success(self, _sleep):
        replies = [fake_response(429, headers={"Retry-After": "1"}),
                   fake_response(200, {"ok": True})]
        with mock.patch("modules.api_utils.requests.request",
                        side_effect=replies) as request:
            response = api_utils.request_with_retry("GET", "https://x.org")
        self.assertEqual(response.json(), {"ok": True})
        self.assertEqual(request.call_count, 2)

    def test_gives_up_after_limited_attempts(self, _sleep):
        with mock.patch("modules.api_utils.requests.request",
                        return_value=fake_response(503)) as request:
            with self.assertRaises(RuntimeError):
                api_utils.request_with_retry("GET", "https://x.org")
        self.assertEqual(request.call_count, api_utils.MAX_ATTEMPTS)

    def test_400_is_not_retried(self, _sleep):
        with mock.patch("modules.api_utils.requests.request",
                        return_value=fake_response(400)) as request:
            with self.assertRaises(RuntimeError):
                api_utils.request_with_retry("GET", "https://x.org")
        self.assertEqual(request.call_count, 1)


# ---------------------------------------------------------------- VEP
VEP_RECORD = {
    "id": "11_5227002_T_A",
    "most_severe_consequence": "missense_variant",
    "transcript_consequences": [
        {"gene_symbol": "HBB", "transcript_id": "ENST_OTHER",
         "consequence_terms": ["upstream_gene_variant"], "impact": "MODIFIER"},
        {"gene_symbol": "HBB", "gene_id": "ENSG00000244734",
         "transcript_id": "ENST00000335295", "canonical": 1,
         "consequence_terms": ["missense_variant"], "impact": "MODERATE",
         "biotype": "protein_coding", "sift_prediction": "deleterious",
         "sift_score": 0.0},
    ],
}


class TestVEP(unittest.TestCase):
    def test_canonical_transcript_and_all_transcripts_kept(self):
        row = ensembl_annotation.parse_vep_record(VEP_RECORD)
        self.assertEqual(row["gene"], "HBB")
        self.assertEqual(row["transcript"], "ENST00000335295")
        self.assertEqual(row["consequence"], "missense_variant")
        self.assertEqual(row["n_transcripts"], 2)
        self.assertIn("ENST_OTHER", row["all_transcript_consequences"])
        self.assertTrue(pd.isna(row["polyphen_prediction"]))

    def test_overlapping_gene_with_stronger_effect_wins(self):
        # CRELD1 test case: canonical PRRT3 transcript is only intronic,
        # the missense is in CRELD1 -> gene must be CRELD1
        record = {"id": "3_9940964_G_A",
                  "most_severe_consequence": "missense_variant",
                  "transcript_consequences": [
                      {"gene_symbol": "PRRT3", "transcript_id": "ENST_PRRT3",
                       "canonical": 1, "biotype": "protein_coding",
                       "consequence_terms": ["intron_variant"]},
                      {"gene_symbol": "CRELD1", "transcript_id": "ENST_NMD",
                       "biotype": "nonsense_mediated_decay",
                       "consequence_terms": ["missense_variant"]},
                      {"gene_symbol": "CRELD1", "transcript_id": "ENST_CRELD1",
                       "canonical": 1, "biotype": "protein_coding",
                       "consequence_terms": ["missense_variant"]}]}
        row = ensembl_annotation.parse_vep_record(record)
        self.assertEqual(row["gene"], "CRELD1")
        self.assertEqual(row["transcript"], "ENST_CRELD1")
        self.assertEqual(row["genes_affected"], "CRELD1;PRRT3")

    def test_intergenic_has_consequence_but_no_gene(self):
        row = ensembl_annotation.parse_vep_record(
            {"id": "x", "most_severe_consequence": "intergenic_variant"})
        self.assertEqual(row["consequence"], "intergenic_variant")
        self.assertTrue(pd.isna(row["gene"]))

    def test_bad_batch_falls_back_to_one_by_one(self):
        variants = normalize_variants(pd.DataFrame({
            "chromosome": ["11", "11"], "position": [5227002, 999],
            "reference_allele": ["T", "G"], "alternate_allele": ["A", "C"],
            "genome_build": ["GRCh38", "GRCh38"]}))
        calls = []

        def fake_post(server, lines):
            calls.append(lines)
            if len(lines) > 1 or "999" in lines[0]:
                raise RuntimeError("HTTP 400")
            return [VEP_RECORD]

        with mock.patch.object(ensembl_annotation, "_post_vep", fake_post):
            table = ensembl_annotation.annotate_with_vep(variants)
        self.assertEqual(table.loc["11_5227002_T_A", "vep_status"], "ok")
        self.assertTrue(table.loc["11_999_G_C", "vep_status"]
                        .startswith("api_error"))
        self.assertEqual(len(calls), 3)  # 1 batch + 2 single retries

    def test_grch37_uses_grch37_server(self):
        variants = one_variant(build="GRCh37")
        with mock.patch.object(ensembl_annotation, "_post_vep",
                               return_value=[]) as post:
            ensembl_annotation.annotate_with_vep(variants)
        self.assertEqual(post.call_args[0][0], "https://grch37.rest.ensembl.org")


# ---------------------------------------------------------------- gnomAD
GNOMAD_REPLY = {
    "data": {
        "v0": {"variant_id": "11-5227002-T-A",
               "exome": {"ac": 30, "an": 1000, "filters": [],
                         "populations": [{"id": "afr", "ac": 25, "an": 200},
                                         {"id": "nfe", "ac": 5, "an": 800},
                                         {"id": "afr_XX", "ac": 20, "an": 100},
                                         {"id": "hgdp:yoruba", "ac": 9, "an": 10}]},
               "genome": {"ac": 10, "an": 1000, "filters": ["AC0"],
                          "populations": [{"id": "afr", "ac": 10, "an": 300}]}},
        "v1": None,
    },
    "errors": [{"message": "Variant not found", "path": ["v1"]}],
}


class TestGnomAD(unittest.TestCase):
    def test_combined_af_popmax_and_not_found(self):
        results = gnomad_annotation.parse_gnomad_response(
            GNOMAD_REPLY, ["found", "missing"])
        found = results["found"]
        self.assertAlmostEqual(found["gnomad_af"], 40 / 2000)
        self.assertAlmostEqual(found["gnomad_af_exome"], 0.03)
        self.assertEqual(found["gnomad_popmax_population"], "afr")
        self.assertAlmostEqual(found["gnomad_popmax_af"], 35 / 500)
        self.assertNotIn("XX", found["gnomad_population_afs"])
        self.assertNotIn("hgdp", found["gnomad_population_afs"])
        self.assertEqual(found["gnomad_filters"], "AC0")
        missing = results["missing"]
        self.assertEqual(missing["gnomad_status"], "not_found")
        self.assertTrue(pd.isna(missing["gnomad_af"]))  # NA, never 0

    def test_not_found_without_path_is_not_found(self):
        reply = {"data": {"v0": None},
                 "errors": [{"message": "Variant not found"}]}
        results = gnomad_annotation.parse_gnomad_response(reply, ["k"])
        self.assertEqual(results["k"]["gnomad_status"], "not_found")
        self.assertTrue(pd.isna(results["k"]["gnomad_af"]))

    def test_schema_error_is_api_error_not_not_found(self):
        reply = {"errors": [{"message": "Cannot query field 'x'"}]}
        results = gnomad_annotation.parse_gnomad_response(reply, ["k"])
        self.assertTrue(results["k"]["gnomad_status"].startswith("api_error"))

    def test_query_uses_right_dataset(self):
        query = gnomad_annotation.build_query(["3-1-A-G"], "gnomad_r2_1")
        self.assertIn('variantId: "3-1-A-G", dataset: gnomad_r2_1', query)


# ---------------------------------------------------------------- ClinVar
def clinvar_summary(start, ref="", alt="", spdi="", title="", build="GRCh38",
                    significance="Pathogenic",
                    review="criteria provided, multiple submitters, no conflicts"):
    return {"accession": "VCV000015333", "title": title,
            "germline_classification": {
                "description": significance, "review_status": review,
                "last_evaluated": "2024/01/01",
                "trait_set": [{"trait_name": "Sickle cell anemia"}]},
            "variation_set": [{"canonical_spdi": spdi, "variation_loc": [
                {"assembly_name": build, "chr": "11", "start": str(start),
                 "ref": ref, "alt": alt}]}]}


class TestClinVar(unittest.TestCase):
    def setUp(self):
        self.row = one_variant().iloc[0].to_dict()

    def test_exact_match_from_location(self):
        result = clinvar_annotation.annotate_variant(
            self.row, {"15333": clinvar_summary(5227002, "T", "A")})
        self.assertEqual(result["clinvar_match"], "exact")
        self.assertEqual(result["clinvar_significance"], "Pathogenic")
        self.assertEqual(result["clinvar_stars"], 2)

    def test_exact_match_from_spdi(self):
        result = clinvar_annotation.annotate_variant(
            self.row, {"1": clinvar_summary(
                5227002, spdi="NC_000011.10:5227001:T:A")})
        self.assertEqual(result["clinvar_match"], "exact")

    def test_indel_written_differently_still_matches(self):
        # VCF A>AC at 180502184 == ClinVar SPDI CC>CCC starting one base later
        row = one_variant(chrom="1", pos=180502184, ref="A",
                          alt="AC").iloc[0].to_dict()
        summary = clinvar_summary(180502185, spdi="NC_000001.11:180502184:CC:CCC")
        summary["variation_set"][0]["variation_loc"][0]["chr"] = "1"
        self.assertEqual(clinvar_annotation.match_record(summary, row), "exact")
        other = clinvar_summary(180502185, spdi="NC_000001.11:180502184:CC:C")
        other["variation_set"][0]["variation_loc"][0]["chr"] = "1"
        self.assertNotEqual(clinvar_annotation.match_record(other, row), "exact")

    def test_deletion_matches_spdi(self):
        # VCF CTG>C at 9944441 deletes TG at 0-based 9944441
        row = one_variant(chrom="3", pos=9944441, ref="CTG",
                          alt="C").iloc[0].to_dict()
        self.assertTrue(clinvar_annotation._spdi_matches(
            "NC_000003.12:9944441:TG:", 9944441, "CTG", "C"))
        self.assertFalse(clinvar_annotation._spdi_matches(
            "NC_000003.12:9944441:TG:T", 9944441, "CTG", "C"))

    def test_hgvs_match_on_minus_strand(self):
        # HBB is on the minus strand: genomic T>A is c.20A>T
        result = clinvar_annotation.annotate_variant(
            self.row, {"1": clinvar_summary(
                5227002, title="NM_000518.5(HBB):c.20A>T (p.Glu7Val)")})
        self.assertEqual(result["clinvar_match"], "hgvs_match")

    def test_other_allele_same_position_is_not_copied(self):
        result = clinvar_annotation.annotate_variant(
            self.row, {"2": clinvar_summary(
                5227002, title="NM_000518.5(HBB):c.20A>C",
                spdi="NC_000011.10:5227001:T:G")})
        self.assertEqual(result["clinvar_match"], "position_only")
        self.assertTrue(pd.isna(result["clinvar_significance"]))
        self.assertIn("VCV000015333", result["clinvar_position_records"])

    def test_single_variant_record_beats_haplotype_other(self):
        # rs334 case: a haplotype record 'other' (0 stars) and the HbS record
        haplotype = clinvar_summary(5227002, "T", "A", significance="other",
                                    review="no assertion criteria provided")
        haplotype["accession"] = "VCV000HAPLO"
        haplotype["variation_set"].append({"variation_loc": []})
        hbs = clinvar_summary(5227002, "T", "A")
        result = clinvar_annotation.annotate_variant(
            self.row, {"1": haplotype, "2": hbs})
        self.assertEqual(result["clinvar_significance"], "Pathogenic")
        self.assertIn("VCV000HAPLO=other(0*)",
                      result["clinvar_position_records"])

    def test_more_stars_wins(self):
        weak = clinvar_summary(5227002, "T", "A", significance="Benign",
                               review="criteria provided, single submitter")
        strong = clinvar_summary(5227002, "T", "A",
                                 review="reviewed by expert panel")
        result = clinvar_annotation.annotate_variant(
            self.row, {"1": weak, "2": strong})
        self.assertEqual(result["clinvar_stars"], 3)

    def test_not_found(self):
        result = clinvar_annotation.annotate_variant(self.row, {})
        self.assertEqual(result["clinvar_status"], "not_found")
        self.assertTrue(pd.isna(result["clinvar_significance"]))

    def test_grch37_location_is_used_for_grch37(self):
        row = one_variant(pos=5248232, build="GRCh37").iloc[0].to_dict()
        summary = clinvar_summary(5248232, "T", "A", build="GRCh37")
        self.assertEqual(clinvar_annotation.match_record(summary, row), "exact")


# ---------------------------------------------------------------- merge
class TestMerge(unittest.TestCase):
    def test_missing_annotations_are_flagged_and_stay_na(self):
        variants = pd.DataFrame({
            "chromosome": ["11", "3"], "position": [5227002, 100],
            "reference_allele": ["T", "A"], "alternate_allele": ["A", "G"],
            "genome_build": ["GRCh38", "GRCh38"], "sample_id": ["S1", "S1"]})
        vep = pd.DataFrame.from_dict({
            "11_5227002_T_A": ensembl_annotation.parse_vep_record(VEP_RECORD),
            "3_100_A_G": ensembl_annotation._empty_result("api_error: timeout"),
        }, orient="index")
        gnomad = pd.DataFrame.from_dict(gnomad_annotation.parse_gnomad_response(
            GNOMAD_REPLY, ["11_5227002_T_A", "3_100_A_G"]), orient="index")
        clinvar = pd.DataFrame.from_dict({
            "11_5227002_T_A": clinvar_annotation.annotate_variant(
                one_variant().iloc[0].to_dict(),
                {"1": clinvar_summary(5227002, "T", "A")}),
            "3_100_A_G": clinvar_annotation._empty_result("not_found"),
        }, orient="index")
        with mock.patch.object(variant_annotation, "annotate_with_vep",
                               return_value=vep), \
             mock.patch.object(variant_annotation, "annotate_with_gnomad",
                               return_value=gnomad), \
             mock.patch.object(variant_annotation, "annotate_with_clinvar",
                               return_value=clinvar):
            table = variant_annotation.annotate_variants(variants)

        good = table[table["variant_key"] == "11_5227002_T_A"].iloc[0]
        bad = table[table["variant_key"] == "3_100_A_G"].iloc[0]
        self.assertFalse(good["missing_data_flag"])
        self.assertEqual(good["sample_id"], "S1")      # input columns kept
        self.assertTrue(bad["missing_data_flag"])
        self.assertIn("vep(api_error", bad["missing_fields"])
        self.assertIn("gnomad_af(not_found)", bad["missing_fields"])
        self.assertIn("clinvar(not_found)", bad["missing_fields"])
        self.assertTrue(pd.isna(bad["gnomad_af"]))
        self.assertTrue(pd.isna(bad["clinvar_significance"]))
        self.assertIn("gnomad_r4", bad["annotation_sources"])


class CandidateInputTests(unittest.TestCase):
    """Module 2 reads Module 1's candidate_variants.csv."""

    def test_strip_annotation_keeps_module1_columns(self):
        candidates = pd.DataFrame({
            "sample_id": ["S1"], "chromosome": ["1"], "position": [100],
            "reference_allele": ["A"], "alternate_allele": ["G"],
            "genome_build": ["GRCh38"], "is_causal": [False],
            "variant_key": ["1_100_A_G"], "gene": ["OLD"], "gnomad_af": [0.5],
            "clinvar_significance": ["Benign"], "missing_data_flag": [False]})
        stripped = variant_annotation.strip_annotation(candidates)
        self.assertEqual(list(stripped.columns),
                         ["sample_id", "chromosome", "position", "reference_allele",
                          "alternate_allele", "genome_build", "is_causal"])

    def test_annotate_file_replaces_old_annotation(self):
        import tempfile
        from pathlib import Path
        with tempfile.TemporaryDirectory() as folder:
            folder = Path(folder)
            pd.DataFrame({
                "sample_id": ["S1"], "chromosome": ["1"], "position": [100],
                "reference_allele": ["A"], "alternate_allele": ["G"],
                "genome_build": ["GRCh38"], "gene": ["OLD"],
                "variant_key": ["1_100_A_G"]}).to_csv(folder / "candidate_variants.csv",
                                                      index=False)
            vep = pd.DataFrame({"gene": ["NEW"], "consequence": ["missense_variant"],
                                "vep_status": ["ok"]}, index=["1_100_A_G"])
            gnomad = pd.DataFrame({"gnomad_af": [pd.NA], "gnomad_status": ["not_found"]},
                                  index=["1_100_A_G"])
            clinvar = pd.DataFrame({"clinvar_significance": [pd.NA],
                                    "clinvar_match": ["not_found"],
                                    "clinvar_status": ["ok"]}, index=["1_100_A_G"])
            with mock.patch.object(variant_annotation, "annotate_with_vep",
                                   return_value=vep), \
                 mock.patch.object(variant_annotation, "annotate_with_gnomad",
                                   return_value=gnomad), \
                 mock.patch.object(variant_annotation, "annotate_with_clinvar",
                                   return_value=clinvar):
                code = variant_annotation.annotate_file(
                    folder / "candidate_variants.csv", folder / "annotated_variants.csv")
            self.assertEqual(code, 0)
            out = pd.read_csv(folder / "annotated_variants.csv")
            self.assertEqual(len(out), 1)
            self.assertEqual(out.loc[0, "gene"], "NEW")      # no gene_x / gene_y
            self.assertNotIn("gene_x", out.columns)
            self.assertTrue(out.loc[0, "missing_data_flag"])
            self.assertTrue((folder / "annotated_variants_provenance.json").exists())

    def test_run_settings_skips_missing_candidate_file(self):
        import tempfile
        from pathlib import Path
        with tempfile.TemporaryDirectory() as folder:
            folder = Path(folder)
            with mock.patch.object(variant_annotation, "PROJECT_DIR", folder), \
                 mock.patch.object(variant_annotation, "PROCESSED_DIR", folder), \
                 mock.patch.object(variant_annotation, "EGA_DIR", folder / "ega"), \
                 mock.patch.object(variant_annotation, "annotate_file") as annotate:
                code = variant_annotation.run_settings(run_test=True, run_ega=True)
            self.assertEqual(code, 0)
            annotate.assert_not_called()


if __name__ == "__main__":
    unittest.main()
