"""Unit tests for Task 3 (HPO / phenotype similarity). No internet and no real
HPO files needed: every test builds a tiny hp.obo and a tiny gene file by hand
in a temporary folder.

Run from the repo root:
    python -m pytest tests/test_phenotype.py -v
or
    python -m unittest tests.test_phenotype -v

The tiny hand-made world used in most tests:
Hierarchy (child -> parent):   0000003 -> 0000002 -> 0000001 (root)
                               0000004 -> 0000001
Old/retired codes:             0000009 = old name (alt_id) of 0000002
                               0000005 = retired, replaced by 0000003
                               0000006 = retired, no replacement
                               0000007 = retired, replaced by 0000005 (a chain)
Genes (already include the more general terms, like the real HPO gene file):
                               GENEA = {1, 2, 3}   GENEB = {1, 4}   GENEC = {1}
"""

import contextlib
import io
import json
import math
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import pandas as pd

from modules import phenotype_analysis, phenotype_ic_similarity
from modules.gene_phenotype_mapping import (
    load_disease_names,
    load_gene_disease_mapping,
    get_gene_terms,
    load_gene_phenotype_mapping,
    normalize_gene_symbol,
)
from modules.hpo_parser import (
    load_hpo_ontology,
    prepare_patient_terms,
    read_present_terms,
    resolve_term,
)
from modules.phenotype_jaccard import clean_terms, jaccard, score_gene

TOY_OBO = """format-version: 1.2
data-version: hp/releases/2099-01-01

[Term]
id: HP:0000001
name: All

[Term]
id: HP:0000002
name: middle term
is_a: HP:0000001 ! All
alt_id: HP:0000009

[Term]
id: HP:0000003
name: specific term
is_a: HP:0000002 ! middle term

[Term]
id: HP:0000004
name: other branch
is_a: HP:0000001 ! All

[Term]
id: HP:0000005
name: retired with replacement
is_obsolete: true
replaced_by: HP:0000003

[Term]
id: HP:0000006
name: retired without replacement
is_obsolete: true

[Term]
id: HP:0000007
name: retired, replacement is also retired
is_obsolete: true
replaced_by: HP:0000005
"""

TOY_GENE_FILE = (
    "hpo_id\thpo_name\tncbi_gene_id\tgene_symbol\tdisease_id\n"
    "HP:0000001\tAll\t1\tGENEA\tOMIM:1\n"
    "HP:0000002\tmiddle\t1\tGENEA\tOMIM:1\n"
    "HP:0000003\tspecific\t1\tGENEA\tOMIM:1\n"
    "HP:0000003\tspecific\t1\tGENEA\tOMIM:2\n"        # duplicate from a second disease
    "HP:0000001\tAll\t2\tGENEB\tOMIM:3\n"
    "HP:0000004\tother\t2\tGENEB\tOMIM:3\n"
    "HP:0000001\tAll\t3\tgenec \tOMIM:4\n"            # lower case and a space
    "BADCODE\tbad\t4\tGENED\tOMIM:5\n"                # invalid HPO id -> dropped
)

PATIENT_CSV = (
    "case_id,hpo_id,phenotype,excluded\n"
    "P1,HP:0000003,specific term,False\n"
    "P1,HP:0000004,other branch,true\n"              # excluded -> must be ignored
)


def write(folder, name, text):
    # Small helper: write a text file in the temp folder and return its path
    path = Path(folder) / name
    path.write_text(text, encoding="utf-8")
    return path


class TestJaccardAndScoreGene(unittest.TestCase):
    def test_jaccard_values(self):
        self.assertAlmostEqual(jaccard({"a", "b"}, {"b", "c"}), 1 / 3)
        self.assertEqual(jaccard({"a"}, {"a"}), 1.0)
        self.assertEqual(jaccard({"a"}, {"b"}), 0.0)

    def test_jaccard_both_empty_is_none_not_zero(self):
        self.assertIsNone(jaccard(set(), set()))

    def test_jaccard_one_empty_is_zero(self):
        self.assertEqual(jaccard({"a"}, set()), 0.0)

    def test_clean_terms_removes_empty_values(self):
        self.assertEqual(clean_terms([" HP:1 ", "", None, "nan", "HP:1"]), {"HP:1"})

    def test_score_gene_ok(self):
        mapping = {"GENEA": frozenset({"HP:1", "HP:2", "HP:3"})}
        result = score_gene(["HP:3"], mapping, "geneA")           # case and spaces do not matter
        self.assertEqual(result["hpo_status"], "ok")
        self.assertAlmostEqual(result["hpo_similarity"], 1 / 3)
        self.assertEqual(result["intersection_count"], 1)
        self.assertEqual(result["shared_terms"], "HP:3")

    def test_score_gene_without_patient_terms_is_na(self):
        result = score_gene([], {"GENEA": frozenset({"HP:1"})}, "GENEA")
        self.assertEqual(result["hpo_status"], "no_patient_hpo")
        self.assertIsNone(result["hpo_similarity"])

    def test_score_gene_without_gene_is_na(self):
        for gene in (None, "", float("nan")):
            result = score_gene(["HP:1"], {"GENEA": frozenset({"HP:1"})}, gene)
            self.assertEqual(result["hpo_status"], "no_gene")
            self.assertIsNone(result["hpo_similarity"])

    def test_score_gene_unknown_gene_is_na_not_zero(self):
        result = score_gene(["HP:1"], {"GENEA": frozenset({"HP:1"})}, "NOPE")
        self.assertEqual(result["hpo_status"], "gene_not_in_hpo")
        self.assertIsNone(result["hpo_similarity"])

    def test_no_patient_terms_wins_over_no_gene(self):
        # when both are missing, the patient problem is reported first
        result = score_gene([], {}, None)
        self.assertEqual(result["hpo_status"], "no_patient_hpo")


class TestGenePhenotypeMapping(unittest.TestCase):
    def test_load_mapping_cleans_the_file(self):
        with tempfile.TemporaryDirectory() as folder:
            path = write(folder, "genes.txt", TOY_GENE_FILE)
            mapping, report = load_gene_phenotype_mapping(path)
        self.assertEqual(set(mapping), {"GENEA", "GENEB", "GENEC"})      # BADCODE row dropped, GENED gone
        self.assertEqual(mapping["GENEA"], frozenset({"HP:0000001", "HP:0000002", "HP:0000003"}))
        self.assertEqual(report["rows_dropped_invalid_hpo"], 1)
        self.assertEqual(report["n_genes"], 3)

    def test_missing_file_gives_clear_error(self):
        with self.assertRaises(FileNotFoundError):
            load_gene_phenotype_mapping("/nonexistent/phenotype_to_genes.txt")

    def test_wrong_file_gives_clear_error(self):
        with tempfile.TemporaryDirectory() as folder:
            path = write(folder, "wrong.txt", "a\tb\n1\t2\n")
            with self.assertRaises(ValueError):
                load_gene_phenotype_mapping(path)

    def test_get_gene_terms_statuses(self):
        mapping = {"GENEA": frozenset({"HP:1"})}
        self.assertEqual(get_gene_terms(mapping, " genea"), (frozenset({"HP:1"}), "ok"))
        self.assertEqual(get_gene_terms(mapping, "X"), (None, "gene_not_in_hpo"))
        self.assertEqual(get_gene_terms(mapping, None), (None, "no_gene"))

    def test_normalize_gene_symbol(self):
        self.assertEqual(normalize_gene_symbol(" creld1 "), "CRELD1")
        self.assertIsNone(normalize_gene_symbol("  "))
        self.assertIsNone(normalize_gene_symbol(float("nan")))


class TestHpoParser(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.folder = tempfile.TemporaryDirectory()
        cls.obo_path = write(cls.folder.name, "hp.obo", TOY_OBO)
        cls.ontology = load_hpo_ontology(cls.obo_path)

    @classmethod
    def tearDownClass(cls):
        cls.folder.cleanup()

    def test_ontology_content(self):
        self.assertEqual(self.ontology["version"], "hp/releases/2099-01-01")
        self.assertEqual(self.ontology["valid_ids"],
                         {"HP:0000001", "HP:0000002", "HP:0000003", "HP:0000004"})
        self.assertEqual(self.ontology["alt_to_main"], {"HP:0000009": "HP:0000002"})
        self.assertIsNone(self.ontology["obsolete"]["HP:0000006"])

    def test_missing_obo_gives_clear_error(self):
        with self.assertRaises(FileNotFoundError):
            load_hpo_ontology("/nonexistent/hp.obo")

    def test_resolve_term_all_cases(self):
        cases = {
            "HP:0000003": ("HP:0000003", "ok"),
            "HP:0000009": ("HP:0000002", "alt_id_replaced"),
            "HP:0000005": ("HP:0000003", "obsolete_replaced"),
            "HP:0000007": ("HP:0000003", "obsolete_replaced"),      # chain of two replacements
            "HP:0000006": (None, "obsolete_no_replacement"),
            "HP:0999999": (None, "unknown"),
            "hello": (None, "bad_format"),
            "HP:123": (None, "bad_format"),
        }
        for code, expected in cases.items():
            self.assertEqual(resolve_term(code, self.ontology), expected, code)

    def test_resolve_term_stops_on_a_loop(self):
        looping = {"valid_ids": set(), "alt_to_main": {},
                   "obsolete": {"HP:0000010": "HP:0000011", "HP:0000011": "HP:0000010"}}
        self.assertEqual(resolve_term("HP:0000010", looping), (None, "unknown"))

    def test_read_present_terms_ignores_excluded(self):
        table = pd.DataFrame({"hpo_id": ["HP:0000003", "HP:0000004", "HP:0000001"],
                              "excluded": ["False", "true", False]})
        self.assertEqual(read_present_terms(table), ["HP:0000003", "HP:0000001"])

    def test_read_present_terms_empty_table(self):
        empty = pd.DataFrame({"hpo_id": [], "excluded": []})
        self.assertEqual(read_present_terms(empty), [])

    def test_prepare_patient_terms_report(self):
        table = pd.DataFrame({
            "hpo_id": ["HP:0000003", "HP:0000009", "HP:0000002", "HP:0000006", "junk"],
            "excluded": ["False"] * 5})
        terms, report = prepare_patient_terms(table, self.ontology)
        # 0000009 becomes 0000002 and 0000002 is already there -> one duplicate removed
        self.assertEqual(terms, ["HP:0000002", "HP:0000003"])
        self.assertEqual(report["duplicates_removed"], 1)
        self.assertEqual(report["status_counts"]["alt_id_replaced"], 1)
        self.assertEqual(report["status_counts"]["obsolete_no_replacement"], 1)
        self.assertEqual(report["status_counts"]["bad_format"], 1)
        self.assertEqual(sorted(report["dropped"]), ["HP:0000006", "junk"])
        self.assertEqual(report["hpo_version"], "hp/releases/2099-01-01")


class TestPhenotypeScoring(unittest.TestCase):
    def setUp(self):
        self.parents = {"1": set(), "2": {"1"}, "3": {"2"}, "4": {"1"}}
        self.ancestors = phenotype_ic_similarity.build_ancestors(self.parents)
        self.mapping = {"G1": {"1", "2", "3"}, "G2": {"1", "4"}, "G3": {"1"}}
        self.ic = phenotype_ic_similarity.compute_information_content(self.mapping)

    def test_load_term_parents_reads_is_a_lines(self):
        with tempfile.TemporaryDirectory() as folder:
            path = write(folder, "hp.obo", TOY_OBO)
            parents = phenotype_ic_similarity.load_term_parents(path)
        self.assertEqual(parents["HP:0000003"], {"HP:0000002"})
        self.assertEqual(parents["HP:0000001"], set())

    def test_ancestors_include_the_term_itself(self):
        self.assertEqual(self.ancestors["3"], frozenset({"1", "2", "3"}))
        self.assertEqual(self.ancestors["1"], frozenset({"1"}))

    def test_information_content(self):
        self.assertAlmostEqual(self.ic["1"], 0.0)                       # every gene has it
        self.assertAlmostEqual(self.ic["3"], math.log(3))               # 1 of 3 genes

    def test_simgic_and_none_case(self):
        self.assertAlmostEqual(phenotype_ic_similarity.simgic({"3"}, {"1", "2", "3"}, self.ic), 0.5)
        self.assertIsNone(phenotype_ic_similarity.simgic({"1"}, {"1"}, self.ic))   # no information at all

    def test_resnik_uses_most_specific_ancestor_the_gene_has(self):
        # patient has term 3; G1 has term 3 itself, G2 only the root
        self.assertAlmostEqual(
            phenotype_ic_similarity.resnik_best_match(["3"], {"1", "2", "3"}, self.ancestors, self.ic),
            math.log(3))
        self.assertAlmostEqual(
            phenotype_ic_similarity.resnik_best_match(["3"], {"1", "4"}, self.ancestors, self.ic), 0.0)

    def test_resnik_without_patient_terms_is_none(self):
        self.assertIsNone(phenotype_ic_similarity.resnik_best_match([], {"1"}, self.ancestors, self.ic))

    def test_resnik_pvalue_range_and_fixed_seed(self):
        # tiny world: the pool is {1, 2, 3, 4}; patient has 1 term
        observed = {"G1": phenotype_ic_similarity.resnik_best_match(["3"], self.mapping["G1"], self.ancestors, self.ic)}
        first = phenotype_ic_similarity.resnik_pvalues(
            ["3"], ["G1"], self.mapping, self.ancestors, self.ic, observed, n_random=200)
        second = phenotype_ic_similarity.resnik_pvalues(
            ["3"], ["G1"], self.mapping, self.ancestors, self.ic, observed, n_random=200)
        self.assertEqual(first, second)                      # same seed, same result
        self.assertTrue(1 / 201 <= first["G1"] <= 1.0)       # never 0, never above 1

    def test_resnik_pvalue_is_one_when_nothing_is_shared(self):
        # observed score 0 -> every random set scores >= 0 -> p = 1
        p = phenotype_ic_similarity.resnik_pvalues(
            ["3"], ["G3"], self.mapping, self.ancestors, self.ic, {"G3": 0.0}, n_random=50)
        self.assertEqual(p["G3"], 1.0)

    def test_resnik_pvalue_empty_without_patient_terms(self):
        self.assertEqual(phenotype_ic_similarity.resnik_pvalues(
            [], ["G1"], self.mapping, self.ancestors, self.ic, {"G1": 1.0}), {})

    def test_percentile_ties_and_extremes(self):
        values = pd.Series({"a": 0.5, "b": 0.0, "c": 0.0})
        result = phenotype_ic_similarity.percentile_of_best(values)
        self.assertAlmostEqual(result["a"], 2 / 3)        # beats 2 of 3 genes
        self.assertEqual(result["b"], 0.0)
        self.assertEqual(result["c"], 0.0)

    def test_score_all_genes(self):
        table = phenotype_ic_similarity.score_all_genes(["3"], self.mapping, self.ancestors, self.ic)
        self.assertEqual(len(table), 3)
        self.assertAlmostEqual(table.loc["G1", "jaccard"], 1 / 3)
        self.assertAlmostEqual(table.loc["G1", "hpo_simgic"], 0.5)
        self.assertAlmostEqual(table.loc["G1", "hpo_percentile"], 2 / 3)
        self.assertEqual(table.loc["G2", "hpo_resnik"], 0.0)

    def test_resnik_norm_is_resnik_divided_by_ln_of_gene_count(self):
        table = phenotype_ic_similarity.score_all_genes(["3"], self.mapping, self.ancestors, self.ic)
        # G1 has term 3 itself: Resnik = ln(3) = the highest IC possible with 3 genes -> 1.0
        self.assertAlmostEqual(table.loc["G1", "hpo_resnik_norm"], 1.0)
        self.assertEqual(table.loc["G2", "hpo_resnik_norm"], 0.0)
        for gene in table.index:
            self.assertAlmostEqual(table.loc[gene, "hpo_resnik_norm"],
                                   table.loc[gene, "hpo_resnik"] / math.log(3))

    def test_resnik_norm_stays_between_0_and_1(self):
        table = phenotype_ic_similarity.score_all_genes(["3", "4"], self.mapping, self.ancestors, self.ic)
        self.assertTrue(table["hpo_resnik_norm"].between(0, 1).all())

    def test_resnik_norm_is_na_when_there_is_only_one_gene(self):
        mapping = {"G1": {"1", "2", "3"}}
        ic = phenotype_ic_similarity.compute_information_content(mapping)
        table = phenotype_ic_similarity.score_all_genes(["3"], mapping, self.ancestors, ic)
        self.assertTrue(table["hpo_resnik_norm"].isna().all())

    def test_score_all_genes_without_patient_terms_is_empty(self):
        self.assertEqual(len(phenotype_ic_similarity.score_all_genes([], self.mapping, self.ancestors, self.ic)), 0)


class TestPhenotypeAnalysis(unittest.TestCase):
    def setUp(self):
        self.mapping = {"GENEA": frozenset({"HP:0000001", "HP:0000002", "HP:0000003"}),
                        "GENEB": frozenset({"HP:0000001", "HP:0000004"})}
        self.annotated = pd.DataFrame({
            "sample_id": ["S1"] * 4,
            "variant_key": ["v1", "v2", "v3", "v4"],
            "gene": ["GENEA", "genea ", None, "UNKNOWN"]})

    def test_one_row_per_variant_and_na_is_not_zero(self):
        table = phenotype_analysis.calculate_hpo_similarity(
            self.annotated, ["HP:0000003"], self.mapping, "v-test")
        self.assertEqual(len(table), 4)
        self.assertEqual(list(table.columns), phenotype_analysis.OUTPUT_COLUMNS)
        self.assertEqual(list(table["hpo_status"]), ["ok", "ok", "no_gene", "gene_not_in_hpo"])
        self.assertEqual(list(table["hpo_missing_flag"]), [False, False, True, True])
        self.assertTrue(table.loc[2:, "hpo_similarity"].isna().all())     # NA, not 0
        self.assertAlmostEqual(table.loc[0, "hpo_similarity"], 1 / 3)
        self.assertEqual(table.loc[0, "hpo_similarity"], table.loc[1, "hpo_similarity"])  # same gene, same score
        self.assertEqual(set(table["hpo_version"]), {"v-test"})

    def test_extra_scores_are_filled_only_for_ok_rows(self):
        ancestors = phenotype_ic_similarity.build_ancestors(
            {"HP:0000001": set(), "HP:0000002": {"HP:0000001"},
             "HP:0000003": {"HP:0000002"}, "HP:0000004": {"HP:0000001"}})
        ic = phenotype_ic_similarity.compute_information_content(self.mapping)
        gene_scores = phenotype_ic_similarity.score_all_genes(["HP:0000003"], self.mapping, ancestors, ic)
        gene_scores["hpo_resnik_pvalue"] = 0.5            # in the real run the p-values are added in run_phenotype_analysis
        table = phenotype_analysis.calculate_hpo_similarity(
            self.annotated, ["HP:0000003"], self.mapping, gene_scores=gene_scores)
        for column in phenotype_analysis.EXTRA_SCORE_COLUMNS:
            self.assertTrue(table.loc[:1, column].notna().all(), column)
            self.assertTrue(table.loc[2:, column].isna().all(), column)

    def test_without_gene_scores_the_main_score_still_works(self):
        table = phenotype_analysis.calculate_hpo_similarity(self.annotated, ["HP:0000003"], self.mapping)
        self.assertTrue(table["hpo_resnik"].isna().all())
        self.assertAlmostEqual(table.loc[0, "hpo_similarity"], 1 / 3)

    def test_patient_without_terms_gives_all_na(self):
        table = phenotype_analysis.calculate_hpo_similarity(self.annotated, [], self.mapping)
        self.assertEqual(set(table["hpo_status"]), {"no_patient_hpo"})
        self.assertTrue(table["hpo_similarity"].isna().all())
        self.assertTrue(table["hpo_missing_flag"].all())

    def test_input_errors_are_clear(self):
        no_gene_column = self.annotated.drop(columns=["gene"])
        with self.assertRaises(ValueError):
            phenotype_analysis.calculate_hpo_similarity(no_gene_column, ["HP:0000003"], self.mapping)
        with self.assertRaises(ValueError):
            phenotype_analysis.calculate_hpo_similarity(self.annotated.iloc[0:0], ["HP:0000003"], self.mapping)
        two_samples = self.annotated.copy()
        two_samples.loc[0, "sample_id"] = "S2"
        with self.assertRaises(ValueError):
            phenotype_analysis.calculate_hpo_similarity(two_samples, ["HP:0000003"], self.mapping)

    def _make_files(self, folder):
        self.annotated.to_csv(Path(folder) / "annotated.csv", index=False)
        write(folder, "phenotypes.csv", PATIENT_CSV)
        write(folder, "genes.txt", TOY_GENE_FILE)
        write(folder, "hp.obo", TOY_OBO)
        return dict(annotated_path=Path(folder) / "annotated.csv",
                    phenotypes_path=Path(folder) / "phenotypes.csv",
                    gene_file=Path(folder) / "genes.txt",
                    obo_path=Path(folder) / "hp.obo",
                    output_path=Path(folder) / "out" / "hpo_similarity.csv")

    def test_end_to_end_writes_table_and_provenance(self):
        with tempfile.TemporaryDirectory() as folder:
            paths = self._make_files(folder)
            table = phenotype_analysis.run_phenotype_analysis(**paths)
            saved = pd.read_csv(paths["output_path"])
            provenance = json.loads((Path(folder) / "out" / "hpo_similarity_provenance.json").read_text())
        self.assertEqual(len(saved), 4)
        self.assertEqual(list(saved.columns), phenotype_analysis.OUTPUT_COLUMNS)
        self.assertEqual(provenance["hpo_ontology_version"], "hp/releases/2099-01-01")
        self.assertEqual(provenance["n_genes_compared"], 3)
        self.assertIsNone(provenance["ic_scores_error"])
        self.assertAlmostEqual(table.loc[0, "hpo_similarity"], 1 / 3)     # excluded 0000004 was ignored

    def test_end_to_end_survives_failing_extra_scores(self):
        with tempfile.TemporaryDirectory() as folder:
            paths = self._make_files(folder)
            with mock.patch.object(phenotype_analysis, "score_all_genes",
                                   side_effect=RuntimeError("boom")):
                table = phenotype_analysis.run_phenotype_analysis(**paths)
            provenance = json.loads((Path(folder) / "out" / "hpo_similarity_provenance.json").read_text())
        self.assertTrue(table["hpo_resnik"].isna().all())
        self.assertAlmostEqual(table.loc[0, "hpo_similarity"], 1 / 3)
        self.assertIn("boom", provenance["ic_scores_error"])

    def test_missing_annotated_file_gives_clear_error(self):
        with tempfile.TemporaryDirectory() as folder:
            paths = self._make_files(folder)
            paths["annotated_path"] = Path(folder) / "nope.csv"
            with self.assertRaises(FileNotFoundError):
                phenotype_analysis.run_phenotype_analysis(**paths)


class TestDiseaseColumns(unittest.TestCase):
    # The disease columns are extra information (genes_to_disease.txt). No score uses them.
    def setUp(self):
        self.mapping = {"GENEA": frozenset({"HP:0000001", "HP:0000002", "HP:0000003"})}
        self.annotated = pd.DataFrame({
            "sample_id": ["S1"] * 3,
            "variant_key": ["v1", "v2", "v3"],
            "gene": ["GENEA", "GENEC", None]})

    def test_load_gene_disease_mapping(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "genes_to_disease.txt"
            path.write_text(
                "ncbi_gene_id\tgene_symbol\tassociation_type\tdisease_id\tsource\n"
                "NCBIGene:1\tgenea\tMENDELIAN\tOMIM:2\tx\n"
                "NCBIGene:1\tGENEA\tMENDELIAN\tOMIM:1\tx\n"
                "NCBIGene:1\tGENEA\tMENDELIAN\tOMIM:1\tx\n"      # same link twice
                "NCBIGene:3\tGENEC\tUNKNOWN\tORPHA:9\tx\n",
                encoding="utf-8")
            result = load_gene_disease_mapping(path)
        self.assertEqual(result["GENEA"], ["OMIM:1", "OMIM:2"])   # upper case, sorted, no duplicate
        self.assertEqual(result["GENEC"], ["ORPHA:9"])

    def test_disease_columns_filled_also_when_hpo_score_is_na(self):
        # GENEC has no HPO terms (score NA) but it has a disease record: we still show the disease
        disease_mapping = {"GENEA": ["OMIM:1", "OMIM:2"], "GENEC": ["ORPHA:9"]}
        table = phenotype_analysis.calculate_hpo_similarity(
            self.annotated, ["HP:0000003"], self.mapping, "v-test", disease_mapping=disease_mapping)
        self.assertEqual(list(table["hpo_disease_count"]), [2, 1, pd.NA])
        self.assertEqual(table.loc[0, "hpo_diseases"], "OMIM:1;OMIM:2")
        self.assertEqual(list(table["hpo_status"]), ["ok", "gene_not_in_hpo", "no_gene"])
        self.assertTrue(pd.isna(table.loc[1, "hpo_similarity"]))     # the score stays NA

    def test_without_disease_file_the_columns_are_na_not_zero(self):
        table = phenotype_analysis.calculate_hpo_similarity(
            self.annotated, ["HP:0000003"], self.mapping, "v-test")
        self.assertTrue(table["hpo_disease_count"].isna().all())
        self.assertTrue(table["hpo_diseases"].isna().all())
        self.assertTrue(table["hpo_disease_names"].isna().all())

    def test_load_disease_names_skips_hash_lines(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "phenotype.hpoa"
            path.write_text(
                "#description: test\n#version: x\n"
                "database_id\tdisease_name\tqualifier\thpo_id\n"
                "OMIM:1\tFirst disease\t\tHP:0000001\n"
                "OMIM:1\tFirst disease\t\tHP:0000002\n"        # same disease, other term
                "ORPHA:9\tSecond disease\t\tHP:0000001\n",
                encoding="utf-8")
            names = load_disease_names(path)
        self.assertEqual(names, {"OMIM:1": "First disease", "ORPHA:9": "Second disease"})

    def test_disease_names_column_keeps_code_without_name(self):
        disease_mapping = {"GENEA": ["OMIM:1", "OMIM:2"], "GENEC": ["ORPHA:9"]}
        table = phenotype_analysis.calculate_hpo_similarity(
            self.annotated, ["HP:0000003"], self.mapping, "v-test",
            disease_mapping=disease_mapping, disease_names={"OMIM:1": "First disease", "ORPHA:9": "Second"})
        self.assertEqual(table.loc[0, "hpo_disease_names"], "First disease; OMIM:2")   # no name -> code
        self.assertEqual(table.loc[1, "hpo_disease_names"], "Second")
        self.assertTrue(pd.isna(table.loc[2, "hpo_disease_names"]))                    # no gene -> NA

    def test_same_disease_name_is_written_once(self):
        table = phenotype_analysis.calculate_hpo_similarity(
            self.annotated, ["HP:0000003"], self.mapping, "v-test",
            disease_mapping={"GENEA": ["OMIM:1", "ORPHA:1"]},
            disease_names={"OMIM:1": "Same syndrome", "ORPHA:1": "Same syndrome"})
        self.assertEqual(table.loc[0, "hpo_disease_names"], "Same syndrome")
        self.assertEqual(table.loc[0, "hpo_disease_count"], 2)                         # the codes are still counted


class TestPhenotypeStep(unittest.TestCase):
    # run_phenotype_step() is what main.py calls: it must never raise.
    def _paths(self, folder):
        helper = TestPhenotypeAnalysis()
        helper.setUp()
        return helper._make_files(folder)

    def _run(self, paths):
        buffer = io.StringIO()
        with contextlib.redirect_stdout(buffer):
            result = phenotype_analysis.run_phenotype_step(**paths)
        return result, buffer.getvalue()

    def test_success_returns_table_and_no_message(self):
        with tempfile.TemporaryDirectory() as folder:
            (table, message), _ = self._run(self._paths(folder))
        self.assertIsNone(message)
        self.assertEqual(len(table), 4)

    def test_missing_file_is_skipped_not_raised(self):
        with tempfile.TemporaryDirectory() as folder:
            paths = self._paths(folder)
            paths["annotated_path"] = Path(folder) / "nope.csv"
            (table, message), printed = self._run(paths)
        self.assertIsNone(table)
        self.assertTrue(message.startswith("SKIPPED (file missing)"))
        self.assertIn("treated as NA", printed)

    def test_wrong_input_is_skipped_not_raised(self):
        with tempfile.TemporaryDirectory() as folder:
            paths = self._paths(folder)
            pd.DataFrame({"sample_id": ["A", "B"], "variant_key": ["x", "y"],
                          "gene": ["GENEA", "GENEB"]}).to_csv(paths["annotated_path"], index=False)
            (table, message), _ = self._run(paths)
        self.assertIsNone(table)
        self.assertTrue(message.startswith("SKIPPED (input problem)"))

    def test_unexpected_error_is_reported_not_raised(self):
        with tempfile.TemporaryDirectory() as folder:
            paths = self._paths(folder)
            with mock.patch.object(phenotype_analysis, "calculate_hpo_similarity",
                                   side_effect=KeyError("boom")):
                (table, message), _ = self._run(paths)
        self.assertIsNone(table)
        self.assertTrue(message.startswith("FAILED (KeyError)"))

    def test_old_output_file_is_warned_about(self):
        with tempfile.TemporaryDirectory() as folder:
            paths = self._paths(folder)
            paths["output_path"].parent.mkdir(parents=True, exist_ok=True)
            paths["output_path"].write_text("old", encoding="utf-8")
            paths["annotated_path"] = Path(folder) / "nope.csv"
            _, printed = self._run(paths)
        self.assertIn("OLD hpo_similarity.csv", printed)


if __name__ == "__main__":
    unittest.main()


class TestHpoDownload(unittest.TestCase):
    # No real internet in tests: urlretrieve is replaced by a fake.
    def test_existing_files_are_not_downloaded_again(self):
        with tempfile.TemporaryDirectory() as folder:
            for name in phenotype_analysis.HPO_FILES:
                (Path(folder) / name).write_text("x", encoding="utf-8")
            with mock.patch("urllib.request.urlretrieve") as fake:
                with contextlib.redirect_stdout(io.StringIO()):
                    phenotype_analysis.download_missing_hpo_files(folder)
            fake.assert_not_called()

    def test_failed_download_leaves_no_file(self):
        with tempfile.TemporaryDirectory() as folder:
            with mock.patch("urllib.request.urlretrieve", side_effect=OSError("no internet")):
                with contextlib.redirect_stdout(io.StringIO()):
                    phenotype_analysis.download_missing_hpo_files(folder)
            self.assertEqual(list(Path(folder).iterdir()), [])       # no half file, no .part file
