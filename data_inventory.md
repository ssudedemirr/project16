# Data Inventory

Versions and limitations of the datasets. Why these cases were chosen is explained in `docs/case_selection.md`. Detailed counts and case information for the EGA data are in the project report, not in this repository.

## 1. Test Patient (Phenopacket Store)

* **Case ID:** `PMID_37947183_Family_F4_individual_P5`
* **Phenopacket Store release:** `all_phenopackets.zip` from the "latest" release (release tag not recorded); file date 2026-12-11; SHA-256: `d0c70005bb09b87035087516252b6b539fbc0415be7c664b73c9cde7eedf205a` (printed by `main.py`)
* **HPO terms:** 95 (20 present, 75 excluded)
* **Causal variants:** 2 (gene: CRELD1)

## 2. Test VCF Files (SYNTHETIC FILES, Not Real Sequencing Data)

* `test_causal_only.vcf`: 2 variants → parser testing only
* `test_with_controls.vcf`: causal variants + 5 controls → parser and initial ranking tests
* `test_controls_list.csv`: list of the 5 control variants (marks which rows are controls)
* **Genome build:** GRCh38
* Built from variants reported in public Phenopacket Store records; no real sequencing data.
* Controls are disease-reported variants, not common population variants.

## 3. EGA Data (Controlled Access, NOT in the Repository)

* **Dataset accession:** `EGAD00001008392` (synthetic dataset: public HapMap / Platinum background + spiked-in causative variants)
* **Content used:** one index case: a gVCF file (one chromosome) and a Phenopacket
* **Genome build:** GRCh37
* **Answer key:** one spiked-in causal variant, taken from the dataset documentation and saved locally as `data/processed/ega/reported_variants.csv`
* **Sample match:** checked against the dataset documentation
* **FILTER column:** no record is marked PASS; all have FILTER `.` (missing, not failed). Therefore `filter_pass == False` must not be used to drop rows.
* Counts, gene region analysis and further details: see the report.

### Data Handling and Limitations

* The EGA analysis is restricted to one chromosome of one index case; it does not represent genome-wide variant analysis.
* All EGA-derived tables are saved under `data/processed/ega/` and never committed.
* The Phenopacket gene list and the answer key from the dataset documentation do not agree; the documentation is used (see `docs/case_selection.md`).
* Controlled-access data are not redistributed (see the README).
