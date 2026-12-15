"""Entry point of the pipeline.

Usage (run from the project root)
    python main.py

Notes
-----
- Steps: 1 folders/.gitignore, 2-5 test data (GRCh38), 6 EGA files (GRCh37),
  7 spiked-in variant check, 8 output check, 9 variant filtering
  (last step of Module 1).
- Change the settings below to switch parts on or off (no command-line options).
- Output CSV files are written to data/processed/ (test data) and
  data/processed/ega/ (EGA, never pushed to GitHub).
- To read the EGA files from another folder, set the EGA_DIR environment variable.
- If the EGA files are not on this computer, steps 6 and 7 are skipped.
- Step 9 needs internet access (Ensembl VEP, gnomAD, ClinVar). The EGA filtering
  sends a large number of variants to VEP and takes hours, so it is switched off by default
  (FILTER_EGA).
- Step 9 for the test data only runs together with RUN_TEST_DATA (the switches are shared).
- Step 10 (Module 2): annotation of candidate_variants.csv with Ensembl VEP,
  gnomAD and ClinVar -> annotated_variants.csv (+ _provenance.json) in the same
  folder. The EGA candidates are read from data/processed/ega/ and the output
  stays there (never pushed to GitHub). Skipped if the candidate file is missing.
- Step 11 (Module 3): HPO phenotype similarity of every annotated variant ->
  hpo_similarity.csv (+ _provenance.json) in the same folder. Needs data/raw/hp.obo and
  data/raw/phenotype_to_genes.txt (public HPO files, see docs/phenotype_similarity.md).
  The test patient only checks that the pipeline runs; it is not project data.
  The EGA input and output stay in data/processed/ega/ (never stored in GitHub).
  If an HPO file is missing the step is skipped and the pipeline continues.
- The next modules (scoring, ranking) will be called from here.
"""

from modules import data_loader, variant_filter
from modules import variant_annotation  # Module 2
from modules import phenotype_analysis  # Module 3
from modules import scoring  # Module 4
import os

# ---- Settings ----
RUN_TEST_DATA = True                 # Steps 2-5: Phenopacket Store test data
RUN_EGA = True                       # Steps 6-7: EGA data
N_CONTROLS = data_loader.N_CONTROLS  # Number of control variants (0 = no controls file)
SEED = data_loader.SEED              # Fixed random seed for control selection
RUN_FILTER = True                    # Step 9: variant filtering (test data: seconds)
FILTER_EGA = False                   # Step 9 for EGA: takes hours, needs EGA files
RUN_ANNOTATION = True                # Step 10 (Module 2): annotate candidate variants
ANNOTATE_EGA = True                  # Step 10 for EGA: needs data/processed/ega/candidate_variants.csv
RUN_HPO = True                       # Step 11 (Module 3): HPO phenotype similarity
HPO_EGA = True                       # Step 11 for EGA: needs data/processed/ega/annotated_variants.csv
HPO_DOWNLOAD = True                  # Step 11: download missing public HPO files (fixed release, about 60 MB, once)
RUN_SCORING = True                   # Step 12 (Module 4): weighted score and ranking

def section(title):
    print("\n" + "=" * 70)
    print(title)
    print("=" * 70)


def main():
    paths = data_loader.get_paths()

    section("Step 1 - Module 1: Project folders and .gitignore")
    data_loader.setup_project(paths)

    if RUN_TEST_DATA:
        section("Steps 2-5 - Module 1: Test data (Phenopacket Store, GRCh38)")
        data_loader.prepare_test_data(paths, n_controls=N_CONTROLS, seed=SEED)

    if RUN_EGA:
        section("Step 6 - Module 1: EGA gVCF and Phenopacket (GRCh37)")
        ega = data_loader.process_ega(paths)

        section("Step 7 - Module 1: Spiked-in causative variant check")
        data_loader.check_ega_truth(ega, paths)

    section("Step 8 - Module 1: Output files")
    data_loader.check_outputs(paths)

    if RUN_FILTER:
        section("Step 9 - Module 1: Variant filtering (VEP, gnomAD, ClinVar)")
        variant_filter.run_settings(run_test=RUN_TEST_DATA, run_ega=FILTER_EGA)

    if RUN_ANNOTATION:
        section("Step 10 - Module 2: variant annotation (VEP, gnomAD, ClinVar)")
        variant_annotation.run_settings(run_test=RUN_TEST_DATA, run_ega=ANNOTATE_EGA)

    if RUN_HPO:
        section("Step 11 - Module 3: HPO phenotype similarity")
        phenotype_analysis.run_settings(run_test=RUN_TEST_DATA, run_ega=HPO_EGA, download_hpo=HPO_DOWNLOAD)

    if RUN_SCORING:
        section("Step 12 - Module 4: weighted score and ranking")
        jobs = []
        
        if RUN_TEST_DATA:
            jobs.append(("Test data (pipeline check only)", "data/processed"))
            
        if HPO_EGA:
            jobs.append(("EGA data", "data/processed/ega"))  
        for label, folder in jobs:
            annotated = os.path.join(folder, "annotated_variants.csv")
            if not os.path.exists(annotated):
                print(label + ": skipped (" + annotated + " not found)")
                continue
            print("--- " + label + " ---")
            scoring.run_scoring_pipeline(
                annotated_csv_path=annotated,
                hpo_similarity_csv_path=os.path.join(folder, "hpo_similarity.csv"),
                output_csv_path=os.path.join(folder, "ranked_variants.csv"),
            )


if __name__ == "__main__":
    main()
