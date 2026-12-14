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
- The next modules (scoring, ranking) will be called from here.
"""

from modules import data_loader, variant_filter

# ---- Settings ----
RUN_TEST_DATA = True                 # Steps 2-5: Phenopacket Store test data
RUN_EGA = True                       # Steps 6-7: EGA data
N_CONTROLS = data_loader.N_CONTROLS  # Number of control variants (0 = no controls file)
SEED = data_loader.SEED              # Fixed random seed for control selection
RUN_FILTER = True                    # Step 9: variant filtering (test data: seconds)
FILTER_EGA = False                   # Step 9 for EGA: takes hours, needs EGA files


def section(title):
    print("\n" + "=" * 70)
    print(title)
    print("=" * 70)


def main():
    paths = data_loader.get_paths()

    section("Step 1 - Project folders and .gitignore")
    data_loader.setup_project(paths)

    if RUN_TEST_DATA:
        section("Steps 2-5 - Test data (Phenopacket Store, GRCh38)")
        data_loader.prepare_test_data(paths, n_controls=N_CONTROLS, seed=SEED)

    if RUN_EGA:
        section("Step 6 - EGA gVCF and Phenopacket (GRCh37)")
        ega = data_loader.process_ega(paths)

        section("Step 7 - Spiked-in causative variant check")
        data_loader.check_ega_truth(ega, paths)

    section("Step 8 - Output files")
    data_loader.check_outputs(paths)

    if RUN_FILTER:
        section("Step 9 - Variant filtering (VEP, gnomAD, ClinVar)")
        variant_filter.run_settings(run_test=RUN_TEST_DATA, run_ega=FILTER_EGA)


if __name__ == "__main__":
    main()