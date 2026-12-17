"""Run main.py once per EGA case (run from the project root).

    python run_cases.py --init    write one config template per case (never overwrites)
    python run_cases.py           run every case that is not finished yet

How it works
- main.py reads its EGA case from the config file named in the EGA_CONFIG
  environment variable. This script sets it for every case.
- main.py always writes to data/processed/ega/. After a successful run that
  folder is MOVED to data/processed/ega_runs/<case>_<role>/, so the next case
  starts clean and nothing is overwritten.
- Finished cases (folder exists in ega_runs/) are skipped, so the script can be
  started again after an error or an interrupted night run.
- Config files hold the answer key (copy it by hand from the dataset
  documentation, do not derive it from the data). They stay in
  data/raw/ega/configs/ (ignored by git). Add this line to .gitignore:
      data/processed/ega_runs/
- Before the first run set FILTER_EGA = True in main.py, otherwise there is no
  candidate_variants.csv and the later steps are skipped.
"""
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

CASES = {"case1": "IC", "case2": "IC","case3": "IC"}
# case4_IC was run before: move data/processed/ega to data/processed/ega_runs/case4_IC by hand

CONFIG_DIR = Path("data/raw/ega/configs")
RUNS_DIR = Path("data/processed/ega_runs")
EGA_OUT = Path("data/processed/ega")
PLACEHOLDER = "FILL_ME"


def template(case, role):
    return {
        "case": case,
        "role": role,
        "chromosomes": [PLACEHOLDER],        # chromosome(s) of the gVCF files to load
        "truth": {
            "gene": PLACEHOLDER,
            "chromosome": PLACEHOLDER,
            "position": None,
            "reference_allele": PLACEHOLDER,
            "alternate_allele": PLACEHOLDER,
            "genome_assembly": "GRCh37",
            "genotype": PLACEHOLDER,          # e.g. 1/1 or 0/1
        },
    }


def init_configs():
    CONFIG_DIR.mkdir(parents=True, exist_ok=True)
    for case, role in CASES.items():
        path = CONFIG_DIR / (case + "_" + role + ".json")
        if path.exists():
            print("exists, kept:", path)
            continue
        path.write_text(json.dumps(template(case, role), indent=2) + "\n", encoding="utf-8")
        print("written:", path)
    print("\nNow fill in the answer key (gene, chromosome, position, ref, alt, genotype)")
    print("from the dataset documentation, then run: python run_cases.py")


def config_is_ready(path):
    # True only if the file exists and no placeholder / empty value is left
    if not path.exists():
        return False, "config file missing (run --init)"
    config = json.loads(path.read_text(encoding="utf-8"))
    values = list(config.get("chromosomes") or []) + list(config["truth"].values())
    if any(v is None or v == PLACEHOLDER for v in values):
        return False, "answer key not filled in yet"
    return True, "ok"


def run_all():
    main_text = Path("main.py").read_text(encoding="utf-8")
    if "FILTER_EGA = False" in main_text:
        print("Set FILTER_EGA = True in main.py first.")
        return 1
    if EGA_OUT.exists() and any(EGA_OUT.iterdir()):
        print(str(EGA_OUT) + " is not empty. Move it to " + str(RUNS_DIR) +
              "/<case>_<role> first (e.g. the finished case4_IC run).")
        return 1

    RUNS_DIR.mkdir(parents=True, exist_ok=True)
    for case, role in CASES.items():
        name = case + "_" + role
        target = RUNS_DIR / name
        if target.exists():
            print("skip (already done):", name)
            continue
        config_path = CONFIG_DIR / (name + ".json")
        ready, why = config_is_ready(config_path)
        if not ready:
            print("skip", name, "-", why)
            continue

        print("\n=== running", name)
        env = dict(os.environ, EGA_CONFIG=str(config_path.resolve()))
        result = subprocess.run([sys.executable, "main.py"], env=env)
        finished = result.returncode == 0 and (EGA_OUT / "candidate_variants.csv").exists()
        if not finished:
            print("FAILED or incomplete:", name, "- output left in", EGA_OUT,
                  "(fix the problem, then move or delete it before the next run)")
            return 1
        shutil.move(str(EGA_OUT), str(target))
        print("saved to", target)
    return 0


if __name__ == "__main__":
    if "--init" in sys.argv:
        init_configs()
    else:
        sys.exit(run_all())
