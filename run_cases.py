"""Run main.py once per EGA case (run from the project root).

    python run_cases.py --init    write one config template per case (never overwrites)
    python run_cases.py           run every case that is not finished yet

How it works
- main.py reads its EGA case from the config file named in the EGA_CONFIG
  environment variable. This script sets it for every case.
- main.py always writes to data/processed/ega/. After a successful run that
  folder is MOVED to data/processed/ega_runs/<case>_<role>/, so the next case
  starts clean and nothing is overwritten.
- If data/processed/ega is not empty at the start, it is the result of the
  earlier manual case4 run and is moved ONCE to ega_runs/case4_IC.
- Safety marker: ega_runs/.current_run is written before a case starts and
  removed after a successful move. If it still exists at the next start, the
  last run failed or was interrupted. The script then stops, because the
  leftover data/processed/ega must not be mistaken for case4.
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

CASES = {"case1": "IC", "case2": "IC"}

CONFIG_DIR = Path("data/raw/ega/configs")
RUNS_DIR = Path("data/processed/ega_runs")
EGA_OUT = Path("data/processed/ega")
MARKER = RUNS_DIR / ".current_run"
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


def ega_out_has_files():
    return EGA_OUT.exists() and any(EGA_OUT.iterdir())


def run_all():
    main_text = Path("main.py").read_text(encoding="utf-8")
    if "FILTER_EGA = False" in main_text:
        print("Set FILTER_EGA = True in main.py first.")
        return 1

    RUNS_DIR.mkdir(parents=True, exist_ok=True)

    # A marker left from an earlier run means that run failed or was interrupted.
    # The leftover output in data/processed/ega belongs to that case, NOT to case4.
    if MARKER.exists():
        last = MARKER.read_text(encoding="utf-8").strip()
        print("The last run (" + last + ") did not finish.")
        print("Check " + str(EGA_OUT) + ": it holds the incomplete output of " + last + ".")
        print("Delete that folder's contents and the file " + str(MARKER) +
              ", then run again. (Finished cases are skipped.)")
        return 1

    # data/processed/ega is not empty and there is no marker: this is the manual case4 run
    if ega_out_has_files():
        case4 = RUNS_DIR / "case4_IC"
        if case4.exists():
            print(str(EGA_OUT) + " is not empty and " + str(case4) +
                  " already exists. Check by hand which one to keep.")
            return 1
        shutil.move(str(EGA_OUT), str(case4))
        print("moved existing EGA output to", case4)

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
        MARKER.write_text(name + "\n", encoding="utf-8")
        env = dict(os.environ, EGA_CONFIG=str(config_path.resolve()))
        result = subprocess.run([sys.executable, "main.py"], env=env)
        finished = result.returncode == 0 and (EGA_OUT / "candidate_variants.csv").exists()
        if not finished:
            print("FAILED or incomplete:", name, "- output left in", EGA_OUT,
                  "(fix the problem, delete that folder's contents and " + str(MARKER) +
                  ", then run again)")
            return 1
        shutil.move(str(EGA_OUT), str(target))
        MARKER.unlink()
        print("saved to", target)
    return 0


if __name__ == "__main__":
    if "--init" in sys.argv:
        init_configs()
    else:
        sys.exit(run_all())