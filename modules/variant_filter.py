
"""Module 1 (last step): reduce a large variant table to a small candidate set.

This stage does NOT rank or score. It only reduces the number of variants
with general rules and adds the annotation columns. Scoring and ranking
are done later (Module 4), on candidate_variants.csv.

The filter is deliberately conservative: a variant removed here can never
be ranked later, while extra candidates are simply scored lower.

Order (cheap -> expensive), so the slow APIs only see few variants:
  1. local: drop missing genotypes, keep only rows that carry an ALT allele
  2. Ensembl VEP -> keep protein-relevant consequences
  3. gnomAD on the survivors -> keep rare variants (AF <= MAX_AF or not in gnomAD)
  4. ClinVar on the survivors (annotation only, no filtering)

Rules:
- The answer key is NEVER used to filter. It is only used to log
  "is the answer variant still in the table?" after every step.
- FILTER is not used (all EGA records have FILTER '.', see data_inventory.md).
- gnomad_af NA (= not in gnomAD) is kept, not dropped.
- VEP failures are kept and flagged, not silently dropped.
- gnomAD failures (e.g. HTTP 429, rate limit) are retried with growing waits.
  Rows that still fail are kept and flagged, and counted in the filter
  summary (column gnomad_api_errors). The result must not depend on the
  load of the API, so check that this count is 0 before using the result.

Usage (run from the project root):
    python -m modules.variant_filter
        runs the datasets switched on in the settings below (like main.py)
    python -m modules.variant_filter INPUT.csv OUTPUT.csv [ANSWER_KEY.csv] [--force]
        runs one file by hand

Resume: if OUTPUT.csv already exists, is newer than INPUT.csv and still has
rows whose gnomAD request failed, only those rows are asked again (minutes,
not hours). The old file is saved as <name>_before_repair.csv. Use --force
(or FORCE_RERUN = True) to filter from scratch.

main.py calls run_settings() as its last step (with its own switches).

Run it with "python -m modules.variant_filter" (not "python modules/variant_filter.py")
so that it can import the other modules.

DATA RULE: EGA input -> EGA-derived output. Write it under data/processed/ega/
and never commit it.
"""

import shutil
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

from modules.api_utils import normalize_variants, variant_key
from modules.clinvar_annotation import annotate_with_clinvar
from modules.ensembl_annotation import VEP_SERVERS, annotate_with_vep
from modules import gnomad_annotation
from modules.gnomad_annotation import (GNOMAD_COLUMNS, GNOMAD_DATASETS,
                                       annotate_with_gnomad)
from modules.variant_annotation import add_missing_flags

# ---- Settings (used when no file names are given) ----
RUN_TEST_DATA = True    # CRELD1 test data (7 variants, takes seconds)
RUN_EGA = False         # EGA data (large, takes hours); skipped if the file is missing
PROJECT_DIR = Path(__file__).resolve().parents[1]
PROCESSED_DIR = PROJECT_DIR / "data" / "processed"
EGA_DIR = PROCESSED_DIR / "ega"

MAX_AF = 0.01   # keep variants with gnomAD AF <= 1 % (or absent from gnomAD)
VEP_CHUNK = 5000   # variants per VEP block (only used to print progress)
FORCE_RERUN = False      # True = never resume, always filter from scratch
GNOMAD_PAUSE = 2.0         # seconds between gnomAD requests (rate limit)
GNOMAD_RETRY_ROUNDS = 6    # extra rounds for variants whose gnomAD request failed
GNOMAD_RETRY_WAIT = 60     # seconds before retry round n = n * this value
# Only protein-relevant consequences are kept, on purpose. Intronic, UTR,
# other non-coding and synonymous variants are not in this list, so they are
# dropped (see README, Limits). The three rare splice terms at the end of the
# set (donor_region, donor_5th_base, polypyrimidine_tract) ARE kept.
KEEP_CONSEQUENCES = {
    "transcript_ablation", "splice_acceptor_variant", "splice_donor_variant",
    "stop_gained", "frameshift_variant", "stop_lost", "start_lost",
    "inframe_insertion", "inframe_deletion", "missense_variant",
    "protein_altering_variant", "splice_region_variant",
    "coding_sequence_variant",
    "splice_donor_region_variant", "splice_donor_5th_base_variant",
    "splice_polypyrimidine_tract_variant",
}


# ---------- filter steps (small functions, easy to test) ----------

def step_missing_gt(df):
    # drop rows whose genotype is missing (./.)
    if "missing_gt" not in df.columns:
        return df
    return df[~df["missing_gt"].astype(bool)]


def step_carries_alt(df):
    # genotype must contain an allele number >= 1 (0/1, 1/1, 1/2 ...)
    gt = df["genotype"].fillna("").astype(str)
    return df[gt.str.contains(r"[1-9]")]


def step_consequence(df, keep=KEEP_CONSEQUENCES):
    # rows where VEP failed are kept (and flagged later), not dropped
    failed = df["vep_status"] != "ok"
    return df[failed | df["consequence"].isin(keep)]


def step_rare(df, max_af=MAX_AF):
    # NA = not in gnomAD = rare, so NA rows are kept
    af = pd.to_numeric(df["gnomad_af"], errors="coerce")
    return df[af.isna() | (af <= max_af)]


# ---------- helpers ----------

def _answer_key_set(answer_key):
    # variant keys of the answer key (only used for logging)
    if answer_key is None or len(answer_key) == 0:
        return None
    keys = set()
    for c, p, r, a in zip(answer_key["chromosome"], answer_key["position"],
                          answer_key["reference_allele"],
                          answer_key["alternate_allele"]):
        keys.add(variant_key(str(c).replace("chr", ""), p, r, a))
    return keys


def _add(table, result):
    # join an annotation result (indexed by variant_key) to the table
    return table.merge(result, left_on="variant_key", right_index=True,
                       how="left")


def _is_api_error(status):
    # True where an annotation status says the API request failed
    return status.astype(str).str.startswith("api_error")


def _gnomad_once(table):
    # one gnomAD pass with the slower pause (restores the module setting afterwards)
    old = gnomad_annotation.PAUSE_SECONDS
    gnomad_annotation.PAUSE_SECONDS = max(old, GNOMAD_PAUSE)
    try:
        return annotate_with_gnomad(table)
    finally:
        gnomad_annotation.PAUSE_SECONDS = old


def annotate_gnomad_with_retry(table, rounds=GNOMAD_RETRY_ROUNDS,
                               wait=GNOMAD_RETRY_WAIT):
    """gnomAD annotation; variants whose request failed are asked again.

    Waits wait, 2*wait, 3*wait ... seconds before each extra round, so the
    rate limit (HTTP 429) can recover. Returns a DataFrame indexed by
    variant_key. Variants that still fail keep their api_error status.
    """
    # first pass over all variants
    result = _gnomad_once(table)
    for attempt in range(1, rounds + 1):
        # only api_error variants are asked again; wait = 60, 120, 180 ... s
        failed = result.index[_is_api_error(result["gnomad_status"])]
        if len(failed) == 0:
            break
        print(f"  gnomAD: {len(failed)} variants failed, retry {attempt}/{rounds} "
              f"in {wait * attempt} s ...", flush=True)
        time.sleep(wait * attempt)
        again = _gnomad_once(table[table["variant_key"].isin(failed)])
        result = pd.concat([result.drop(index=again.index), again])
    return result


# ---------- main function ----------

def run_filter(variants, genome_build=None, answer_key=None, max_af=MAX_AF,
               keep=KEEP_CONSEQUENCES):
    """Filter and annotate. Returns (candidates, log).

    candidates: same annotation columns as annotate_variants(), so every
                later module reads one format.
    log:        DataFrame with step, rows, variants, answer_key_present.
    """
    # split multi-allelic rows, add variant_key (chrom-pos-ref-alt) and genome_build
    table = normalize_variants(variants, genome_build)
    # answer key = logging only, it never decides which rows are kept
    answer = _answer_key_set(answer_key)
    log = []

    # one log line per step: rows, unique variants, answer variant still present?
    def record(step, **extra):
        row = {"step": step, "rows": len(table),
               "variants": table["variant_key"].nunique()}
        if answer is not None:
            row["answer_key_present"] = bool(answer & set(table["variant_key"]))
        row.update(extra)
        log.append(row)

    # baseline numbers before any filter
    record("input (multi-allelic split)")

    # step 1a (local, free): remove ./. genotypes
    table = step_missing_gt(table)
    record("genotype not missing")
    # step 1b (local, free): keep only carriers of an ALT allele
    table = step_carries_alt(table)
    record("genotype carries ALT")

    # step 2: VEP annotates each UNIQUE variant once (not once per sample),
    # in blocks of VEP_CHUNK so that progress can be printed
    print("Ensembl VEP ...")
    unique = table.drop_duplicates("variant_key")
    parts = []
    for start in range(0, len(unique), VEP_CHUNK):
        print(f"  VEP: {start}/{len(unique)}", flush=True)
        parts.append(annotate_with_vep(unique.iloc[start:start + VEP_CHUNK]))
    if not parts:                      # nothing left to annotate
        parts.append(annotate_with_vep(unique))
    table = _add(table, pd.concat(parts))
    n_failed = int((table["vep_status"] != "ok").sum())
    if n_failed:
        print(f"WARNING: VEP failed for {n_failed} rows (kept, flagged).")
    # keep protein-relevant consequences; rows where VEP failed stay (flagged)
    table = step_consequence(table, keep)
    record("VEP: protein-relevant consequence")

    # step 3: gnomAD allele frequency; failed requests (e.g. HTTP 429) are retried
    print("gnomAD ...")
    table = _add(table, annotate_gnomad_with_retry(table))
    n_gnomad_errors = int(_is_api_error(table["gnomad_status"]).sum())
    if n_gnomad_errors:
        print(f"WARNING: gnomAD still failed for {n_gnomad_errors} rows "
              "after all retries (kept, flagged). Run the same command again: only those rows are repeated.")
    # keep AF <= max_af or NA (NA = not in gnomAD = rare)
    table = step_rare(table, max_af)
    record(f"gnomAD: AF <= {max_af} or absent", gnomad_api_errors=n_gnomad_errors)

    # step 4: ClinVar is annotation only, no row is dropped here
    print("ClinVar ...")
    table = _add(table, annotate_with_clinvar(table))
    record("ClinVar added (no filtering)")

    # flag columns for missing annotation, so scoring can tell 'unknown' from 'zero'
    table = add_missing_flags(table)
    # provenance for the report: which server/dataset (per build) and when
    table["annotation_sources"] = [
        f"VEP:{VEP_SERVERS[b].split('//')[1]};gnomAD:{GNOMAD_DATASETS[b]};"
        f"ClinVar:NCBI-eutils" for b in table["genome_build"]]
    table["annotation_date"] = datetime.now(timezone.utc).strftime(
        "%Y-%m-%d %H:%M UTC")
    return table.reset_index(drop=True), pd.DataFrame(log)


def repair_file(candidate_path, answer_path=None, max_af=MAX_AF):
    """Ask gnomAD again for the rows of a candidate file that failed.

    No VEP and no ClinVar, so this takes minutes. Fills the gnomAD columns,
    applies the AF filter to the repaired rows, rewrites the candidate file
    and its filter summary. Returns the number of rows still without a
    gnomAD answer.
    """
    path = Path(candidate_path)
    df = pd.read_csv(path, dtype={"chromosome": str, "sample_id": str})
    failed = _is_api_error(df["gnomad_status"])
    print(f"{len(df)} rows, {int(failed.sum())} with a failed gnomAD request.")
    if not failed.any():
        print("Nothing to repair.")
        return 0

    # safety copy before the file is overwritten
    backup = path.with_name(path.stem + "_before_repair.csv")
    shutil.copy2(path, backup)
    print("Backup:", backup)

    # ask gnomAD only for the failed variants (each variant once)
    again = annotate_gnomad_with_retry(df[failed].drop_duplicates("variant_key"))
    for column in GNOMAD_COLUMNS:
        if column not in df.columns:
            df[column] = pd.NA
    df[GNOMAD_COLUMNS] = df[GNOMAD_COLUMNS].astype(object)   # empty columns are read as numbers
    for column in GNOMAD_COLUMNS:
        df.loc[failed, column] = df.loc[failed, "variant_key"].map(again[column])

    # rows that still have no gnomAD answer after the retries
    n_left = int(_is_api_error(df["gnomad_status"]).sum())
    n_before = len(df)
    # the AF filter could not be applied to failed rows before, so apply it now
    df = step_rare(df, max_af).reset_index(drop=True)
    df = add_missing_flags(df)
    df.to_csv(path, index=False)
    print(f"gnomAD filter on repaired rows: {n_before} -> {len(df)} rows")
    print(f"Rows still without a gnomAD answer: {n_left}")

    # keep the filter summary consistent with the repaired file
    summary_path = path.with_name(path.stem + "_filter_summary.csv")
    if summary_path.exists():
        summary = pd.read_csv(summary_path)
        answer = None
        if answer_path is not None and Path(answer_path).exists():
            answer = _answer_key_set(pd.read_csv(answer_path, dtype={"chromosome": str}))
        for i, step in enumerate(summary["step"]):
            if step.startswith("gnomAD") or step.startswith("ClinVar added"):
                summary.loc[i, "rows"] = len(df)
                summary.loc[i, "variants"] = df["variant_key"].nunique()
                if answer is not None and "answer_key_present" in summary:
                    summary.loc[i, "answer_key_present"] = bool(answer & set(df["variant_key"]))
                if step.startswith("gnomAD"):
                    summary.loc[i, "gnomad_api_errors"] = n_left
        summary.to_csv(summary_path, index=False)
        print(summary.to_string(index=False))
    print(f"Repaired file: {path}  ({df['variant_key'].nunique()} variants)")
    return n_left


def _can_resume(input_path, output_path):
    # True if a finished output exists, is newer than the input and has failed gnomAD rows
    if not output_path.exists() or output_path.stat().st_mtime < input_path.stat().st_mtime:
        return False
    try:
        status = pd.read_csv(output_path, usecols=["gnomad_status"])["gnomad_status"]
    except ValueError:                 # no gnomad_status column: not a finished result
        return False
    return bool(_is_api_error(status).any())


def filter_file(input_path, output_path, answer_path=None, force=False):
    """Read one variant CSV, filter it and write the candidate files.

    If a finished output with failed gnomAD rows already exists, only those
    rows are repaired (see repair_file), unless force is True.
    """
    input_path, output_path = Path(input_path), Path(output_path)
    if not force and _can_resume(input_path, output_path):
        print("Existing result has failed gnomAD requests: repairing only those rows "
              "(use --force to filter from scratch).")
        repair_file(output_path, answer_path)
        return
    # Module 1 rule: read chromosome and sample_id as text
    variants = pd.read_csv(input_path, dtype={"chromosome": str,
                                              "sample_id": str})
    answer_key = None
    if answer_path is not None:
        answer_key = pd.read_csv(answer_path, dtype={"chromosome": str})

    output_path.parent.mkdir(parents=True, exist_ok=True)
    # full pipeline: local steps -> VEP -> gnomAD -> ClinVar
    candidates, log = run_filter(variants, answer_key=answer_key)
    candidates.to_csv(output_path, index=False)
    summary = output_path.with_name(output_path.stem + "_filter_summary.csv")
    log.to_csv(summary, index=False)

    print(log.to_string(index=False))
    # n_in = unique variants before any filter (first log row)
    n_in = int(log["variants"].iloc[0])
    n_out = int(candidates["variant_key"].nunique())
    print(f"Reduction: {n_in} -> {n_out} variants")
    print(f"Wrote {len(candidates)} candidate rows to {output_path}")
    print(f"Filter summary: {summary}")


def run_settings(run_test=None, run_ega=None):
    """Run the datasets that are switched on.

    Without arguments the settings at the top of this file are used;
    main.py passes its own switches.
    """
    if run_test is None:
        run_test = RUN_TEST_DATA
    if run_ega is None:
        run_ega = RUN_EGA
    # each job = (title, folder, input file); test data = GRCh38, EGA = GRCh37
    jobs = []
    if run_test:
        jobs.append(("Test data (CRELD1, GRCh38)", PROCESSED_DIR,
                     "clean_variants_with_controls.csv"))
    if run_ega:
        jobs.append(("EGA data (GRCh37)", EGA_DIR, "clean_variants.csv"))
    if not jobs:
        print("Nothing to do: switch on the test data or the EGA data.")
        return 1

    for title, folder, input_name in jobs:
        print("\n" + "=" * 70)
        print(title)
        print("=" * 70)
        input_path = folder / input_name
        if not input_path.exists():
            print(f"Skipped: {input_path} not found. Run 'python main.py' first.")
            continue
        # output: candidate_variants.csv next to the input; answer key = reported_variants.csv
        filter_file(input_path, folder / "candidate_variants.csv",
                    folder / "reported_variants.csv", force=FORCE_RERUN)
    return 0


def main(argv):
    # no file names -> use the settings at the top; 2-3 file names -> run one file
    force = "--force" in argv
    argv = [a for a in argv if a != "--force"]
    if len(argv) == 1:
        return run_settings()
    if len(argv) in (3, 4):
        filter_file(argv[1], argv[2], argv[3] if len(argv) == 4 else None, force=force)
        return 0
    print("Usage: python -m modules.variant_filter "
          "[INPUT.csv OUTPUT.csv [ANSWER_KEY.csv]] [--force]")
    return 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
