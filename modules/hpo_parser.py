"""Read the patient's HPO terms and check that every code is valid (Task 3).

The patient's HPO codes must match the codes in the gene file. A code can
go wrong in three ways, and this file handles each one:

1. The code is an OLD NAME (alt_id) of a term. HPO merged two terms into one,
   so the old code still exists as an alternative id. We replace it with the
   current code, otherwise it would never match anything in the gene file.
2. The code is OBSOLETE (is_obsolete: true). HPO retired it. If HPO names a
   replacement (replaced_by) we use it. If not, we drop the code and say so.
3. The code is UNKNOWN or badly written (e.g. "HP:12"). We drop it and say so.

Nothing is dropped silently: every change is counted in a report.

Notes:
- hp.obo lists every HPO term, its old ids and its retired terms. It has
  no gene information.
- Only terms with excluded == False are used. "Excluded" means the doctor
  checked and the patient does NOT have this symptom, so it must not count.
- An empty patient file is allowed. It gives an empty term list, not a crash.
"""

import re
from pathlib import Path

import pandas as pd

# A valid HPO code is "HP:" followed by exactly 7 digits, e.g. HP:0001250
HPO_CODE_PATTERN = re.compile(r"^HP:\d{7}$")

# How many times we follow a chain of "replaced by" links before giving up.
# This protects us from a loop (A replaced by B, B replaced by A).
MAX_REPLACE_STEPS = 5


def load_hpo_ontology(obo_path):
    # Read hp.obo and return the three things we need to check codes.
    #   valid_ids   : set of current (good) HPO codes
    #   alt_to_main : old code -> current code (from "alt_id:" lines)
    #   obsolete    : retired code -> its replacement code, or None if HPO gave none
    #   version     : the "data-version:" line of the file, for the report
    path = Path(obo_path)

    # Stop early with a clear message if the file is not where we expect it
    if not path.exists():
        raise FileNotFoundError(str(path) + " not found. Download hp.obo first (see README).")

    valid_ids = set()
    alt_to_main = {}
    obsolete = {}
    version = None

    # These variables describe the term we are reading right now.
    # A term in hp.obo starts with the line "[Term]" and ends at the next "[".
    in_term = False
    term_id = None
    term_alts = []
    term_obsolete = False
    term_replaced_by = None

    def save_term():
        # Called when a term block ends: put what we collected in the right place
        if term_id is None:
            return
        if term_obsolete:
            obsolete[term_id] = term_replaced_by
        else:
            valid_ids.add(term_id)
            for alt in term_alts:
                alt_to_main[alt] = term_id

    with open(path, "r", encoding="utf-8") as file:
        for raw_line in file:
            line = raw_line.strip()

            # The version is written once, in the header at the top of the file
            if line.startswith("data-version:"):
                version = line.split(":", 1)[1].strip()
                continue

            # A line starting with "[" begins a new block. Finish the old one first.
            if line.startswith("["):
                if in_term:
                    save_term()
                in_term = (line == "[Term]")   # we ignore [Typedef] and other blocks
                term_id = None
                term_alts = []
                term_obsolete = False
                term_replaced_by = None
                continue

            if not in_term:
                continue

            # Inside a [Term] block: pick out the lines we care about
            if line.startswith("id: "):
                term_id = line[4:].strip()
            elif line.startswith("alt_id: "):
                term_alts.append(line[8:].strip())
            elif line.startswith("is_obsolete: true"):
                term_obsolete = True
            elif line.startswith("replaced_by: ") and term_replaced_by is None:
                # A term can name several replacements; we keep only the first one
                term_replaced_by = line[13:].strip()

    # The last block in the file has no "[" after it, so save it here
    if in_term:
        save_term()

    return {"valid_ids": valid_ids, "alt_to_main": alt_to_main,
            "obsolete": obsolete, "version": version}


def resolve_term(code, ontology):
    # Check ONE code. Returns (current_code_or_None, status).
    # status tells the reader what happened to the code:
    #   ok                     the code was already current
    #   alt_id_replaced        old name of a term, replaced by the current code
    #   obsolete_replaced      retired code, replaced by the code HPO names
    #   obsolete_no_replacement retired code and HPO names no replacement -> dropped
    #   unknown                not in hp.obo at all -> dropped
    #   bad_format             does not look like HP:1234567 -> dropped
    code = str(code).strip()

    if not HPO_CODE_PATTERN.match(code):
        return None, "bad_format"

    changed_status = "ok"
    for _ in range(MAX_REPLACE_STEPS):
        # Case 1: already a current code
        if code in ontology["valid_ids"]:
            return code, changed_status

        # Case 2: an old name of a current term
        if code in ontology["alt_to_main"]:
            code = ontology["alt_to_main"][code]
            changed_status = "alt_id_replaced"
            continue

        # Case 3: a retired term
        if code in ontology["obsolete"]:
            replacement = ontology["obsolete"][code]
            if replacement is None:
                return None, "obsolete_no_replacement"
            code = replacement
            changed_status = "obsolete_replaced"
            continue

        # Case 4: not in the file at all
        return None, "unknown"

    # We followed too many links: treat it as unusable instead of looping forever
    return None, "unknown"


def read_present_terms(phenotypes):
    # Take the patient table (a DataFrame or the path of a CSV file) and
    # return the list of HPO codes the patient HAS (excluded == False).
    if isinstance(phenotypes, (str, Path)):
        phenotypes = pd.read_csv(phenotypes, dtype=str)

    # An empty table (header only) means "no terms", not an error
    if len(phenotypes) == 0:
        return []

    # The column "excluded" may be True/False or the text "True"/"False" when
    # read from a CSV. We turn both into a real True/False.
    excluded = phenotypes["excluded"].astype(str).str.strip().str.lower() == "true"

    # Keep only the terms that are NOT excluded, and remove empty cells
    present = phenotypes.loc[~excluded, "hpo_id"].dropna().astype(str).str.strip()
    codes = []                            # clean list of HPO ids
    for code in present:                  # go through all ids
        if code != "":                    # skip empty cells
            codes.append(code)
    return codes


def prepare_patient_terms(phenotypes, ontology):
    # Main function of this file. Returns (terms, report).
    #   terms  : clean list of current HPO codes, no duplicates, sorted
    #   report : counts of what happened, plus the HPO version used
    present = read_present_terms(phenotypes)

    clean = set()
    counts = {"ok": 0, "alt_id_replaced": 0, "obsolete_replaced": 0,
              "obsolete_no_replacement": 0, "unknown": 0, "bad_format": 0}
    dropped = []      # codes we could not use (kept so the user can look at them)
    replaced = []     # pairs (old code, new code) for the codes we changed

    for code in present:
        new_code, status = resolve_term(code, ontology)
        counts[status] += 1
        if new_code is None:
            dropped.append(code)
            continue
        if new_code != code:
            replaced.append((code, new_code))
        clean.add(new_code)   # a set removes duplicates automatically

    report = {
        "hpo_version": ontology["version"],
        "terms_present_in_file": len(present),
        "terms_used": len(clean),
        # codes that ended up as the same current code (e.g. an old name AND its new name)
        "duplicates_removed": len(present) - len(dropped) - len(clean),
        "status_counts": counts,
        "dropped": dropped,
        "replaced": replaced,
    }
    return sorted(clean), report
