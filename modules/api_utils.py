"""Shared helpers for the Module 2 annotation modules.

- request_with_retry(): one HTTP call with a limited number of retries.
- variant_key(): the join key used by every Module 2 file.
- normalize_variants(): checks Module 1's table and gives it standard
  column names.

Only coordinates (chromosome, position, REF, ALT) are ever sent to the
public APIs. Sample IDs and genotypes never leave the computer.
"""

import time

import pandas as pd
import requests

# How many times to try one request before giving up (1 first try + retries).
MAX_ATTEMPTS = 4
TIMEOUT_SECONDS = 60

# Column names agreed in Work Breakdown section 3, with the other spellings
# Module 1 might use. Left side: spellings we accept. Right side: standard.
COLUMN_ALIASES = {
    "chromosome": "chromosome", "chrom": "chromosome", "chr": "chromosome",
    "#chrom": "chromosome",
    "position": "position", "pos": "position",
    "reference_allele": "reference_allele", "ref": "reference_allele",
    "alternate_allele": "alternate_allele", "alt": "alternate_allele",
    "genome_build": "genome_build", "build": "genome_build",
    "genome_assembly": "genome_build",  # Module 1 reported_variants.csv
    "sample_id": "sample_id", "case_id": "case_id",
}
REQUIRED_COLUMNS = ["chromosome", "position", "reference_allele",
                    "alternate_allele", "genome_build"]
SUPPORTED_BUILDS = ("GRCh37", "GRCh38")


def request_with_retry(method, url, data=None, json=None, headers=None,
                       max_attempts=MAX_ATTEMPTS):
    """Send an HTTP request and retry a limited number of times.

    Retries on: timeouts, connection errors, HTTP 429 (too many requests)
    and HTTP 5xx (server error). Waits 2, 4, 8 ... seconds between tries,
    or the number of seconds in the server's Retry-After header.
    Any other HTTP error (for example 400 bad request) is not retried.

    data, json, headers: passed on to requests.request() unchanged
    (form data, a JSON body, and HTTP headers; None means not used).

    Returns the requests.Response. Raises RuntimeError at the end.
    """
    last_problem = ""
    for attempt in range(1, max_attempts + 1):
        try:
            response = requests.request(method, url, data=data, json=json,
                                        headers=headers,
                                        timeout=TIMEOUT_SECONDS)
        except (requests.Timeout, requests.ConnectionError) as error:
            last_problem = f"request failed: {error}"
        else:
            if response.status_code == 429 or response.status_code >= 500:
                last_problem = f"HTTP {response.status_code}"
                retry_after = response.headers.get("Retry-After")
                if retry_after and attempt < max_attempts:
                    time.sleep(min(float(retry_after), 60))
                    continue
            elif response.status_code >= 400:
                raise RuntimeError(
                    f"HTTP {response.status_code} from {url}: "
                    f"{response.text[:300]}")
            else:
                return response
        if attempt < max_attempts:
            time.sleep(2 ** attempt)
    raise RuntimeError(
        f"{url} failed after {max_attempts} attempts ({last_problem})")


def variant_key(chromosome, position, ref, alt):
    """Join key used everywhere in Module 2, e.g. '3_193310933_A_G'."""
    return f"{chromosome}_{int(position)}_{ref}_{alt}"


def normalize_variants(variants, genome_build=None):
    """Return a copy of Module 1's table with standard column names.

    - renames known aliases (CHROM -> chromosome, REF -> reference_allele ...)
    - removes a 'chr' prefix from chromosome names
    - splits multi-allelic ALT values ('A,T') into one row per allele
    - adds 'variant_key'
    - checks genome_build (read from the table; never hard-coded)

    genome_build: only used when the table has no genome_build column.
    """
    if variants is None or len(variants) == 0:
        raise ValueError("The variant table is empty: nothing to annotate.")

    table = variants.copy()
    rename = {}
    for column in table.columns:
        standard = COLUMN_ALIASES.get(str(column).strip().lower())
        if standard and standard not in table.columns:
            rename[column] = standard
    table = table.rename(columns=rename)

    if "genome_build" not in table.columns:
        if genome_build is None:
            raise ValueError(
                "No genome_build column. Pass genome_build='GRCh37' or "
                "'GRCh38' (Module 1 rule: never guess the build).")
        table["genome_build"] = genome_build

    missing = [c for c in REQUIRED_COLUMNS if c not in table.columns]
    if missing:
        raise ValueError(f"Variant table is missing columns: {missing}. "
                         f"Columns found: {list(table.columns)}")

    builds = set(table["genome_build"].astype(str).unique())
    unknown = builds - set(SUPPORTED_BUILDS)
    if unknown:
        raise ValueError(f"Unsupported genome build(s): {unknown}. "
                         f"Expected one of {SUPPORTED_BUILDS}.")

    table["chromosome"] = (table["chromosome"].astype(str)
                           .str.replace(r"^chr", "", regex=True))
    table["position"] = table["position"].astype(int)
    table["reference_allele"] = (table["reference_allele"].astype(str)
                                 .str.upper())
    table["alternate_allele"] = (table["alternate_allele"].astype(str)
                                 .str.upper().str.split(","))
    table = table.explode("alternate_allele", ignore_index=True)

    table["variant_key"] = [
        variant_key(c, p, r, a) for c, p, r, a in zip(
            table["chromosome"], table["position"],
            table["reference_allele"], table["alternate_allele"])]
    return table


def is_symbolic(alt):
    """True for ALT values the APIs cannot annotate: <DEL>, <NON_REF>, *, ."""
    return alt.startswith("<") or alt in ("*", ".", "")
