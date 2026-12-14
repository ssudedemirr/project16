"""Module 2b: gnomAD allele frequency (overall + sub-populations).

Uses the gnomAD GraphQL API: https://gnomad.broadinstitute.org/api
- GRCh38 -> dataset gnomad_r4
- GRCh37 -> dataset gnomad_r2_1  (the EGA case is GRCh37)

Several variants are asked in one request using GraphQL aliases
(v0, v1, ...), which keeps us under gnomAD's rate limit.

Frequencies: exome and genome counts are added together,
    AF = (AC_exome + AC_genome) / (AN_exome + AN_genome)
and the same for each sub-population (afr, amr, asj, eas, fin, mid, nfe,
sas, ...). Sex-specific groups (XX/XY) are left out.

A variant that gnomAD does not contain gets gnomad_af = NA and
gnomad_status = 'not_found'. It is NOT set to 0: absence from gnomAD is
evidence of rarity, but Task 4 decides how to score it.
"""

import time

import pandas as pd

from modules.api_utils import is_symbolic, request_with_retry

GNOMAD_URL = "https://gnomad.broadinstitute.org/api"
GNOMAD_DATASETS = {"GRCh38": "gnomad_r4", "GRCh37": "gnomad_r2_1"}
BATCH_SIZE = 10           # variants per GraphQL request
PAUSE_SECONDS = 1.0       # pause between requests (rate limit)

GNOMAD_COLUMNS = [
    "gnomad_af", "gnomad_ac", "gnomad_an", "gnomad_af_exome",
    "gnomad_af_genome", "gnomad_popmax_af", "gnomad_popmax_population",
    "gnomad_population_afs", "gnomad_filters", "gnomad_status",
]

_FIELDS = "ac an filters populations { id ac an }"


def gnomad_variant_id(row):
    """gnomAD ID format: chrom-pos-ref-alt, e.g. '3-193310933-A-G'."""
    return (f"{row['chromosome']}-{row['position']}-"
            f"{row['reference_allele']}-{row['alternate_allele']}")


def build_query(variant_ids, dataset):
    """One GraphQL query asking for several variants via aliases."""
    parts = [
        f'v{i}: variant(variantId: "{vid}", dataset: {dataset}) '
        f"{{ variant_id exome {{ {_FIELDS} }} genome {{ {_FIELDS} }} }}"
        for i, vid in enumerate(variant_ids)
    ]
    return "{ " + " ".join(parts) + " }"


def _empty_result(status):
    result = {column: pd.NA for column in GNOMAD_COLUMNS}
    result["gnomad_status"] = status
    return result


def _ratio(ac, an):
    if an:
        return ac / an
    return pd.NA


def _is_main_population(population_id):
    # keep 'afr', 'nfe', ...; drop 'XX', 'XY', 'afr_XX', and the small
    # HGDP / 1000 Genomes sub-cohorts in v4 genomes ('hgdp:yoruba', '1kg:...')
    return ("_" not in population_id and ":" not in population_id
            and population_id not in ("XX", "XY"))


def parse_gnomad_variant(data):
    """Turn one variant's JSON (exome + genome) into one row (dict)."""
    result = _empty_result("ok")
    exome = data.get("exome") or {}
    genome = data.get("genome") or {}

    ac = (exome.get("ac") or 0) + (genome.get("ac") or 0)
    an = (exome.get("an") or 0) + (genome.get("an") or 0)
    result["gnomad_ac"] = ac
    result["gnomad_an"] = an
    result["gnomad_af"] = _ratio(ac, an)
    if exome:
        result["gnomad_af_exome"] = _ratio(exome.get("ac") or 0, exome.get("an"))
    if genome:
        result["gnomad_af_genome"] = _ratio(genome.get("ac") or 0,
                                            genome.get("an"))

    pop_counts = {}
    for part in (exome, genome):
        for pop in part.get("populations") or []:
            if not _is_main_population(pop["id"]):
                continue
            if pop["id"] not in pop_counts:
                pop_counts[pop["id"]] = [0, 0]
            counts = pop_counts[pop["id"]]
            counts[0] += pop.get("ac") or 0
            counts[1] += pop.get("an") or 0
    pop_afs = {pid: ac_ / an_ for pid, (ac_, an_) in pop_counts.items() if an_}
    if pop_afs:
        best = None
        for pid in pop_afs:          # highest AF; on a tie the first one
            if best is None or pop_afs[pid] > pop_afs[best]:
                best = pid
        result["gnomad_popmax_af"] = pop_afs[best]
        result["gnomad_popmax_population"] = best
        result["gnomad_population_afs"] = ";".join(
            [f"{pid}={af:.3g}" for pid, af in sorted(pop_afs.items())])

    filters = sorted(set((exome.get("filters") or []) +
                         (genome.get("filters") or [])))
    if filters:
        result["gnomad_filters"] = ";".join(filters)
    else:
        result["gnomad_filters"] = "PASS"
    return result


def parse_gnomad_response(payload, variant_keys):
    """Match the aliases v0, v1, ... back to our variant keys."""
    data = payload.get("data") or {}
    errors = payload.get("errors") or []
    error_by_alias = {}
    for error in errors:
        path = error.get("path") or []
        if path:
            error_by_alias[path[0]] = error.get("message", "")

    # gnomAD answers "Variant not found" for variants it does not contain.
    # That is a real answer (the variant is absent from gnomAD), not an
    # API failure. The error does not always say which alias it belongs to,
    # so if every error in the reply is a "not found", each variant
    # without data is counted as not found.
    all_not_found = bool(errors)
    for e in errors:
        if "not found" not in (e.get("message") or "").lower():
            all_not_found = False

    results = {}
    for i, key in enumerate(variant_keys):
        alias = f"v{i}"
        variant = data.get(alias)
        if variant:
            results[key] = parse_gnomad_variant(variant)
        elif alias in error_by_alias:
            message = error_by_alias[alias]
            if "not found" in message.lower():
                results[key] = _empty_result("not_found")
            else:
                results[key] = _empty_result(f"api_error: {message[:120]}")
        elif all_not_found or not errors:
            results[key] = _empty_result("not_found")
        else:  # e.g. a wrong field name: the whole query failed
            results[key] = _empty_result(
                f"api_error: {errors[0].get('message', '')[:120]}")
    return results


def annotate_with_gnomad(variants):
    """Annotate unique variants with gnomAD frequencies.

    Returns a DataFrame indexed by variant_key with GNOMAD_COLUMNS.
    """
    unique = variants.drop_duplicates("variant_key")
    results = {}

    for build, group in unique.groupby("genome_build"):
        dataset = GNOMAD_DATASETS[build]
        rows = []
        for _, row in group.iterrows():
            if is_symbolic(row["alternate_allele"]):
                results[row["variant_key"]] = _empty_result("skipped_symbolic")
            else:
                rows.append(row)

        for start in range(0, len(rows), BATCH_SIZE):
            batch = rows[start:start + BATCH_SIZE]
            keys = [r["variant_key"] for r in batch]
            query = build_query([gnomad_variant_id(r) for r in batch], dataset)
            try:
                response = request_with_retry("POST", GNOMAD_URL,
                                              json={"query": query})
                batch_results = parse_gnomad_response(response.json(), keys)
                for key in batch_results:
                    results[key] = batch_results[key]
            except RuntimeError as error:
                for key in keys:
                    results[key] = _empty_result(
                        f"api_error: {str(error)[:120]}")
            time.sleep(PAUSE_SECONDS)

    table = pd.DataFrame.from_dict(results, orient="index",
                                   columns=GNOMAD_COLUMNS)
    table.index.name = "variant_key"
    return table
