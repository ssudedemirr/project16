"""Module 2c: ClinVar clinical significance + review status.

Uses NCBI E-utilities (the same service as Bio.Entrez in Lecture 12):
1. esearch  db=clinvar, term '<chrom>[chr] AND <pos>[chrpos37 or chrpos38]'
   -> ClinVar record IDs at that position (several positions per request)
2. esummary db=clinvar -> classification, review status and location

Allele check: ClinVar can have several different variants at the same
position (e.g. A>G and A>T). We only copy a classification when the
alleles match:
- 'exact'          REF/ALT from ClinVar's location or SPDI match ours
                   (indels are compared as edits of the reference, so
                   different ways of writing the same indel still match;
                   GRCh38 only, because ClinVar's SPDI is GRCh38)
- 'hgvs_match'     the record's c. change (e.g. c.20A>T) has the same
                   bases as our REF/ALT (or their reverse complement,
                   for genes on the minus strand). Only used for SNVs.
- 'position_only'  a record exists at the position but the allele could not
                   be confirmed. clinvar_significance stays NA; the record
                   is listed in clinvar_position_records for a manual check.
- 'not_found'      no ClinVar record. NA, never 'benign'.

Optional environment variables: NCBI_API_KEY (raises the limit from
3 to 10 requests per second) and NCBI_EMAIL.
"""

import os
import re
import time

import pandas as pd

from modules.api_utils import is_symbolic, request_with_retry

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
POSITION_FIELD = {"GRCh37": "chrpos37", "GRCh38": "chrpos38"}
POSITIONS_PER_SEARCH = 40
IDS_PER_SUMMARY = 200

CLINVAR_COLUMNS = [
    "clinvar_significance", "clinvar_review_status", "clinvar_stars",
    "clinvar_variation_id", "clinvar_accession", "clinvar_conditions",
    "clinvar_last_evaluated", "clinvar_match", "clinvar_position_records",
    "clinvar_status",
]

# ClinVar review status -> gold stars (as shown on the ClinVar website)
REVIEW_STARS = {
    "practice guideline": 4,
    "reviewed by expert panel": 3,
    "criteria provided, multiple submitters, no conflicts": 2,
    "criteria provided, conflicting classifications": 1,
    "criteria provided, conflicting interpretations": 1,
    "criteria provided, single submitter": 1,
    "no assertion criteria provided": 0,
    "no classification provided": 0,
    "no assertion provided": 0,
    "no classification for the single variant": 0,
}

_COMPLEMENT = {"A": "T", "C": "G", "G": "C", "T": "A"}
_HGVS_SNV = re.compile(r"c\.[-*]?\d+(?:[+-]\d+)?([ACGT])>([ACGT])")


def _ncbi_params():
    params = {"tool": "group16_variant_prioritization", "retmode": "json"}
    if os.environ.get("NCBI_API_KEY"):
        params["api_key"] = os.environ["NCBI_API_KEY"]
    if os.environ.get("NCBI_EMAIL"):
        params["email"] = os.environ["NCBI_EMAIL"]
    return params


def _complement(bases):
    """Complement of each base, e.g. 'AT' -> 'TA' (other letters unchanged)."""
    result = ""
    for base in bases:
        result += _COMPLEMENT.get(base, base)
    return result


def _pause():
    if os.environ.get("NCBI_API_KEY"):
        time.sleep(0.12)
    else:
        time.sleep(0.4)


def _empty_result(status):
    result = {column: pd.NA for column in CLINVAR_COLUMNS}
    result["clinvar_status"] = status
    if status == "not_found":
        result["clinvar_match"] = status
    else:
        result["clinvar_match"] = pd.NA
    return result


def search_positions(positions, build):
    """esearch for a list of (chromosome, position). Returns ClinVar IDs."""
    field = POSITION_FIELD[build]
    term = " OR ".join([f"({chrom}[chr] AND {pos}[{field}])"
                        for chrom, pos in positions])
    params = _ncbi_params()
    params["db"] = "clinvar"
    params["term"] = term
    params["retmax"] = 10000
    response = request_with_retry(
        "POST", f"{EUTILS}/esearch.fcgi", data=params)
    _pause()
    return response.json().get("esearchresult", {}).get("idlist", [])


def fetch_summaries(ids):
    """esummary for ClinVar IDs. Returns {id: summary dict}."""
    summaries = {}
    for start in range(0, len(ids), IDS_PER_SUMMARY):
        chunk = ids[start:start + IDS_PER_SUMMARY]
        params = _ncbi_params()
        params["db"] = "clinvar"
        params["id"] = ",".join(chunk)
        response = request_with_retry(
            "POST", f"{EUTILS}/esummary.fcgi", data=params)
        result = response.json().get("result", {})
        for uid in result.get("uids", []):
            summaries[uid] = result[uid]
        _pause()
    return summaries


def _locations(summary, build):
    """(chromosome, start, ref, alt, spdi) for each location in this build."""
    found = []
    for variation in summary.get("variation_set") or []:
        spdi = variation.get("canonical_spdi") or ""
        for loc in variation.get("variation_loc") or []:
            if loc.get("assembly_name") == build:
                found.append((str(loc.get("chr", "")), str(loc.get("start", "")),
                              (loc.get("ref") or "").upper(),
                              (loc.get("alt") or "").upper(), spdi))
    return found


def _spdi_matches(spdi, position, ref, alt):
    """Does ClinVar's canonical SPDI describe the same change as our VCF row?

    canonical_spdi is GRCh38, 0-based: 'NC_000011.10:5227001:T:A'.
    For indels ClinVar writes the change in another (expanded) form than the
    VCF, e.g. VCF 'A > AC' vs SPDI 'CC > CCC'. Both are edits of the same
    reference, and each one tells us the reference bases it covers. So we
    rebuild the reference over both stretches, apply each edit, and compare
    the resulting sequences. Same result = same variant.
    """
    parts = spdi.split(":")
    if len(parts) != 4 or not parts[1].isdigit():
        return False
    spdi_start, deleted, inserted = int(parts[1]), parts[2].upper(), parts[3].upper()
    vcf_start = position - 1                       # 0-based like SPDI
    spdi_end, vcf_end = spdi_start + len(deleted), vcf_start + len(ref)
    if spdi_start > vcf_end or vcf_start > spdi_end:
        return False                               # not touching: different
    begin, end = min(spdi_start, vcf_start), max(spdi_end, vcf_end)
    reference = ["?"] * (end - begin)
    for start, bases in ((spdi_start, deleted), (vcf_start, ref)):
        for i, base in enumerate(bases):
            if reference[start - begin + i] not in ("?", base):
                return False                       # the two disagree on REF
            reference[start - begin + i] = base
    if "?" in reference:
        return False
    reference = "".join(reference)

    def apply(start, removed, added):
        offset = start - begin
        return reference[:offset] + added + reference[offset + len(removed):]

    return apply(spdi_start, deleted, inserted) == apply(vcf_start, ref, alt)


def _hgvs_matches(summary, ref, alt):
    """For SNVs: does the record's c.X>Y change use our bases?"""
    if len(ref) != 1 or len(alt) != 1:
        return False
    text = summary.get("title", "")
    for variation in summary.get("variation_set") or []:
        text += " " + (variation.get("cdna_change") or "")
        text += " " + (variation.get("variation_name") or "")
    for x, y in _HGVS_SNV.findall(text):
        if (x, y) == (ref, alt):
            return True
        if (x, y) == (_complement(ref), _complement(alt)):
            return True
    return False


def match_record(summary, row):
    """Return 'exact', 'hgvs_match', 'position_only' or None (other place)."""
    chrom, pos = str(row["chromosome"]), int(row["position"])
    ref, alt = row["reference_allele"], row["alternate_allele"]
    at_position = False
    for loc_chr, loc_start, loc_ref, loc_alt, spdi in _locations(
            summary, row["genome_build"]):
        if loc_chr != chrom:
            continue
        # SPDI check first: for indels ClinVar's start can differ from ours
        if row["genome_build"] == "GRCh38" and _spdi_matches(spdi, pos, ref, alt):
            return "exact"
        if loc_start not in (str(pos), str(pos + 1)):
            continue
        at_position = True
        if loc_ref and loc_alt and (loc_ref, loc_alt) == (ref, alt):
            return "exact"
    if not at_position:
        return None
    if _hgvs_matches(summary, ref, alt):
        return "hgvs_match"
    return "position_only"


def _classification(summary):
    """Germline classification (newer field) or clinical_significance (older)."""
    block = summary.get("germline_classification") or \
        summary.get("clinical_significance") or {}
    traits = block.get("trait_set") or summary.get("trait_set") or []
    conditions = ";".join([t.get("trait_name", "") for t in traits
                           if t.get("trait_name")]) or pd.NA
    return (block.get("description") or pd.NA,
            block.get("review_status") or pd.NA,
            block.get("last_evaluated") or pd.NA,
            conditions)


def summary_to_result(uid, summary, match):
    significance, review, last_evaluated, conditions = _classification(summary)
    result = _empty_result("ok")
    result["clinvar_significance"] = significance
    result["clinvar_review_status"] = review
    result["clinvar_stars"] = REVIEW_STARS.get(str(review).lower(), pd.NA)
    result["clinvar_variation_id"] = uid
    result["clinvar_accession"] = summary.get("accession", pd.NA)
    result["clinvar_conditions"] = conditions
    result["clinvar_last_evaluated"] = last_evaluated
    result["clinvar_match"] = match
    return result


UNINFORMATIVE = ("other", "not provided", "no classification provided",
                 "no classifications from unflagged records")


def _record_rank(summary):
    """Sort key: lower is better.

    One variant can match several ClinVar records, e.g. rs334 has the
    single-variant HbS record plus haplotype/compound records that contain
    it (often classified 'other'). We prefer:
    1. a record about this variant alone (one entry in variation_set)
    2. more review stars
    3. an informative classification (not 'other' / 'not provided')
    """
    significance, review, _, _ = _classification(summary)
    single = len(summary.get("variation_set") or []) == 1
    stars = REVIEW_STARS.get(str(review).lower(), 0)
    informative = str(significance).lower() not in UNINFORMATIVE
    return (not single, -stars, not informative)


def _sort_by_rank(uids, summaries):
    """Return uids from best to worst record (see _record_rank).

    Records with the same rank keep their original order: the index is
    the second item of each tuple, so ties are decided by it.
    """
    ranked = []
    for index, uid in enumerate(uids):
        ranked.append((_record_rank(summaries[uid]), index, uid))
    ranked.sort()
    return [uid for rank, index, uid in ranked]


def _describe(uids, summaries):
    """'accession=classification(stars)' for every record, for a manual check."""
    parts = []
    for uid in _sort_by_rank(uids, summaries):
        significance, review, _, _ = _classification(summaries[uid])
        stars = REVIEW_STARS.get(str(review).lower(), "NA")
        parts.append(f"{summaries[uid].get('accession', uid)}="
                     f"{significance}({stars}*)")
    return ";".join(parts)


def annotate_variant(row, summaries):
    """Pick the best ClinVar record for one variant (dict row)."""
    exact, hgvs, position_only = [], [], []
    for uid, summary in summaries.items():
        match = match_record(summary, row)
        if match == "exact":
            exact.append(uid)
        elif match == "hgvs_match":
            hgvs.append(uid)
        elif match == "position_only":
            position_only.append(uid)

    for match, uids in (("exact", exact), ("hgvs_match", hgvs)):
        if uids:
            best = _sort_by_rank(uids, summaries)[0]
            result = summary_to_result(best, summaries[best], match)
            if len(uids) > 1:
                result["clinvar_position_records"] = _describe(uids, summaries)
            return result
    if position_only:
        result = _empty_result("ok")
        result["clinvar_match"] = "position_only"
        result["clinvar_position_records"] = _describe(position_only, summaries)
        return result
    return _empty_result("not_found")


def annotate_with_clinvar(variants):
    """Annotate unique variants with ClinVar.

    Returns a DataFrame indexed by variant_key with CLINVAR_COLUMNS.
    """
    unique = variants.drop_duplicates("variant_key")
    results = {}

    for build, group in unique.groupby("genome_build"):
        rows = []
        for _, row in group.iterrows():
            if is_symbolic(row["alternate_allele"]):
                results[row["variant_key"]] = _empty_result("skipped_symbolic")
            else:
                rows.append(row)

        positions = sorted(set([(r["chromosome"], int(r["position"]))
                                for r in rows]))
        indels = set([(r["chromosome"], int(r["position"])) for r in rows
                      if len(r["reference_allele"]) != len(r["alternate_allele"])])
        for start in range(0, len(positions), POSITIONS_PER_SEARCH):
            chunk = positions[start:start + POSITIONS_PER_SEARCH]
            chunk_rows = [r for r in rows
                          if (r["chromosome"], int(r["position"])) in set(chunk)]
            # ClinVar places an indel one base after the VCF anchor base
            search = chunk + [(c, p + 1) for c, p in chunk if (c, p) in indels]
            try:
                ids = search_positions(search, build)
                if ids:
                    summaries = fetch_summaries(ids)
                else:
                    summaries = {}
            except RuntimeError as error:
                for r in chunk_rows:
                    results[r["variant_key"]] = _empty_result(
                        f"api_error: {str(error)[:120]}")
                continue
            for r in chunk_rows:
                results[r["variant_key"]] = annotate_variant(r, summaries)

    table = pd.DataFrame.from_dict(results, orient="index",
                                   columns=CLINVAR_COLUMNS)
    table.index.name = "variant_key"
    return table
