"""Module 2a: Ensembl VEP annotation (gene, transcript, consequence).

Uses the Ensembl REST endpoint POST /vep/homo_sapiens/region.
- GRCh38 -> https://rest.ensembl.org
- GRCh37 -> https://grch37.rest.ensembl.org  (the EGA case is GRCh37)

A variant can hit several transcripts. We keep:
- consequence: VEP's most severe consequence over all transcripts
- gene / transcript: one representative transcript, chosen among the
  transcripts that carry the most severe consequence (canonical first)
- genes_affected: every gene the variant touches (overlapping genes)
- all_transcript_consequences: every transcript and its terms, so nothing
  is thrown away
"""

import pandas as pd

from modules.api_utils import is_symbolic, request_with_retry

VEP_SERVERS = {
    "GRCh38": "https://rest.ensembl.org",
    "GRCh37": "https://grch37.rest.ensembl.org",
}
BATCH_SIZE = 200          # Ensembl's limit for this endpoint
VEP_OPTIONS = {"canonical": 1}
HEADERS = {"Content-Type": "application/json", "Accept": "application/json"}

ENSEMBL_COLUMNS = [
    "gene", "gene_id", "genes_affected", "transcript", "consequence", "transcript_consequence",
    "impact", "biotype", "sift_prediction", "sift_score",
    "polyphen_prediction", "polyphen_score", "n_transcripts",
    "all_transcript_consequences", "vep_status",
]


def _vep_input_line(row):
    """VCF-style line VEP accepts: 'chrom pos id ref alt . . .'.

    We put our variant_key in the ID column so VEP gives it back to us.
    """
    return (f"{row['chromosome']} {row['position']} {row['variant_key']} "
            f"{row['reference_allele']} {row['alternate_allele']} . . .")


def _empty_result(status):
    result = {column: pd.NA for column in ENSEMBL_COLUMNS}
    result["vep_status"] = status
    return result


def _pick_transcript(transcripts, most_severe):
    """Representative transcript for the gene / transcript columns.

    Only transcripts that carry the most severe consequence are candidates,
    so the gene is the one where the strongest effect happens. (Example:
    the CRELD1 test variants also lie in the overlapping gene PRRT3, but
    only as intron/downstream variants; the missense/frameshift is in
    CRELD1.) Among candidates: canonical first, then protein_coding.
    """
    candidates = [tc for tc in transcripts
                  if most_severe in tc.get("consequence_terms", [])]
    if not candidates:
        candidates = transcripts
    for tc in candidates:
        if tc.get("canonical") == 1 and tc.get("biotype") == "protein_coding":
            return tc
    for tc in candidates:
        if tc.get("canonical") == 1:
            return tc
    for tc in candidates:
        if tc.get("biotype") == "protein_coding":
            return tc
    return candidates[0]


def parse_vep_record(record):
    """Turn one VEP JSON record into one row (dict) of our table."""
    result = _empty_result("ok")
    most_severe = record.get("most_severe_consequence")
    if most_severe:
        result["consequence"] = most_severe
    else:
        result["consequence"] = pd.NA

    transcripts = record.get("transcript_consequences") or []
    result["n_transcripts"] = len(transcripts)
    if not transcripts:
        # Intergenic variants have no transcript: gene stays NA, but the
        # consequence (e.g. intergenic_variant) is still a real annotation.
        return result

    # every gene the variant touches, for Task 3 (HPO can use all of them)
    genes = sorted(set([tc["gene_symbol"] for tc in transcripts
                        if tc.get("gene_symbol")]))
    if genes:
        result["genes_affected"] = ";".join(genes)
    else:
        result["genes_affected"] = pd.NA

    chosen = _pick_transcript(transcripts, most_severe)
    result["gene"] = chosen.get("gene_symbol", pd.NA)
    result["gene_id"] = chosen.get("gene_id", pd.NA)
    result["transcript"] = chosen.get("transcript_id", pd.NA)
    result["transcript_consequence"] = "&".join(
        chosen.get("consequence_terms", [])) or pd.NA
    result["impact"] = chosen.get("impact", pd.NA)
    result["biotype"] = chosen.get("biotype", pd.NA)
    result["sift_prediction"] = chosen.get("sift_prediction", pd.NA)
    result["sift_score"] = chosen.get("sift_score", pd.NA)
    result["polyphen_prediction"] = chosen.get("polyphen_prediction", pd.NA)
    result["polyphen_score"] = chosen.get("polyphen_score", pd.NA)
    result["all_transcript_consequences"] = "|".join([
        f"{tc.get('gene_symbol', 'NA')}:{tc.get('transcript_id')}:"
        f"{'&'.join(tc.get('consequence_terms', []))}"
        for tc in transcripts])
    return result


def _post_vep(server, lines):
    body = {"variants": lines}
    for option, value in VEP_OPTIONS.items():
        body[option] = value
    response = request_with_retry(
        "POST", f"{server}/vep/homo_sapiens/region", headers=HEADERS,
        json=body)
    return response.json()


def annotate_with_vep(variants):
    """Annotate unique variants with VEP.

    variants: table from api_utils.normalize_variants() (one row per
    variant_key is enough; duplicates are ignored).
    Returns a DataFrame indexed by variant_key with ENSEMBL_COLUMNS.
    """
    unique = variants.drop_duplicates("variant_key")
    results = {}

    for build, group in unique.groupby("genome_build"):
        server = VEP_SERVERS[build]
        rows = []
        for _, row in group.iterrows():
            if is_symbolic(row["alternate_allele"]):
                results[row["variant_key"]] = _empty_result("skipped_symbolic")
            else:
                rows.append(row)

        for start in range(0, len(rows), BATCH_SIZE):
            batch = rows[start:start + BATCH_SIZE]
            lines = [_vep_input_line(r) for r in batch]
            try:
                records = _post_vep(server, lines)
            except RuntimeError:
                # One bad record (e.g. REF does not match the genome) can make
                # VEP reject the whole batch. Retry one by one so the other
                # variants still get annotated.
                records = []
                for row, line in zip(batch, lines):
                    try:
                        records.extend(_post_vep(server, [line]))
                    except RuntimeError as error:
                        results[row["variant_key"]] = _empty_result(
                            f"api_error: {str(error)[:120]}")
            for record in records:
                results[record.get("id")] = parse_vep_record(record)

        for row in rows:  # anything VEP silently dropped
            if row["variant_key"] not in results:
                results[row["variant_key"]] = _empty_result("not_returned")

    table = pd.DataFrame.from_dict(results, orient="index",
                                   columns=ENSEMBL_COLUMNS)
    table.index.name = "variant_key"
    return table


def vep_version(build):
    """Ensembl release used (for the provenance file). NA if unreachable."""
    try:
        response = request_with_retry(
            "GET", f"{VEP_SERVERS[build]}/info/software", headers=HEADERS,
            max_attempts=2)
        return f"Ensembl REST, release {response.json().get('release')}"
    except RuntimeError:
        return pd.NA
