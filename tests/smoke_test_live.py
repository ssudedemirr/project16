"""Live check of the three APIs with PUBLIC variants only (no EGA data).

Run from the repo root, with internet:
    python tests/smoke_test_live.py

Expected: HBB, missense_variant, a gnomAD AF around 0.0X (higher in 'afr'),
and a ClinVar classification for the sickle-cell variant (rs334).
If a column is NA, look at its *_status column for the reason.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import pandas as pd  # noqa: E402

from modules.variant_annotation import annotate_variants  # noqa: E402

# rs334 (HBB c.20A>T, sickle cell) in both genome builds - public example
PUBLIC_VARIANTS = pd.DataFrame({
    "sample_id": ["PUBLIC_TEST", "PUBLIC_TEST"],
    "chromosome": ["11", "11"],
    "position": [5227002, 5248232],
    "reference_allele": ["T", "T"],
    "alternate_allele": ["A", "A"],
    "genome_build": ["GRCh38", "GRCh37"],
})

if __name__ == "__main__":
    result = annotate_variants(PUBLIC_VARIANTS)
    columns = ["genome_build", "variant_key", "gene", "transcript",
               "consequence", "vep_status", "gnomad_af",
               "gnomad_popmax_population", "gnomad_status",
               "clinvar_significance", "clinvar_review_status",
               "clinvar_match", "clinvar_accession",
               "clinvar_position_records", "missing_fields"]
    with pd.option_context("display.max_columns", None, "display.width", 200):
        print(result[columns].T)
