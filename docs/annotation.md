## Module 2: Variant annotation (Ensembl VEP, gnomAD, ClinVar)

**Input:** `candidate_variants.csv`, the output of Module 1's variant filtering (test data: `data/processed/`, EGA: `data/processed/ega/`). Required columns: `chromosome`, `position`, `reference_allele`, `alternate_allele`, `genome_build`. Other columns (e.g. `sample_id`, `genotype`, `is_causal`) are kept as they are. The variant filter already adds a first set of VEP/gnomAD/ClinVar columns; Module 2 removes them and queries the three sources again, so that every output row comes from one query run with one provenance file.

**Output:** `annotated_variants.csv` (one row per input row and ALT allele) and `annotated_variants_provenance.json`, written next to the input file. EGA output therefore always stays in the gitignored `data/processed/ega/` folder.

From `main.py` (Step 10, switches `RUN_ANNOTATION` and `ANNOTATE_EGA`):

```python
from modules import variant_annotation
variant_annotation.run_settings(run_test=True, run_ega=True)
```

Alone, from the repo root:

```bash
python -m modules.variant_annotation      # both datasets, settings at the top of the file
# or one file
python -m modules.variant_annotation data/processed/candidate_variants.csv data/processed/annotated_variants.csv
```

If a candidate file is missing (e.g. no EGA data on this computer), that dataset is skipped.

### Sources

| Source | Service | GRCh37 | GRCh38 | Columns |
|---|---|---|---|---|
| Ensembl VEP | REST `POST /vep/homo_sapiens/region`, 200 variants per request | grch37.rest.ensembl.org | rest.ensembl.org | `gene`, `transcript`, `consequence`, `impact`, `sift_*`, `polyphen_*`, `all_transcript_consequences` |
| gnomAD | GraphQL API `gnomad.broadinstitute.org/api` | `gnomad_r2_1` | `gnomad_r4` | `gnomad_af`, `gnomad_af_exome`, `gnomad_af_genome`, `gnomad_popmax_af`, `gnomad_population_afs`, `gnomad_filters` |
| ClinVar | NCBI E-utilities `esearch` + `esummary` (`db=clinvar`) | `chrpos37` | `chrpos38` | `clinvar_significance`, `clinvar_review_status`, `clinvar_stars`, `clinvar_accession`, `clinvar_conditions` |

The genome build is read from the `genome_build` column and never hard-coded. The test files (GRCh38) and the EGA case (GRCh37) are sent to different servers and datasets.

### Matching and formulas

- **Variant key:** `chromosome_position_REF_ALT` (for example `3_193310933_A_G`). The `chr` prefix is removed, and an ALT such as `A,T` is split into one row per allele.
- **Consequence:** `consequence` is VEP's most severe consequence over all transcripts. `gene` and `transcript` come from a transcript that carries this most severe consequence: the canonical protein-coding one when possible. In overlapping genes, this picks the gene where the strongest effect happens. For example, the CRELD1 test variants are only intronic or downstream in PRRT3, so `gene` = CRELD1. `genes_affected` lists every gene the variant touches. Every transcript and its terms are kept in `all_transcript_consequences`.
- **Allele frequency:** exome and genome counts are added:

  $$AF = \frac{AC_{exome} + AC_{genome}}{AN_{exome} + AN_{genome}}$$

  The same formula is applied to each genetic-ancestry group (afr, amr, asj, eas, fin, mid, nfe, sas, ...). $AF_{popmax} = \max_g AF_g$. Sex-specific groups (XX/XY) and the small HGDP/1000 Genomes sub-cohorts in v4 genomes (e.g. `hgdp:yoruba`) are left out.
- **ClinVar:** a classification is copied only when the alleles match. `clinvar_match` records how:
  - `exact`: ClinVar's REF/ALT or canonical SPDI equal ours.
    Indels are compared as edits of the reference, so `A>AC` in the VCF matches ClinVar's `CC>CCC`. This needs ClinVar's SPDI, which is GRCh38 only, so GRCh37 indels can end up `position_only`.
  - `hgvs_match`: SNVs only. The record's `c.X>Y` uses our bases or their reverse complement.
  - `position_only`: a record exists at the position but for another or unconfirmed allele. The significance stays NA, and the record is listed in `clinvar_position_records`.
- **Several matching records:** a variant can be in more than one ClinVar record. For example, rs334 has its own HbS record and also appears inside haplotype records, which are often classified "other". The chosen record is a single-variant record first, then the one with the most review stars, then one with an informative classification (not "other" or "not provided"). All matching records are listed in `clinvar_position_records` as `accession=classification(stars)`.
- **Review stars:** practice guideline = 4, expert panel = 3, multiple submitters with no conflicts = 2, single submitter or conflicting = 1, no assertion criteria = 0.

### Missing data

- Missing annotations stay **NA**. A variant not found in gnomAD gets `gnomad_af = NA` with `gnomad_status = not_found`, never 0. A variant not in ClinVar gets `clinvar_significance = NA`, never "benign". Module 4 decides how to score these cases.
- `missing_data_flag` is True when any annotation is missing. `missing_fields` says which one and why, for example `gnomad_af(not_found);clinvar(not_found)`.
- On API errors, timeouts and HTTP 429/5xx, a request is retried up to 4 times with waits of 2, 4 and 8 s, or the server's `Retry-After`. If it still fails, the fields stay NA and the status column says `api_error: ...`. If VEP rejects a whole batch, the variants are re-sent one at a time, so one faulty record does not block the others.

### Provenance

Each row has `annotation_sources` (server or dataset per source) and `annotation_date`. `*_provenance.json` records the query date, the server and dataset for each build, the Ensembl release and the counts per status. ClinVar and gnomAD change over time, so results depend on the query date.

### Data protection

Only chromosome, position, REF and ALT are sent to the public APIs. Sample IDs and genotypes are never sent. Annotated EGA output is EGA-derived data. It stays in `data/processed/ega/`, which is gitignored, and is never committed.

### Tests

```bash
python -m pytest tests/test_annotation.py -v   # tests with mocked API replies, no internet
python tests/smoke_test_live.py                # live check with a public variant (HBB rs334)
```
