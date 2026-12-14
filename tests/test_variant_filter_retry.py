"""Tests for the gnomAD retry and the repair step (pytest, no internet).

The gnomAD call is replaced by a fake that fails (like HTTP 429) the first
time(s) and then answers, so the tests only check our own logic.
"""

import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from modules import variant_filter  # noqa: E402
from modules.gnomad_annotation import GNOMAD_COLUMNS  # noqa: E402


def _row(status, af=pd.NA):
    row = {c: pd.NA for c in GNOMAD_COLUMNS}
    row["gnomad_status"] = status
    row["gnomad_af"] = af
    return row


def _fake_gnomad(failures_before_ok, af_by_key):
    calls = {"n": 0}

    def fake(table):
        calls["n"] += 1
        keys = list(table.drop_duplicates("variant_key")["variant_key"])
        ok = calls["n"] > failures_before_ok
        rows = {k: (_row("ok", af_by_key[k]) if ok else _row("api_error: HTTP 429"))
                for k in keys}
        out = pd.DataFrame.from_dict(rows, orient="index", columns=GNOMAD_COLUMNS)
        out.index.name = "variant_key"
        return out
    return fake, calls


def _table():
    return pd.DataFrame({"variant_key": ["1_1_A_C", "1_2_A_C", "1_3_A_C"]})


def test_retry_recovers_after_rate_limit(monkeypatch):
    fake, calls = _fake_gnomad(1, {"1_1_A_C": 0.5, "1_2_A_C": 0.0001, "1_3_A_C": 0.2})
    monkeypatch.setattr(variant_filter, "annotate_with_gnomad", fake)
    monkeypatch.setattr(variant_filter.time, "sleep", lambda s: None)
    result = variant_filter.annotate_gnomad_with_retry(_table(), rounds=3, wait=1)
    assert set(result["gnomad_status"]) == {"ok"}
    assert len(result) == 3 and calls["n"] == 2


def test_retry_gives_up_and_keeps_errors(monkeypatch):
    fake, _ = _fake_gnomad(99, {})
    monkeypatch.setattr(variant_filter, "annotate_with_gnomad", fake)
    monkeypatch.setattr(variant_filter.time, "sleep", lambda s: None)
    result = variant_filter.annotate_gnomad_with_retry(_table(), rounds=2, wait=1)
    assert variant_filter._is_api_error(result["gnomad_status"]).all()


def test_repair_drops_common_variants_and_keeps_rare(monkeypatch, tmp_path):
    fake, _ = _fake_gnomad(0, {"1_1_A_C": 0.5, "1_2_A_C": 0.0001, "1_3_A_C": pd.NA})
    monkeypatch.setattr(variant_filter, "annotate_with_gnomad", fake)
    monkeypatch.setattr(variant_filter.time, "sleep", lambda s: None)
    df = pd.DataFrame({
        "variant_key": ["1_1_A_C", "1_2_A_C", "1_3_A_C", "1_9_A_C"],
        "chromosome": ["1"] * 4, "vep_status": ["ok"] * 4,
        "consequence": ["missense_variant"] * 4,
        "gnomad_status": ["api_error: HTTP 429"] * 3 + ["ok"],
        "gnomad_af": [pd.NA, pd.NA, pd.NA, 0.001],
        "clinvar_significance": ["x"] * 4, "clinvar_status": ["ok"] * 4,
    })
    path = tmp_path / "candidate_variants.csv"
    df.to_csv(path, index=False)
    n_left = variant_filter.repair_file(path)
    out = pd.read_csv(path, dtype={"chromosome": str})
    assert n_left == 0
    assert "1_1_A_C" not in set(out["variant_key"])          # AF 0.5 is common: dropped
    assert {"1_2_A_C", "1_3_A_C", "1_9_A_C"} <= set(out["variant_key"])
    assert (tmp_path / "candidate_variants_before_repair.csv").exists()


def _finished_output(tmp_path, status):
    inp = tmp_path / "clean_variants.csv"
    inp.write_text("chromosome,position\n1,1\n")
    out = tmp_path / "candidate_variants.csv"
    pd.DataFrame({"variant_key": ["1_1_A_C"], "gnomad_status": [status]}).to_csv(out, index=False)
    return inp, out


def test_filter_file_resumes_when_gnomad_rows_failed(monkeypatch, tmp_path):
    inp, out = _finished_output(tmp_path, "api_error: HTTP 429")
    seen = []
    monkeypatch.setattr(variant_filter, "repair_file", lambda *a, **k: seen.append(a))
    monkeypatch.setattr(variant_filter, "run_filter",
                        lambda *a, **k: (_ for _ in ()).throw(AssertionError("full rerun")))
    variant_filter.filter_file(inp, out)
    assert len(seen) == 1


def test_filter_file_reruns_when_nothing_failed_or_forced(monkeypatch, tmp_path):
    inp, out = _finished_output(tmp_path, "ok")
    called = []

    def fake_run(*a, **k):
        called.append(1)
        raise RuntimeError("stop")
    monkeypatch.setattr(variant_filter, "run_filter", fake_run)
    for force in (False, True):
        try:
            variant_filter.filter_file(inp, out, force=force)
        except RuntimeError:
            pass
    assert len(called) == 2
