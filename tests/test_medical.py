"""Tests for the medical Report intermediate and its Jinja2 rendering path.

Covers the flow: inputs -> Report (intermediate) -> flatten -> HTML.
"""

from __future__ import annotations

import pandas as pd
import pytest
from medical_html import fields, organism_rows, result_label

from hoshi.command.report_medical import generate_medical_report_from_report
from hoshi.lib.experiment import SummarizedExperiment
from hoshi.lib.medical import (
    build_medical_report,
    report_to_medical_data,
)
from hoshi.lib.pathogen import DEFAULT_PATHOGEN_SHEET, NOT_LISTED_CALL, SAMPLE_TYPES, PathogenDB
from hoshi.lib.report import Report


def _make_experiment() -> SummarizedExperiment:
    """A 3-OTU (+1 meta row) single-sample per-OTU experiment.

    Feature index is per-OTU; tax_id (incl. the ``unmapped`` meta sentinel)
    lives in row_data.
    """
    # Rows are deliberately out of abundance order, with the meta row in the
    # middle, so sorting and meta-row removal are both exercised.
    otu_ids = ["s1:ASV2", "s1:ASV3", "s1:ASV0", "s1:ASV1"]
    abundance = pd.DataFrame({"s1": [0.1, 0.05, 0.6, 0.3]}, index=otu_ids)
    row_data = pd.DataFrame(
        {
            "tax_id": ["1351", "unmapped", "1496", "562"],
            "species": [
                "Enterococcus faecalis",
                "",
                "Clostridioides difficile",
                "Escherichia coli",
            ],
        },
        index=otu_ids,
    )
    return SummarizedExperiment(
        assays={"abundance": abundance},
        row_data=row_data,
        col_data=pd.DataFrame(index=["s1"]),
    )


_CLINICAL = {
    "report_id": "16S-2026-000184",
    "patient_id": "HN-123456",
    "specimen_id": "SP-26-001842",
    "specimen_type": "Synovial fluid",
    "collection_date": "23 Aug 2026",
    "conclusion": "pathogen_detected",
}


# ─── report_to_medical_data (flatten) ────────────────────────────────


def test_flatten_derives_organisms_sorted_and_drops_meta_rows():
    report = build_medical_report(_make_experiment(), clinical=_CLINICAL)
    data = report_to_medical_data(report)

    # 'unmapped' meta row dropped; sorted by abundance desc.
    assert [(o["name"], o["abundance"]) for o in data["organisms"]] == [
        ("Clostridioides difficile", 60.0),
        ("Escherichia coli", 30.0),
        ("Enterococcus faecalis", 10.0),
    ]


def test_flatten_combines_pathogens_and_sequence_identity_at_render_time():
    c_diff = {"category": "opportunistic", "counts_as_pathogen": True}
    report = build_medical_report(
        _make_experiment(),
        clinical=_CLINICAL,
        pathogens={"1496": c_diff},
        sequence_identity={"s1:ASV0": 99.8},
    )
    data = report_to_medical_data(report)
    by_name = {o["name"]: o for o in data["organisms"]}

    assert by_name["Clostridioides difficile"]["pathogen"] == c_diff
    assert by_name["Clostridioides difficile"]["identity"] == pytest.approx(99.8)
    # No sequence identity for this tax_id -> identity stays None.
    assert by_name["Escherichia coli"]["identity"] is None
    # No pathogen entry for this tax_id -> the not-listed call.
    assert by_name["Enterococcus faecalis"]["pathogen"] == NOT_LISTED_CALL.to_dict()


def test_flatten_without_pathogens_leaves_classification_disabled():
    report = build_medical_report(_make_experiment(), clinical=_CLINICAL)
    data = report_to_medical_data(report)
    assert all(o["pathogen"] is None for o in data["organisms"])


def test_flatten_top_limits_organisms():
    report = build_medical_report(_make_experiment(), clinical=_CLINICAL)
    data = report_to_medical_data(report, top=2)
    assert [(o["name"], o["abundance"]) for o in data["organisms"]] == [
        ("Clostridioides difficile", 60.0),
        ("Escherichia coli", 30.0),
    ]


def test_flatten_requires_clinical_fields():
    report = Report(experiment=_make_experiment(), metadata={"report_id": "x"})
    with pytest.raises(ValueError, match="Missing required clinical fields"):
        report_to_medical_data(report)


def test_flatten_new_optional_fields_default_to_none():
    report = build_medical_report(_make_experiment(), clinical=_CLINICAL)
    data = report_to_medical_data(report)

    for key in (
        "patient_name",
        "dob",
        "age",
        "gender",
        "received_date",
        "ordering_physician",
        "healthcare_provider",
        "reason_for_testing",
        "test_performed",
        "report_date",
    ):
        assert data[key] is None


# ─── end-to-end render ───────────────────────────────────────────────


def test_render_from_report_produces_html_with_report_values():
    report = build_medical_report(
        _make_experiment(),
        clinical=_CLINICAL,
        pathogens={"1496": {"category": "opportunistic", "counts_as_pathogen": True}},
        sequence_identity={"s1:ASV0": 99.8},
        qc_items=[{"name": "Read quality", "status": "pass"}],
    )
    html = generate_medical_report_from_report(report, report_date="31 Aug 2026")

    assert fields(html)["Report ID"] == "16S-2026-000184"
    assert fields(html)["Reported"] == "31 Aug 2026"
    assert result_label(html) == "PATHOGEN DETECTED"
    rows = {r["name"]: r for r in organism_rows(html)}
    assert rows["Clostridioides difficile"]["identity"] == "99.8"
    assert rows["Escherichia coli"]["identity"] == "N/A"


def test_render_shows_class_subclass_and_key():
    gut = SAMPLE_TYPES["gut"]
    clinical = dict(_CLINICAL, sample_site=gut.label, sample_site_sterile=False)
    report = build_medical_report(
        _make_experiment(),
        clinical=clinical,
        pathogens=PathogenDB.from_csv(DEFAULT_PATHOGEN_SHEET).classify_all(gut),
    )
    html = generate_medical_report_from_report(report, report_date="31 Aug 2026")

    assert fields(html)["Classification site"] == "Stool / gut"
    # Rendered as "Class (subclass)".
    calls = {r["name"]: r["classification"] for r in organism_rows(html)}
    assert calls["Escherichia coli"] == "Commensal (Commensal at Stool / gut)"
    assert calls["Clostridioides difficile"] == "Opportunistic (Pathogenic at Stool / gut)"
    assert "Commensal at site: the organism is normal flora" in html
