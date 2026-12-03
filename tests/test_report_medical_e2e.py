"""End-to-end tests for the report-medical command.

Flow under test: classifier input (+ optional metadata JSON) -> Report -> HTML.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import pytest

from hoshi.command import report_medical
from hoshi.lib.pathogen import DEFAULT_PATHOGEN_SHEET, SAMPLE_TYPES

_EMU_TSV = "test_data/emu_output/test_ind/sample01/sample01_rel-abundance.tsv"
_SAVONT_DIR = "test_data/savont_output/test_ind/savont-out-sample01"


def _args(input_path: str, output: Path, **overrides) -> argparse.Namespace:
    defaults = dict(
        input=input_path,
        input_format="emu",
        metadata=None,
        pathogen_sheet=str(DEFAULT_PATHOGEN_SHEET),
        top=5,
        output=str(output),
        pdf=False,
        output_pdf=None,
        classifier=None,
        reference_db=None,
        conclusion=None,
        result=None,
        sample_type=None,
    )
    defaults.update(overrides)
    return argparse.Namespace(**defaults)


def _write_metadata(tmp_path: Path, data: dict) -> Path:
    p = tmp_path / "meta.json"
    p.write_text(json.dumps(data), encoding="utf-8")
    return p


# ─── e2e EMU, no metadata (N/A fallback) ─────────────────────────────


def test_e2e_emu_without_metadata_falls_back_to_na(tmp_path):
    out = tmp_path / "report.html"
    exit_code = report_medical.run(_args(_EMU_TSV, out))

    assert exit_code == 0
    html = out.read_text(encoding="utf-8")
    # Missing clinical fields fall back to N/A.
    assert "N/A" in html
    # Organisms derived from the classifier output.
    assert "Clostridioides difficile" in html
    # Bacterial DNA result label replaces the old "Conclusion:" wording.
    assert "Bacterial DNA:" in html
    # Auto-derived result: a non-commensal organism (C. difficile) is present,
    # so the bacterial-DNA result resolves to PATHOGEN DETECTED.
    assert "PATHOGEN DETECTED" in html


# ─── e2e EMU, with metadata JSON ─────────────────────────────────────


def test_e2e_emu_with_metadata(tmp_path):
    meta = _write_metadata(
        tmp_path,
        {
            "report_metadata": {
                "report_id": "16S-2026-000184",
                "report_date": "24 Aug 2026 09:15",
                "patient_id": "HN-123456",
                "patient_name": "Somsri Chaiyaphum",
                "dob": "14 Mar 1978",
                "age": "48",
                "gender": "Female",
                "specimen_id": "SP-26-001842",
                "specimen_type": "Synovial fluid",
                "collection_date": "23 Aug 2026",
                "received_date": "23 Aug 2026 16:40",
                "ordering_physician": "Dr. Anong Wattana",
                "healthcare_provider": "Bangkok Central Hospital",
                "reason_for_testing": "Suspected septic arthritis",
                "test_performed": "Full-length 16S rRNA bacterial detection",
                "conclusion": "pathogen_detected",
                "authorized_by": "Dr. Smith",
            }
        },
    )
    out = tmp_path / "report.html"
    exit_code = report_medical.run(_args(_EMU_TSV, out, metadata=str(meta)))

    assert exit_code == 0
    html = out.read_text(encoding="utf-8")
    assert "16S-2026-000184" in html
    assert "HN-123456" in html
    assert "PATHOGEN DETECTED" in html  # conclusion honored from JSON
    assert "Dr. Smith" in html
    # New clinical fields render from the metadata JSON.
    assert "Somsri Chaiyaphum" in html
    assert "14 Mar 1978" in html
    assert "Female" in html
    assert "23 Aug 2026 16:40" in html
    assert "Dr. Anong Wattana" in html
    assert "Bangkok Central Hospital" in html
    assert "Suspected septic arthritis" in html
    assert "Full-length 16S rRNA bacterial detection" in html
    # report_date sourced from metadata (not the datetime.now() fallback).
    assert "24 Aug 2026 09:15" in html

def test_e2e_grouped_metadata_shape_flattens_and_renders(tmp_path):
    # Grouped JSON: report_metadata + method groups, qc_items at top level.
    meta = _write_metadata(
        tmp_path,
        {
            "report_metadata": {
                "report_id": "16S-2026-000184",
                "report_date": "24 Aug 2026 09:15",
                "conclusion": "pathogen_detected",
                "patient_id": "HN-123456",
                "patient_name": "Somsri Chaiyaphum",
                "specimen_id": "SP-26-001842",
                "specimen_type": "Synovial fluid",
                "collection_date": "23 Aug 2026",
                "healthcare_provider": "Bangkok Central Hospital",
                "ordering_physician": "Dr. Anong Wattana",
                "authorized_by": "Dr. Smith",
            },
            "method": {
                "reference_db": "16S ref DB v2026.08",
                "method": "Broad-range 16S amplification and classification.",
            },
            "qc_items": [{"name": "Read quality", "status": "pass"}],
        },
    )
    out = tmp_path / "report.html"
    exit_code = report_medical.run(_args(_EMU_TSV, out, metadata=str(meta)))

    assert exit_code == 0
    html = out.read_text(encoding="utf-8")
    # Fields from report_metadata group.
    assert "16S-2026-000184" in html
    assert "HN-123456" in html
    assert "Somsri Chaiyaphum" in html
    assert "Bangkok Central Hospital" in html
    assert "Dr. Anong Wattana" in html
    assert "Dr. Smith" in html
    assert "PATHOGEN DETECTED" in html
    assert "24 Aug 2026 09:15" in html
    # Fields from method group.
    assert "16S ref DB v2026.08" in html
    assert "Broad-range 16S amplification" in html


# ─── e2e classifier / reference-db flags ─────────────────────────────


def test_e2e_classifier_and_reference_db_flags_render(tmp_path):
    out = tmp_path / "report.html"
    exit_code = report_medical.run(
        _args(
            _SAVONT_DIR,
            out,
            input_format="savont",
            classifier="savont",
            reference_db="silva_138_savont_db",
        )
    )

    assert exit_code == 0
    html = out.read_text(encoding="utf-8")
    assert "<th style=\"width:170px\">Classifier</th><td>savont</td>" in html
    assert "silva_138_savont_db" in html


def test_e2e_classifier_row_hidden_when_absent(tmp_path):
    out = tmp_path / "report.html"
    assert report_medical.run(_args(_EMU_TSV, out)) == 0
    html = out.read_text(encoding="utf-8")
    assert ">Classifier</th>" not in html
    assert "Validated bacterial 16S reference database" in html


def test_e2e_flags_override_metadata_json(tmp_path):
    meta = _write_metadata(
        tmp_path,
        {
            "report_metadata": {
                "report_id": "R1",
                "patient_id": "P1",
                "specimen_id": "S1",
                "specimen_type": "Blood",
                "collection_date": "01 Jan 2026",
                "classifier": "json-classifier",
            },
            "method": {"reference_db": "json-db"},
        },
    )
    out = tmp_path / "report.html"
    exit_code = report_medical.run(
        _args(
            _EMU_TSV,
            out,
            metadata=str(meta),
            classifier="emu",
            reference_db="emu_db_v3",
        )
    )

    assert exit_code == 0
    html = out.read_text(encoding="utf-8")
    assert "emu_db_v3" in html
    assert "json-db" not in html
    assert "json-classifier" not in html


def test_parser_accepts_classifier_and_reference_db():
    parser = argparse.ArgumentParser()
    sub = parser.add_subparsers()
    report_medical.build_parser(sub)
    args = parser.parse_args(
        ["report-medical", "in", "--classifier", "savont", "--reference-db", "db"]
    )
    assert args.classifier == "savont"
    assert args.reference_db == "db"
    assert args.top == 10


def test_e2e_report_date_falls_back_when_absent(tmp_path):
    # No report_date in metadata -> template still renders a Reported line
    # (datetime.now() fallback), and the new fields fall back to N/A.
    meta = _write_metadata(
        tmp_path,
        {
            "report_metadata": {
                "report_id": "16S-2026-000199",
                "patient_id": "HN-999",
                "specimen_id": "SP-26-000199",
                "specimen_type": "Blood",
                "collection_date": "01 Sep 2026",
            }
        },
    )
    out = tmp_path / "report.html"
    exit_code = report_medical.run(_args(_EMU_TSV, out, metadata=str(meta)))

    assert exit_code == 0
    html = out.read_text(encoding="utf-8")
    assert "Reported:" in html
    # Absent optional fields render as N/A.
    assert "N/A" in html


# ─── e2e Savont, sequence identity -> identity ───────────────────────


def test_e2e_savont_populates_identity_from_sequence_identity(tmp_path):
    out = tmp_path / "report.html"
    exit_code = report_medical.run(
        _args(_SAVONT_DIR, out, input_format="savont")
    )

    assert exit_code == 0
    html = out.read_text(encoding="utf-8")
    assert "Clostridioides difficile" in html
    # Savont provides per-species sequence identity -> identity column not all "N/A".
    # (Exact value depends on fixture; assert at least one percent-looking cell.)
    assert "%" in html or "99" in html or "100" in html


def test_e2e_top_limits_organisms(tmp_path):
    out = tmp_path / "report.html"
    exit_code = report_medical.run(_args(_EMU_TSV, out, top=2))
    assert exit_code == 0
    html = out.read_text(encoding="utf-8")
    # Only 2 organism rows -> the 3rd-ranked species should be absent.
    assert "Clostridioides difficile" in html
    assert "Lactiplantibacillus plantarum" not in html


# ─── error handling ──────────────────────────────────────────────────


def test_e2e_missing_input_returns_error(tmp_path, capsys):
    out = tmp_path / "report.html"
    exit_code = report_medical.run(_args("test_data/nope.tsv", out))
    assert exit_code == 1
    assert not out.exists()
    assert "not found" in capsys.readouterr().err.lower()


def test_e2e_missing_metadata_file_returns_error(tmp_path, capsys):
    out = tmp_path / "report.html"
    exit_code = report_medical.run(
        _args(_EMU_TSV, out, metadata=str(tmp_path / "absent.json"))
    )
    assert exit_code == 1
    assert "metadata file not found" in capsys.readouterr().err.lower()


# ─── PDF output ──────────────────────────────────────────────────────


def _is_pdf(path: Path) -> bool:
    return path.is_file() and path.read_bytes().startswith(b"%PDF")


def test_e2e_no_pdf_by_default(tmp_path):
    out = tmp_path / "report.html"
    exit_code = report_medical.run(_args(_EMU_TSV, out))

    assert exit_code == 0
    assert out.is_file()
    assert not out.with_suffix(".pdf").exists()


def test_e2e_pdf_written_via_flag_and_custom_path(tmp_path):
    # --pdf writes a PDF next to the HTML; --output-pdf implies --pdf and
    # writes to the given path.
    flag_html = tmp_path / "flag.html"
    assert report_medical.run(_args(_EMU_TSV, flag_html, pdf=True)) == 0
    assert _is_pdf(flag_html.with_suffix(".pdf"))

    custom_html = tmp_path / "custom.html"
    custom_pdf = tmp_path / "custom" / "medical.pdf"
    assert (
        report_medical.run(
            _args(_EMU_TSV, custom_html, output_pdf=str(custom_pdf))
        )
        == 0
    )
    assert _is_pdf(custom_pdf)



# ─── e2e empty input (no organisms) ──────────────────────────────────


def test_e2e_empty_input_renders_not_detected(tmp_path):
    cases = (
        ("savont", "test_data/savont_output/test_ind/savont-out-negative01"),
        ("emu", "test_data/emu_output/empty/empty_rel-abundance.tsv"),
    )
    for fmt, path in cases:
        out = tmp_path / f"{fmt}.html"
        exit_code = report_medical.run(_args(path, out, input_format=fmt))

        assert exit_code == 0
        assert "NOT DETECTED" in out.read_text(encoding="utf-8")


def test_e2e_conclusion_flag_marks_failed_sample(tmp_path):
    out = tmp_path / "failed.html"
    exit_code = report_medical.run(
        _args(
            "test_data/savont_output/test_ind/savont-out-negative01",
            out,
            input_format="savont",
            conclusion="test_failed",
        )
    )

    assert exit_code == 0
    html = out.read_text(encoding="utf-8")
    assert "INSUFFICIENT READS" in html
    assert "Bacterial DNA:" not in html
    assert "too few reads passed quality filtering" in html
    assert "Reads after quality/length filter" in html
    assert "NOT DETECTED" not in html
    assert "FAIL" in html


def test_e2e_failed_sample_without_input_renders_test_failed(tmp_path):
    # A sample that failed before classification has no classifier output.
    out = tmp_path / "failed.html"
    metadata = _write_metadata(
        tmp_path, {"qc_items": [{"name": "Reads after 03_chopper: 0", "status": "fail"}]}
    )
    exit_code = report_medical.run(
        _args(None, out, input_format="savont", conclusion="test_failed", metadata=str(metadata))
    )

    assert exit_code == 0
    html = out.read_text(encoding="utf-8")
    assert "INSUFFICIENT READS" in html
    assert "Reads after 03_chopper: 0" in html
    assert "NOT DETECTED" not in html


def test_e2e_missing_input_without_test_failed_returns_error(tmp_path, capsys):
    out = tmp_path / "report.html"
    exit_code = report_medical.run(_args(None, out, conclusion="not_detected"))

    assert exit_code == 1
    assert not out.exists()
    assert "--conclusion test_failed" in capsys.readouterr().err


def test_parser_accepts_missing_input():
    parser = argparse.ArgumentParser()
    report_medical.build_parser(parser.add_subparsers())
    args = parser.parse_args(["report-medical", "--conclusion", "test_failed"])
    assert args.input is None


def test_e2e_result_flag_replaces_result_label(tmp_path):
    out = tmp_path / "failed.html"
    exit_code = report_medical.run(
        _args(
            "test_data/savont_output/test_ind/savont-out-negative01",
            out,
            input_format="savont",
            conclusion="test_failed",
            result="LOW READ COUNT",
        )
    )

    assert exit_code == 0
    html = out.read_text(encoding="utf-8")
    assert '<span class="conclusion status-danger">LOW READ COUNT</span>' in html
    assert "INSUFFICIENT READS" not in html


def test_e2e_conclusion_flag_overrides_auto_derived(tmp_path):
    out = tmp_path / "report.html"
    exit_code = report_medical.run(_args(_EMU_TSV, out, conclusion="not_detected"))

    assert exit_code == 0
    assert "NOT DETECTED" in out.read_text(encoding="utf-8")



# ─── e2e sample site (site-aware pathogen classification) ────────────


def test_e2e_sample_type_flag_adds_site_context(tmp_path):
    out = tmp_path / "report.html"
    assert report_medical.run(_args(_EMU_TSV, out, sample_type="gut", top=10)) == 0
    html = out.read_text(encoding="utf-8")
    assert "Classification site</span><span class=\"field-value\">Stool / gut</span>" in html
    assert "Commensal at Stool / gut" in html
    # C. difficile is pathogenic in the gut, so the result is still a pathogen.
    assert "Pathogenic at Stool / gut" in html
    assert "PATHOGEN DETECTED" in html
    # Salmonella / Yersinia are high-consequence -> star legend shown.
    assert "High-consequence pathogen." in html


def test_e2e_sterile_specimen_from_metadata(tmp_path):
    meta = _write_metadata(
        tmp_path,
        {
            "report_metadata": {
                "report_id": "R1",
                "patient_id": "P1",
                "specimen_id": "S1",
                "specimen_type": "Synovial fluid",
                "collection_date": "01 Jan 2026",
            }
        },
    )
    out = tmp_path / "report.html"
    assert report_medical.run(_args(_EMU_TSV, out, metadata=str(meta))) == 0
    html = out.read_text(encoding="utf-8")
    assert "Sterile body fluid (sterile)" in html
    assert "Sterile site; listed as commensal" in html
    assert "PATHOGEN DETECTED" in html


def test_e2e_unrecognised_specimen_warns_and_uses_unknown(tmp_path, capsys):
    meta = _write_metadata(
        tmp_path,
        {
            "report_metadata": {
                "report_id": "R1",
                "patient_id": "P1",
                "specimen_id": "S1",
                "specimen_type": "Mystery swab",
                "collection_date": "01 Jan 2026",
            }
        },
    )
    out = tmp_path / "report.html"
    assert report_medical.run(_args(_EMU_TSV, out, metadata=str(meta))) == 0
    assert "Mystery swab" in capsys.readouterr().err
    html = out.read_text(encoding="utf-8")
    assert "Classification site</span><span class=\"field-value\">Not specified</span>" in html
    assert "No site context: the general class applies" in html
    assert "Site not specified" not in html


def test_parser_sample_type_validates_choices():
    parser = argparse.ArgumentParser()
    sub = parser.add_subparsers()
    report_medical.build_parser(sub)
    assert parser.parse_args(["report-medical", "in", "--sample-type", "blood"]).sample_type == "blood"
    assert parser.parse_args(["report-medical", "in"]).sample_type is None
    with pytest.raises(SystemExit):
        parser.parse_args(["report-medical", "in", "--sample-type", "moon"])



def test_help_lists_every_sample_site_and_alias(capsys):
    parser = argparse.ArgumentParser()
    sub = parser.add_subparsers()
    report_medical.build_parser(sub)
    with pytest.raises(SystemExit):
        parser.parse_args(["report-medical", "--help"])
    out = capsys.readouterr().out
    for st in SAMPLE_TYPES.values():
        assert f"  {st.name} " in out
    assert "synovial fluid" in out
    assert "Blood (sterile)" in out
