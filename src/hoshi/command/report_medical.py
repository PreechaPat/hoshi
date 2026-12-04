"""Generate a 16S rRNA medical detection report as HTML — end to end.

Consumes a single-sample classifier output (EMU ``*_rel-abundance.tsv`` file or
a Savont output directory) plus an optional clinical metadata JSON, builds a
:class:`Report` intermediate (organisms derived from the experiment; clinical
fields carried in ``Report.metadata``), and renders a clinical-style HTML
report via Jinja2 in a single step.

    inputs -> _load_experiment -> build_medical_report -> Report
           -> report_to_medical_data -> Jinja2 -> HTML

The metadata JSON is optional; any omitted clinical field is passed to the
template as ``None`` and the template renders its own fallback (``"N/A"`` for
identifying fields, a blank signature line for ``authorized_by``).
"""

from __future__ import annotations

import argparse
import json
import sys
import textwrap
from datetime import datetime
from pathlib import Path

import pandas as pd
from jinja2 import Environment, FileSystemLoader, select_autoescape

from hoshi.lib.experiment import SummarizedExperiment
from hoshi.lib.medical import build_medical_report, report_to_medical_data
from hoshi.lib.pathogen import (
    DEFAULT_PATHOGEN_SHEET,
    SAMPLE_TYPES,
    UNKNOWN_SAMPLE_TYPE,
    PathogenDB,
    SampleType,
    describe_sample_types,
    determine_conclusion,
    resolve_sample_type,
)
from hoshi.lib.report import Report

_TEMPLATE_DIR = Path(__file__).parent / "templates"
_REPORT_TEMPLATE = "medical/medical_report.html.j2"

_SUPPORTED_INPUT_FORMATS = ("savont", "emu")

# Rows in the organism table when --top is not given.
DEFAULT_TOP = 10

# Report-level results. ``test_failed`` is never auto-derived: a calling
# pipeline sets it (--conclusion) for a sample that did not complete analysis,
# so an empty input is not reported as a clean negative.
_CONCLUSIONS = ("pathogen_detected", "organism_detected", "not_detected", "test_failed")

# Clinical fields sourced from the metadata JSON. Missing ones are passed to the
# template as ``None``; the template owns all presentation defaults (``N/A`` for
# identifying fields, a blank signature line for ``authorized_by``).
_CLINICAL_KEYS = (
    # Report identity
    "report_id",
    "report_date",
    # Patient
    "patient_id",
    "patient_name",
    "dob",
    "age",
    "gender",
    # Specimen
    "specimen_id",
    "specimen_type",
    "collection_date",
    "received_date",
    # Ordering / provider
    "ordering_physician",
    "healthcare_provider",
    "reason_for_testing",
    "test_performed",
    # Report-level result / method
    "status",
    "conclusion",
    "result",
    "classifier",
    "reference_db",
    "method",
    "authorized_by",
)


def generate_medical_report(data: dict, report_date: str | None = None) -> str:
    """Render the medical report HTML from a data dict.

    Parameters
    ----------
    data : dict
        Report data containing patient info, organisms, QC, etc.
    report_date : str, optional
        Override the report date. Defaults to current date/time.
    """
    env = Environment(
        loader=FileSystemLoader(str(_TEMPLATE_DIR)),
        autoescape=select_autoescape(enabled_extensions=("html", "j2"), default_for_string=True),
    )
    template = env.get_template(_REPORT_TEMPLATE)

    if report_date is None:
        report_date = data.get("report_date") or datetime.now().strftime("%d %b %Y %H:%M")

    # Build QC items list; default to a pass/pass pair when none supplied.
    conclusion = data.get("conclusion", "not_detected")
    qc_items = data.get("qc_items")
    if qc_items is None and conclusion == "test_failed":
        qc_items = [{"name": "Reads after quality/length filter", "status": "fail"}]
    elif qc_items is None:
        qc_items = [
            {"name": "Read quality", "status": "pass"},
            {"name": "Read support", "status": "pass"},
        ]

    return template.render(
        page_title="Full-Length 16S rRNA Bacterial Detection Report",
        report_id=data["report_id"],
        report_date=report_date,
        status=data.get("status", "Final"),
        patient_id=data["patient_id"],
        patient_name=data.get("patient_name"),
        dob=data.get("dob"),
        age=data.get("age"),
        gender=data.get("gender"),
        specimen_id=data["specimen_id"],
        specimen_type=data["specimen_type"],
        collection_date=data["collection_date"],
        received_date=data.get("received_date"),
        ordering_physician=data.get("ordering_physician"),
        healthcare_provider=data.get("healthcare_provider"),
        reason_for_testing=data.get("reason_for_testing"),
        test_performed=data.get("test_performed"),
        conclusion=conclusion,
        result=data.get("result"),
        organisms=data.get("organisms", []),
        qc_items=qc_items,
        classifier=data.get("classifier"),
        reference_db=data.get("reference_db"),
        method=data.get("method"),
        authorized_by=data.get("authorized_by"),
        sample_site=data.get("sample_site"),
        sample_site_sterile=data.get("sample_site_sterile", False),
    )


def generate_medical_report_from_report(
    report: Report,
    *,
    report_date: str | None = None,
    top: int | None = None,
) -> str:
    """Render the medical report HTML from a :class:`Report` intermediate.

    This is the ``inputs -> Report -> Jinja2`` path: the ``Report`` is flattened
    into the render dict (organisms derived from the experiment, clinical fields
    and pathogenicity combined from ``metadata``), then handed to
    :func:`generate_medical_report`.
    """
    data = report_to_medical_data(report, top=top)
    return generate_medical_report(data, report_date=report_date)


def _load_experiment(input_format: str, input_path: Path) -> SummarizedExperiment:
    """Load a single-sample classifier output into a SummarizedExperiment."""
    # Imported lazily to keep the heavy ingress deps off the JSON-only path.
    from hoshi.lib.ingress import (  # noqa: PLC0415
        read_emu_abundance_into_summarizedexperiment,
        read_savont_abundance_into_summarizedexperiment,
    )

    if input_format == "emu":
        if not input_path.is_file():
            raise ValueError(f"EMU input must be a TSV file: {input_path}")
        return read_emu_abundance_into_summarizedexperiment(input_path)

    if input_format == "savont":
        if not input_path.is_dir():
            raise ValueError(f"Savont input must be a directory: {input_path}")
        return read_savont_abundance_into_summarizedexperiment(
            input_path, sample_name=input_path.name
        )

    raise ValueError(
        f"Unsupported input format '{input_format}'. "
        f"Supported: {', '.join(_SUPPORTED_INPUT_FORMATS)}"
    )


# Row-data columns a classifier reader produces, so an empty experiment renders
# through the same organism table code as a real one.
_EMPTY_TAXONOMY_COLUMNS = (
    "tax_id", "species", "genus", "family", "order", "class", "phylum", "superkingdom",
)


def _empty_experiment() -> SummarizedExperiment:
    """A single-sample experiment with no organisms, for a sample without classifier output."""
    features = pd.Index([], name="feature_id")
    assay = pd.DataFrame(index=features, columns=["sample"], dtype=float)
    return SummarizedExperiment(
        assays={"abundance": assay, "counts": assay.copy()},
        row_data=pd.DataFrame(index=features, columns=list(_EMPTY_TAXONOMY_COLUMNS)),
    )


# Top-level objects in the metadata JSON whose keys are flattened up to the
# clinical envelope. ``report_metadata`` carries the report/patient/specimen/
# provider fields (incl. authorized_by); ``method`` carries reference_db /
# method. Everything else (notably ``qc_items``) is left at the top level.
_METADATA_GROUPS = ("report_metadata", "method")


def _load_metadata(metadata_path: Path | None) -> dict:
    """Load the optional clinical metadata JSON and flatten it.

    The JSON groups clinical fields under ``report_metadata`` (report identity,
    patient, specimen, provider, authorized_by) and ``method`` (reference_db,
    method), with ``qc_items`` at the top level. This flattens those groups back
    into the flat clinical envelope the rest of the pipeline (and the template)
    consumes. A legacy flat JSON — no group objects — is accepted unchanged.
    Returns an empty dict when no path is given.
    """
    if metadata_path is None:
        return {}
    if not metadata_path.is_file():
        raise ValueError(f"Metadata file not found: {metadata_path}")
    with open(metadata_path, encoding="utf-8") as f:
        raw = json.load(f)
    if not isinstance(raw, dict):
        raise ValueError("Metadata JSON must be a JSON object.")
    return _flatten_metadata(raw)


def _flatten_metadata(raw: dict) -> dict:
    """Flatten the grouped metadata objects into a flat clinical dict.

    Keys inside ``report_metadata`` / ``method`` are lifted to the top level;
    any keys already at the top level (e.g. ``qc_items``, or fields from a
    legacy flat JSON) are preserved. Grouped keys take precedence on conflict.
    """
    flat = {key: value for key, value in raw.items() if key not in _METADATA_GROUPS}
    for group in _METADATA_GROUPS:
        section = raw.get(group)
        if section is None:
            continue
        if not isinstance(section, dict):
            raise ValueError(f"Metadata '{group}' must be a JSON object.")
        flat.update(section)
    return flat


def _load_pathogens(sheet_arg: str | None, sample_type: SampleType) -> dict[str, dict] | None:
    """Classify every sheet organism for this sample site.

    Returns ``None`` when no sheet is configured (disables the column). A
    configured-but-missing file is an error.
    """
    if not sheet_arg:
        return None
    return PathogenDB.from_csv(sheet_arg).classify_all(sample_type)


def _resolve_sample_type(cli_value: str | None, specimen_type: object) -> SampleType:
    """Pick the sample site used for classification.

    ``--sample-type`` wins (already validated by argparse). Otherwise the
    metadata ``specimen_type`` is mapped through the sample-type aliases; an
    unrecognised value falls back to unknown with a warning, so free-text
    specimen names never block a report.
    """
    if cli_value:
        return SAMPLE_TYPES[cli_value]
    resolved = resolve_sample_type(None if specimen_type is None else str(specimen_type))
    if resolved is None:
        print(
            f"Warning: specimen_type '{specimen_type}' is not a known sample site; "
            "classifying without a sample site. Pass --sample-type to set one "
            f"({', '.join(SAMPLE_TYPES)}).",
            file=sys.stderr,
        )
        return UNKNOWN_SAMPLE_TYPE
    return resolved


def _build_clinical(meta: dict, args: argparse.Namespace) -> dict:
    """Build the clinical envelope from metadata plus CLI overrides.

    Missing keys are passed through as ``None`` (not the literal ``"N/A"``).
    Presentation defaults are owned entirely by the Jinja2 template, which
    renders ``"N/A"`` for absent identifying fields and a blank signature line
    (``____``) for an absent ``authorized_by``.

    ``--classifier`` / ``--reference-db`` / ``--conclusion`` / ``--result`` let a
    calling pipeline stamp what it actually ran and the sample's outcome; when
    given they take precedence over the same fields in the metadata JSON.
    """
    clinical = {key: meta.get(key) for key in _CLINICAL_KEYS}
    for key in ("classifier", "reference_db", "conclusion", "result"):
        value = getattr(args, key, None)
        if value:
            clinical[key] = value
    return clinical


def _generate_pdf(html_content: str, output_path: Path) -> None:
    """Convert HTML to PDF using WeasyPrint.

    The medical template carries print/``@page`` CSS (margins, non-splitting
    tables, repeating footer) that WeasyPrint applies during conversion.
    """
    try:
        from weasyprint import HTML  # noqa: PLC0415
    except ImportError as exc:
        raise RuntimeError(
            "WeasyPrint is required for PDF generation. "
            "Install it with: pip install weasyprint"
        ) from exc

    HTML(string=html_content).write_pdf(str(output_path))


def _default_pdf_path(html_path: Path, pdf_arg: str | None) -> Path:
    """Resolve the PDF output path: explicit arg, else HTML path with .pdf suffix."""
    if pdf_arg:
        return Path(pdf_arg)
    return html_path.with_suffix(".pdf")


def run(args: argparse.Namespace) -> int:
    # Classifier output + optional metadata JSON -> Report -> HTML.
    # A sample with no classifier output (it failed earlier in the pipeline) can
    # only be reported as test_failed, so the input may be left out for that.
    if args.input is None and args.conclusion != "test_failed":
        print(
            "Error: no classifier input given. Pass the classifier output, or "
            "--conclusion test_failed for a sample that has none.",
            file=sys.stderr,
        )
        return 1
    input_path = Path(args.input) if args.input is not None else None
    if input_path is not None and not input_path.exists():
        print(f"Error: input not found: {input_path}", file=sys.stderr)
        return 1

    try:
        experiment = (
            _load_experiment(args.input_format, input_path)
            if input_path is not None
            else _empty_experiment()
        )
        meta = _load_metadata(Path(args.metadata) if args.metadata else None)
    except (ValueError, KeyError, FileNotFoundError, json.JSONDecodeError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1

    clinical = _build_clinical(meta, args)
    qc_items = meta.get("qc_items")

    sample_type = _resolve_sample_type(getattr(args, "sample_type", None), clinical.get("specimen_type"))
    clinical["sample_site"] = None if sample_type is UNKNOWN_SAMPLE_TYPE else sample_type.label
    clinical["sample_site_sterile"] = sample_type.sterile

    # Site-aware pathogen call per tax_id (see hoshi.lib.pathogen). Tax_ids not
    # in the sheet render as "Not listed". A missing sheet path disables the column.
    try:
        pathogens = _load_pathogens(getattr(args, "pathogen_sheet", None), sample_type)
    except ValueError as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1

    # Sequence identity is auto-extracted from the experiment inside build_medical_report
    # (Savont populates it; EMU does not), so we don't pull it out here.
    report = build_medical_report(
        experiment,
        clinical=clinical,
        pathogens=pathogens,
        qc_items=qc_items,
    )

    # Conclusion comes from --conclusion or the metadata JSON; auto-derive only
    # when neither sets it. It covers every organism: --top limits the rows
    # shown, not what the result is based on.
    data = report_to_medical_data(report)
    if clinical.get("conclusion") is None:
        report = report.with_metadata(
            conclusion=determine_conclusion(org["pathogen"] for org in data["organisms"])
        )

    try:
        html = generate_medical_report_from_report(report, top=args.top)
    except ValueError as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1

    output_path = Path(args.output)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text(html, encoding="utf-8")
    print(f"HTML report: {output_path}")

    # Optionally also render a PDF via WeasyPrint.
    if args.pdf or args.output_pdf:
        pdf_path = _default_pdf_path(output_path, args.output_pdf)
        pdf_path.parent.mkdir(parents=True, exist_ok=True)
        try:
            _generate_pdf(html, pdf_path)
        except RuntimeError as exc:
            print(f"Error: {exc}", file=sys.stderr)
            return 1
        print(f"PDF report:  {pdf_path}")

    return 0


def build_parser(subparsers: argparse._SubParsersAction) -> argparse.ArgumentParser:
    parser = subparsers.add_parser(
        "report-medical",
        help="Generate a 16S rRNA medical detection report as HTML (end to end).",
        description=textwrap.fill(
            "Generate a clinical-style HTML report for 16S rRNA bacterial detection. "
            "Consumes a single-sample classifier output (EMU *_rel-abundance.tsv file "
            "or a Savont output directory) plus an optional clinical metadata JSON, "
            "builds a Report intermediate, and renders HTML in one step. Missing "
            "clinical fields fall back to 'N/A' (an omitted authorized_by renders "
            "as a blank signature line).",
            width=79,
        ),
        epilog=(
            "Sample sites (--sample-type, or matched from specimen_type in the\n"
            "metadata JSON; case-insensitive, '_', '-' and spaces are interchangeable):\n"
            f"{describe_sample_types()}"
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "input",
        nargs="?",
        help=(
            "Classifier output path. For --input-format emu: an EMU "
            "*_rel-abundance.tsv file. For --input-format savont: a Savont output "
            "directory. May be omitted with --conclusion test_failed, for a "
            "sample that has no classifier output."
        ),
    )
    parser.add_argument(
        "--input-format",
        choices=_SUPPORTED_INPUT_FORMATS,
        default="savont",
        help="Classifier input format (default: savont).",
    )
    parser.add_argument(
        "-m",
        "--metadata",
        help=(
            "Path to an optional clinical metadata JSON. Fields are grouped "
            "under 'report_metadata' (report_id, patient_*, specimen_*, "
            "ordering_physician, healthcare_provider, authorized_by, ...) and "
            "'method' (reference_db, method), with 'qc_items' at the top level. "
            "Omitted fields fall back to 'N/A'."
        ),
    )
    parser.add_argument(
        "--classifier",
        help=(
            "Name of the taxonomic classifier that produced the input (e.g. "
            "'savont'), shown in the report's Analytical Evidence. Overrides "
            "'classifier' in the metadata JSON."
        ),
    )
    parser.add_argument(
        "--reference-db",
        help=(
            "Name of the reference database used for classification (e.g. a "
            "database file or directory name). Overrides 'reference_db' in the "
            "metadata JSON."
        ),
    )
    parser.add_argument(
        "--conclusion",
        choices=_CONCLUSIONS,
        help=(
            "Report-level result. Overrides 'conclusion' in the metadata JSON; "
            "auto-derived from the organisms when neither is set. Use "
            "'test_failed' for a sample that did not complete analysis."
        ),
    )
    parser.add_argument(
        "--result",
        help=(
            "Result label in the result box (after 'Bacterial DNA:', which is "
            "omitted for test_failed), e.g. 'INSUFFICIENT READS'. Replaces the "
            "default label for the "
            "conclusion (its colour still follows the conclusion). Overrides "
            "'result' in the metadata JSON."
        ),
    )
    parser.add_argument(
        "--sample-type",
        choices=tuple(SAMPLE_TYPES),
        help=(
            "Sample site used for pathogen classification (see the site list "
            "below). Overrides the site derived from 'specimen_type' in the "
            "metadata JSON. A sterile site (blood, csf, sterile_fluid) reports "
            "every listed organism as primary. Default: derived from "
            "specimen_type, else unknown (the sheet's general class is used "
            "without site context)."
        ),
    )
    parser.add_argument(
        "--pathogen-sheet",
        default=str(DEFAULT_PATHOGEN_SHEET),
        help=(
            "Path to the pathogen sheet CSV used to classify organisms "
            "(commensal / potential / opportunistic / primary, with pathogenic "
            "and commensal body sites), keyed by NCBI tax_id. Pass an empty "
            "value to disable the classification column (default: the sheet "
            "bundled with hoshi)."
        ),
    )
    parser.add_argument(
        "--top",
        type=int,
        default=DEFAULT_TOP,
        help=(
            f"Number of top organisms (rows) to show (default: {DEFAULT_TOP}). "
            "The result still covers every organism."
        ),
    )
    parser.add_argument(
        "-o",
        "--output",
        default="report_medical.html",
        help="Path to write the generated HTML report (default: report_medical.html).",
    )
    parser.add_argument(
        "--pdf",
        action="store_true",
        help="Also render a PDF (via WeasyPrint) next to the HTML output.",
    )
    parser.add_argument(
        "--output-pdf",
        help=(
            "Path to write the PDF report. Implies --pdf. Defaults to the HTML "
            "output path with a .pdf suffix."
        ),
    )

    parser.set_defaults(func=run)
    return parser
