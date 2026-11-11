"""Medical-report intermediate built on the :class:`Report` composite.

Flow (Option A — everything clinical lives in ``Report.metadata``):

    inputs (classifier output + clinical params)
        -> build_medical_report(...) -> Report        # intermediate
        -> report_to_medical_data(report) -> dict      # flattened for Jinja2
        -> template.render(**data)                     # HTML

Keeping the clinical envelope in ``metadata`` (rather than typed fields) means
the whole ``Report`` can be dumped to JSON later without a bespoke schema, and
per-organism signals such as the pathogen call can be layered in as a plain
``{tax_id: call dict}`` map (see :mod:`hoshi.lib.pathogen`) that is combined
with the experiment-derived organism table at render time.
"""

from __future__ import annotations

from typing import Any

import pandas as pd

from hoshi.lib.experiment import SummarizedExperiment, species_view
from hoshi.lib.pathogen import NOT_LISTED_CALL
from hoshi.lib.report import Report

# Clinical fields the medical template consumes, with render-time defaults.
# Required fields have a value of ``_REQUIRED`` sentinel and are validated.
_REQUIRED = object()

_CLINICAL_FIELDS: dict[str, Any] = {
    # Report identity
    "report_id": _REQUIRED,
    "report_date": None,
    # Patient
    "patient_id": _REQUIRED,
    "patient_name": None,
    "dob": None,
    "age": None,
    "gender": None,
    # Specimen
    "specimen_id": _REQUIRED,
    "specimen_type": _REQUIRED,
    "collection_date": _REQUIRED,
    "received_date": None,
    # Ordering / provider
    "ordering_physician": None,
    "healthcare_provider": None,
    "reason_for_testing": None,
    "test_performed": None,
    # Report-level result / method
    "status": "Final",
    "conclusion": "not_detected",
    "result": None,
    "classifier": None,
    "reference_db": None,
    "method": None,
    "authorized_by": None,
    # Pathogen classification context (see hoshi.lib.pathogen)
    "sample_site": None,
    "sample_site_sterile": False,
}


def build_medical_report(
    experiment: SummarizedExperiment,
    *,
    clinical: dict[str, Any] | None = None,
    pathogens: dict[str, dict[str, Any]] | None = None,
    qc_items: list[dict[str, str]] | None = None,
    sequence_identity: dict[str, float] | None = None,
) -> Report:
    """Build the ``Report`` intermediate for a medical report.

    Parameters
    ----------
    experiment : SummarizedExperiment
        The abundance/taxonomy container for the sample. Organisms are derived
        from this at render time (kept pure — never mutated here).
    clinical : dict, optional
        Clinical envelope (report_id, patient_id, specimen_*, conclusion, ...).
        Stored verbatim in ``Report.metadata``.
    pathogens : dict[str, dict], optional
        Per-``tax_id`` pathogen call (``PathogenCall.to_dict()``, from
        ``PathogenDB.classify_all``), combined with the organism table at render
        time. Stored under ``metadata["pathogens"]``. Tax_ids absent from the
        map are not listed in the sheet. ``None`` disables classification.
    qc_items : list[dict], optional
        QC rows (each ``{"name": ..., "status": "pass"|"fail"}``). Stored under
        ``metadata["qc_items"]``.
    sequence_identity : dict[str, float], optional
        Per-``tax_id`` estimated sequence identity (percent). When omitted it is
        auto-extracted from the experiment (Savont populates
        ``metadata["sequence_identity"]``; EMU does not). Surfaces as organism
        ``identity``.
    """
    metadata: dict[str, Any] = dict(clinical or {})
    if pathogens is not None:
        metadata["pathogens"] = dict(pathogens)
    if qc_items is not None:
        metadata["qc_items"] = list(qc_items)

    # Report.from_experiment auto-extracts sequence identity from the experiment;
    # an explicit ``sequence_identity`` argument (when given) overrides it.
    report = Report.from_experiment(experiment, metadata=metadata)
    if sequence_identity:
        report = report.with_sequence_identity(sequence_identity)
    return report


def _organisms_from_report(report: Report, *, top: int | None = None) -> list[dict]:
    """Derive the species-level organism table, combining pathogens.

    The experiment is per-OTU, so OTUs are rolled up to species via the shared
    :func:`hoshi.lib.experiment.species_view` (drops classifier meta rows,
    aggregates by ``tax_id``, sorts by abundance, trims to ``top``). Per-OTU
    estimated sequence identity is attached by ``to_dataframe`` and aggregated to
    the species with ``max()``. ``pathogen`` holds the call dict from
    ``metadata["pathogens"]`` keyed by ``tax_id``: the not-listed call when the
    tax_id is absent, ``None`` when classification is disabled.
    """
    df = report.experiment.to_dataframe(sequence_identity=report.sequence_identity or None)
    df = species_view(df, top=top)

    df = df[pd.to_numeric(df["abundance"], errors="coerce").notna()].copy()

    pathogens = report.metadata.get("pathogens")
    not_listed = NOT_LISTED_CALL.to_dict()

    organisms: list[dict] = []
    for _, row in df.iterrows():
        tax_id = str(row["tax_id"])

        # Fall back to genus when the classifier did not resolve a species. This
        # covers both an empty/NaN species and the literal "UNCLASSIFIED" sentinel
        # some classifiers (e.g. Savont) write when the closest reference hit did
        # not clear the species-level threshold.
        name = row.get("species", "")
        if not name or pd.isna(name) or str(name).strip().upper() == "UNCLASSIFIED":
            genus = row.get("genus", "Unknown")
            name = "Unknown" if pd.isna(genus) or not str(genus).strip() else genus

        identity = row.get("sequence_identity")
        has_identity = identity is not None and pd.notna(identity)
        organisms.append(
            {
                "name": str(name).strip(),
                "abundance": round(float(row["abundance"]) * 100, 2),
                "identity": round(float(identity), 1) if has_identity else None,
                "pathogen": None if pathogens is None else pathogens.get(tax_id, not_listed),
            }
        )

    return organisms


def report_to_medical_data(report: Report, *, top: int | None = None) -> dict:
    """Flatten a medical ``Report`` into the dict the template consumes.

    Required clinical fields (report_id, patient_id, specimen_id,
    specimen_type, collection_date) must be present in ``report.metadata`` —
    this mirrors the validation the JSON path performs.
    """
    meta = report.metadata

    missing = [
        key
        for key, default in _CLINICAL_FIELDS.items()
        if default is _REQUIRED and key not in meta
    ]
    if missing:
        raise ValueError(
            f"Missing required clinical fields in Report.metadata: {', '.join(missing)}"
        )

    data: dict[str, Any] = {}
    for key, default in _CLINICAL_FIELDS.items():
        data[key] = meta[key] if default is _REQUIRED else meta.get(key, default)

    data["organisms"] = _organisms_from_report(report, top=top)

    qc_items = meta.get("qc_items")
    if qc_items is not None:
        data["qc_items"] = list(qc_items)

    return data