"""Pathogen classification — ``tax_id`` + sample site -> pathogen sheet -> call.

The pathogen sheet (``assets/pathogen_sheet.csv``, curated by TaxTriage) lists
organisms by NCBI ``taxid`` with a ``general_classification`` and the body sites
where each is known to be pathogenic or commensal. Classification is one-way:

    resolve_sample_type("Synovial fluid")        # -> SampleType "sterile_fluid"
    db = PathogenDB.from_csv(DEFAULT_PATHOGEN_SHEET)
    db.classify("817", sample_type)               # -> PathogenCall
    determine_conclusion([...calls...])           # -> "pathogen_detected" | ...

Rules (first match wins), for an organism listed in the sheet. The report shows
them as ``Class (subclass)``: the class is the sheet's general classification,
the subclass is the site-specific context.

1. Sterile sample site (blood, CSF, synovial/pleural/peritoneal/... fluid):
   every listed organism is reported as **primary** — "Primary (Sterile site;
   listed as commensal)".
2. No sample site given: keep the sheet class with no subclass (commensals show
   their normal-flora sites); counts as a pathogen when the class is
   primary/opportunistic/potential.
3. Sample site is one of the organism's ``pathogenic_sites``: keep the sheet
   class — "(Pathogenic at <site>)"; counts as a pathogen.
4. Sample site is one of its ``commensal_sites``: keep the sheet class —
   "(Commensal at <site>)"; does not count as a pathogen.
5. Otherwise: keep the sheet class — "(Not listed for <site>)"; counts as a
   pathogen when the class is primary/opportunistic/potential.

Organisms that are not in the sheet are "Not listed" and never count as a
pathogen. The report conclusion is ``pathogen_detected`` when any reported
organism counts as a pathogen, ``organism_detected`` when organisms were found
but none count, and ``not_detected`` when nothing was found.

Design decisions (agreed with the lab; change them here, not in callers):

- Site context is a subclass, not an override. TaxTriage turns any organism at
  one of its pathogenic sites into "primary"; we keep the curated class and
  show the site context beside it, so a reader sees both facts.
- Sterile sites (incl. blood) override everything to primary. Any organism in
  a sterile specimen is clinically significant. Trade-off: skin contaminants
  in blood (e.g. Cutibacterium, S. epidermidis) are reported as primary too;
  the subclass keeps their original class visible.
- Organisms missing from the sheet do not count as pathogens. Previously any
  unlisted organism made the result PATHOGEN DETECTED.
- No sample site defaults to "unknown": the sheet class alone decides. The
  report header says the classification site is not specified, so the
  subclass does not repeat it.
- One site vocabulary (``SampleType.sheet_sites``) matches sample sites to the
  sheet's raw site tokens. TaxTriage chains two normalizers that disagree
  (e.g. sputum vs mucus), so we do not port them.
"""

from __future__ import annotations

import textwrap
from collections.abc import Iterable
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any

import pandas as pd

# Columns the DB relies on. taxid + general_classification are required; the
# rest are optional and simply yield empty values when absent.
_REQUIRED_COLUMNS = ("taxid", "general_classification")

# The pathogen sheet ships with the package (see pyproject package-data), so the
# default resolves relative to this module rather than the process CWD. This
# keeps the default working when hoshi is installed as a wheel or run inside a
# container, where there is no repo-root ``assets/`` directory.
DEFAULT_PATHOGEN_SHEET = Path(__file__).resolve().parent.parent / "assets" / "pathogen_sheet.csv"

# Sheet classes, most to least severe. Anything else in the sheet (blank, typos)
# is read as "" and treated as unclassified.
CLASSES = ("primary", "opportunistic", "potential", "commensal")
PATHOGEN_CLASSES = frozenset({"primary", "opportunistic", "potential"})
NOT_LISTED = "not_listed"

# Site context (the subclass shown under the class).
SITE_STERILE = "sterile_site"
SITE_PATHOGENIC = "pathogenic_at_site"
SITE_COMMENSAL = "commensal_at_site"
SITE_NOT_LISTED = "not_listed_for_site"
SITE_UNKNOWN = "site_unknown"

# Typos seen in the sheet's site columns, fixed at load time so the CSV can be
# re-synced from TaxTriage verbatim.
_SITE_TOKEN_FIXES = {"abcess": "abscess"}


# ─── Sample types ────────────────────────────────────────────────────


@dataclass(frozen=True)
class SampleType:
    """A sample site the classifier understands.

    ``sheet_sites`` are the sheet site tokens this sample matches (e.g. a sputum
    sample matches ``sputum``, ``resp``, ``lung`` and ``mucus`` entries).
    ``sterile`` sites skip the site lookup: everything listed is primary.
    """

    name: str
    label: str
    sheet_sites: frozenset[str] = frozenset()
    sterile: bool = False
    aliases: tuple[str, ...] = ()


UNKNOWN_SAMPLE_TYPE = SampleType(name="unknown", label="Not specified")

_SAMPLE_TYPE_LIST = (
    # Sterile by lab decision (see module docstring); sheet_sites kept for reference.
    SampleType(
        "blood", "Blood", frozenset({"blood"}), sterile=True,
        aliases=("whole blood", "plasma", "serum", "blood culture"),
    ),
    SampleType(
        "csf", "CSF", sterile=True,
        aliases=("cerebrospinal fluid",),
    ),
    SampleType(
        "sterile_fluid", "Sterile body fluid", sterile=True,
        aliases=(
            "sterile", "synovial fluid", "joint fluid", "synovial", "pleural fluid",
            "peritoneal fluid", "ascitic fluid", "ascites", "pericardial fluid",
            "bone marrow",
        ),
    ),
    SampleType(
        "sputum", "Lower respiratory", frozenset({"sputum", "resp", "lung", "mucus"}),
        aliases=(
            "lower respiratory", "bal", "bronchoalveolar lavage", "tracheal aspirate",
            "endotracheal aspirate", "lung",
        ),
    ),
    SampleType(
        "nasal", "Upper respiratory", frozenset({"nasal", "sinus", "resp"}),
        aliases=("upper respiratory", "nose", "nasopharyngeal", "np swab", "sinus"),
    ),
    SampleType(
        "oral", "Oral", frozenset({"oral", "teeth"}),
        aliases=("mouth", "saliva", "dental", "teeth"),
    ),
    SampleType(
        "gut", "Stool / gut", frozenset({"gut", "stool", "feces"}),
        aliases=("stool", "feces", "faeces", "fecal", "rectal swab"),
    ),
    SampleType(
        "urine", "Urine", frozenset({"urine"}),
        aliases=("urinary", "urinary tract"),
    ),
    SampleType(
        "vaginal", "Vaginal", frozenset({"vaginal"}),
        aliases=("vagina", "vaginal swab", "cervical swab"),
    ),
    SampleType(
        "skin", "Skin", frozenset({"skin"}),
        aliases=("skin swab", "wound", "wound swab"),
    ),
    SampleType(
        "abscess", "Abscess / pus", frozenset({"abscess"}),
        aliases=("pus",),
    ),
    SampleType(
        "eye", "Eye", frozenset({"eye", "ocular", "cornea"}),
        aliases=("ocular", "cornea", "conjunctiva"),
    ),
    SampleType("ear", "Ear", frozenset({"ear"})),
    SampleType("bile", "Bile", frozenset({"bile"})),
)

SAMPLE_TYPES: dict[str, SampleType] = {
    st.name: st for st in (*_SAMPLE_TYPE_LIST, UNKNOWN_SAMPLE_TYPE)
}

_SAMPLE_TYPE_ALIASES: dict[str, SampleType] = {}
for _st in SAMPLE_TYPES.values():
    for _key in (_st.name, *_st.aliases):
        _SAMPLE_TYPE_ALIASES[_key] = _st


def _normalise_site_text(value: str) -> str:
    return " ".join(value.strip().lower().replace("_", " ").replace("-", " ").split())


def resolve_sample_type(value: str | None) -> SampleType | None:
    """Map a free-text sample site (name or alias) to a :class:`SampleType`.

    Matching is exact after lower-casing and collapsing ``_``/``-``/spaces.
    Returns :data:`UNKNOWN_SAMPLE_TYPE` for an empty value and ``None`` when
    the text is not recognised, so the caller decides how to report that.
    """
    if value is None or not str(value).strip():
        return UNKNOWN_SAMPLE_TYPE
    text = _normalise_site_text(str(value))
    return _SAMPLE_TYPE_ALIASES.get(text) or _SAMPLE_TYPE_ALIASES.get(text.replace(" ", "_"))


def describe_sample_types(width: int = 79) -> str:
    """Plain-text list of sample sites and their aliases, for CLI help."""
    name_width = max(len(name) for name in SAMPLE_TYPES)
    indent = " " * (name_width + 4)
    blocks = []
    for st in SAMPLE_TYPES.values():
        text = f"{st.label}{' (sterile)' if st.sterile else ''}"
        if st.aliases:
            text += f"; also: {', '.join(st.aliases)}"
        blocks.append(
            textwrap.fill(
                text, width=width,
                initial_indent=f"  {st.name:<{name_width}}  ", subsequent_indent=indent,
            )
        )
    return "\n".join(blocks)


# ─── Sheet records and calls ─────────────────────────────────────────


def _clean(value: object) -> str:
    """Normalise a cell to a stripped string ("" for NaN/None)."""
    if value is None or pd.isna(value):
        return ""
    return str(value).strip()


def _site_tokens(value: object) -> frozenset[str]:
    tokens = (t.strip().lower() for t in _clean(value).split(","))
    return frozenset(_SITE_TOKEN_FIXES.get(t, t) for t in tokens if t)


def _clean_class(value: object) -> str:
    text = _clean(value).lower()
    return text if text in CLASSES else ""


@dataclass(frozen=True)
class PathogenCall:
    """The classification of one organism in one sample.

    ``category`` is what the report shows as the class (the sheet class, or
    ``primary`` at a sterile site, or :data:`NOT_LISTED`). ``site_context`` and
    ``subclass`` explain how the sample site affected it. ``counts_as_pathogen``
    drives the report conclusion.
    """

    category: str
    sheet_category: str
    site_context: str
    subclass: str
    counts_as_pathogen: bool
    high_consequence: bool = False

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


# Decision: organisms missing from the sheet never count as pathogens.
NOT_LISTED_CALL = PathogenCall(
    category=NOT_LISTED,
    sheet_category="",
    site_context=SITE_UNKNOWN,
    subclass="",
    counts_as_pathogen=False,
)


@dataclass(frozen=True)
class PathogenRecord:
    """A single pathogen sheet row, reduced to the fields classification uses."""

    tax_id: str
    name: str
    classification: str          # general_classification, "" when blank/invalid
    pathogenic_sites: frozenset[str]
    commensal_sites: frozenset[str]
    status: str                  # established / putative
    high_consequence: bool

    def classify(self, sample_type: SampleType = UNKNOWN_SAMPLE_TYPE) -> PathogenCall:
        """Apply the site-aware rules (see module docstring) to this organism."""
        sheet_class = self.classification
        site = sample_type.label

        if sample_type.sterile:
            # Decision: sterile sites (incl. blood) override the class to primary.
            note = "" if sheet_class == "primary" or not sheet_class else f"; listed as {sheet_class}"
            return self._call("primary", SITE_STERILE, f"Sterile site{note}", True)

        if sample_type is UNKNOWN_SAMPLE_TYPE:
            # Decision: no site -> sheet class decides, no subclass (the report
            # already shows "Classification site: Not specified"). Commensals
            # keep their normal-flora sites, as the old "commensal (gut, stool)"
            # label did.
            subclass = ""
            if sheet_class == "commensal" and self.commensal_sites:
                subclass = f"Commensal at {', '.join(sorted(self.commensal_sites))}"
            return self._call(sheet_class, SITE_UNKNOWN, subclass, sheet_class in PATHOGEN_CLASSES)

        if sample_type.sheet_sites & self.pathogenic_sites:
            # Decision: site context is a subclass; the sheet class is never overwritten.
            return self._call(sheet_class, SITE_PATHOGENIC, f"Pathogenic at {site}", True)

        if sample_type.sheet_sites & self.commensal_sites:
            return self._call(sheet_class, SITE_COMMENSAL, f"Commensal at {site}", False)

        return self._call(
            sheet_class, SITE_NOT_LISTED, f"Not listed for {site}", sheet_class in PATHOGEN_CLASSES
        )

    def _call(self, category: str, context: str, subclass: str, counts: bool) -> PathogenCall:
        return PathogenCall(
            category=category,
            sheet_category=self.classification,
            site_context=context,
            subclass=subclass,
            counts_as_pathogen=counts,
            high_consequence=self.high_consequence,
        )


class PathogenDB:
    """Queryable view over the pathogen sheet, keyed by ``tax_id``."""

    def __init__(self, records: dict[str, PathogenRecord]) -> None:
        self._records = records

    @classmethod
    def from_csv(cls, path: str | Path) -> PathogenDB:
        """Load a :class:`PathogenDB` from a pathogen sheet CSV."""
        df = load_pathogen_sheet(path)

        records: dict[str, PathogenRecord] = {}
        for _, row in df.iterrows():
            tax_id = _clean(row.get("taxid"))
            if not tax_id or tax_id in records:
                continue  # first record wins on duplicate tax_id
            records[tax_id] = PathogenRecord(
                tax_id=tax_id,
                name=_clean(row.get("name")),
                classification=_clean_class(row.get("general_classification")),
                pathogenic_sites=_site_tokens(row.get("pathogenic_sites")),
                commensal_sites=_site_tokens(row.get("commensal_sites")),
                status=_clean(row.get("status")),
                high_consequence=_clean(row.get("high_consequence")).upper() == "TRUE",
            )
        return cls(records)

    def __contains__(self, tax_id: object) -> bool:
        return str(tax_id) in self._records

    def __len__(self) -> int:
        return len(self._records)

    def record(self, tax_id: str) -> PathogenRecord | None:
        """Return the full record for ``tax_id`` (``None`` when unknown)."""
        return self._records.get(str(tax_id))

    def classify(self, tax_id: str, sample_type: SampleType = UNKNOWN_SAMPLE_TYPE) -> PathogenCall:
        """Classify one organism; unlisted tax_ids get :data:`NOT_LISTED_CALL`."""
        rec = self._records.get(str(tax_id))
        return rec.classify(sample_type) if rec else NOT_LISTED_CALL

    def classify_all(self, sample_type: SampleType = UNKNOWN_SAMPLE_TYPE) -> dict[str, dict[str, Any]]:
        """``{tax_id: call dict}`` for every record, for the medical report.

        Tax_ids absent from the map are not listed in the sheet.
        """
        return {tax_id: rec.classify(sample_type).to_dict() for tax_id, rec in self._records.items()}


def determine_conclusion(calls: Iterable[PathogenCall | dict[str, Any] | None]) -> str:
    """Report-level result from the reported organisms' calls.

    One entry per reported organism; ``None`` (no sheet loaded) counts as an
    organism that is not a pathogen. Callers pass the organisms shown in the
    report table (``--top`` rows), so the result always matches the table.

    - No organisms                          -> ``"not_detected"``
    - Any organism counts as a pathogen     -> ``"pathogen_detected"``
    - Organisms found, none count           -> ``"organism_detected"``
    """
    calls = list(calls)
    if not calls:
        return "not_detected"
    for call in calls:
        if isinstance(call, PathogenCall):
            counts = call.counts_as_pathogen
        else:
            counts = bool(call and call.get("counts_as_pathogen"))
        if counts:
            return "pathogen_detected"
    return "organism_detected"


def load_pathogen_sheet(path: str | Path) -> pd.DataFrame:
    """Load and clean the pathogen sheet CSV.

    Returns the full DataFrame with ``taxid`` as a stripped string column
    (not the index) for easy joining against abundance tables.
    """
    path = Path(path)
    if not path.is_file():
        raise ValueError(f"Pathogen sheet not found: {path}")

    df = pd.read_csv(path, dtype=str)

    missing = [c for c in _REQUIRED_COLUMNS if c not in df.columns]
    if missing:
        raise ValueError(
            f"Pathogen sheet missing required columns: {missing}. "
            f"Found: {list(df.columns)}"
        )

    df["taxid"] = df["taxid"].str.strip()
    df = df[df["taxid"].notna() & (df["taxid"] != "")].copy()

    return df.reset_index(drop=True)
