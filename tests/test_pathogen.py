"""Tests for site-aware pathogen classification (hoshi.lib.pathogen)."""

from __future__ import annotations

import pytest

from hoshi.lib.pathogen import (
    DEFAULT_PATHOGEN_SHEET,
    NOT_LISTED,
    NOT_LISTED_CALL,
    SAMPLE_TYPES,
    SITE_COMMENSAL,
    SITE_NOT_LISTED,
    SITE_PATHOGENIC,
    SITE_STERILE,
    SITE_UNKNOWN,
    UNKNOWN_SAMPLE_TYPE,
    PathogenDB,
    determine_conclusion,
    resolve_sample_type,
)

# Real sheet rows used below:
#   817   Bacteroides fragilis       commensal      pathogenic: blood        commensal: gut, stool
#   1496  Clostridioides difficile   opportunistic  pathogenic: gut
#   1747  Cutibacterium acnes        commensal      pathogenic: blood        commensal: skin
#   1313  Streptococcus pneumoniae   opportunistic  pathogenic: blood, resp, urine  commensal: nasal, resp
#   90370 Salmonella Typhi           primary        high_consequence TRUE


@pytest.fixture(scope="module")
def db() -> PathogenDB:
    return PathogenDB.from_csv(DEFAULT_PATHOGEN_SHEET)


# ─── resolve_sample_type ─────────────────────────────────────────────


@pytest.mark.parametrize(
    ("text", "expected"),
    [
        ("Blood", "blood"),
        ("plasma", "blood"),
        ("Synovial fluid", "sterile_fluid"),
        ("synovial_fluid", "sterile_fluid"),
        ("CSF", "csf"),
        ("Stool", "gut"),
        ("BAL", "sputum"),
        ("nasopharyngeal", "nasal"),
        ("sterile-fluid", "sterile_fluid"),
    ],
)
def test_resolve_sample_type_names_and_aliases(text, expected):
    assert resolve_sample_type(text).name == expected


def test_resolve_sample_type_empty_is_unknown_and_unrecognised_is_none():
    assert resolve_sample_type(None) is UNKNOWN_SAMPLE_TYPE
    assert resolve_sample_type("  ") is UNKNOWN_SAMPLE_TYPE
    assert resolve_sample_type("moon dust") is None


# ─── sheet loading ───────────────────────────────────────────────────


def test_sheet_cleaning(db):
    assert len(db) > 1000
    # Trailing commas dropped; "abcess" typo fixed.
    assert db.record("82541").pathogenic_sites == frozenset({"blood", "resp"})
    assert all("abcess" not in r.pathogenic_sites for r in db._records.values())
    # "potential " (trailing space) cleaned; values outside the four classes -> "".
    assert {r.classification for r in db._records.values()} <= {"primary", "opportunistic", "potential", "commensal", ""}


def test_missing_sheet_raises(tmp_path):
    with pytest.raises(ValueError, match="not found"):
        PathogenDB.from_csv(tmp_path / "absent.csv")


# ─── classify: one test per rule ─────────────────────────────────────


def test_sterile_site_reports_every_listed_organism_as_primary(db):
    call = db.classify("817", SAMPLE_TYPES["sterile_fluid"])
    assert call.category == "primary"
    assert call.sheet_category == "commensal"
    assert call.site_context == SITE_STERILE
    assert call.counts_as_pathogen
    assert "listed as commensal" in call.subclass


def test_blood_is_sterile(db):
    assert SAMPLE_TYPES["blood"].sterile
    # Skin flora in blood is primary too (accepted trade-off), original class kept in the subclass.
    call = db.classify("1747", SAMPLE_TYPES["blood"])
    assert call.category == "primary"
    assert call.subclass == "Sterile site; listed as commensal"


def test_pathogenic_site_keeps_class_and_counts(db):
    call = db.classify("1496", SAMPLE_TYPES["gut"])
    assert call.category == "opportunistic"
    assert call.site_context == SITE_PATHOGENIC
    assert call.subclass == "Pathogenic at Stool / gut"
    assert call.counts_as_pathogen


def test_commensal_site_does_not_count(db):
    call = db.classify("817", SAMPLE_TYPES["gut"])
    assert call.site_context == SITE_COMMENSAL
    assert not call.counts_as_pathogen


def test_pathogenic_site_wins_over_commensal_site(db):
    # S. pneumoniae lists resp as both pathogenic and commensal.
    call = db.classify("1313", SAMPLE_TYPES["sputum"])
    assert call.site_context == SITE_PATHOGENIC
    assert call.counts_as_pathogen


def test_site_not_listed_falls_back_to_class(db):
    opportunistic = db.classify("1496", SAMPLE_TYPES["urine"])
    assert opportunistic.site_context == SITE_NOT_LISTED
    assert opportunistic.subclass == "Not listed for Urine"
    assert opportunistic.counts_as_pathogen

    commensal = db.classify("1747", SAMPLE_TYPES["urine"])
    assert commensal.site_context == SITE_NOT_LISTED
    assert not commensal.counts_as_pathogen


def test_unknown_site_uses_class_without_context(db):
    assert db.classify("1496").site_context == SITE_UNKNOWN
    assert db.classify("1496").counts_as_pathogen
    assert db.classify("1496").subclass == "Site not specified"
    assert db.classify("817").subclass == "Site not specified; commensal at gut, stool"
    assert not db.classify("817").counts_as_pathogen


def test_not_in_sheet_never_counts(db):
    for st in SAMPLE_TYPES.values():
        call = db.classify("999999999", st)
        assert call is NOT_LISTED_CALL
        assert call.category == NOT_LISTED
        assert not call.counts_as_pathogen


def test_high_consequence_is_carried(db):
    assert db.classify("90370").high_consequence
    assert not db.classify("817").high_consequence


def test_classify_all_matches_classify(db):
    calls = db.classify_all(SAMPLE_TYPES["blood"])
    assert calls["817"] == db.classify("817", SAMPLE_TYPES["blood"]).to_dict()
    assert "999999999" not in calls


# ─── determine_conclusion ────────────────────────────────────────────


def test_conclusion_rules(db):
    blood = SAMPLE_TYPES["blood"]
    gut = SAMPLE_TYPES["gut"]
    assert determine_conclusion([]) == "not_detected"
    assert determine_conclusion([db.classify("817", blood)]) == "pathogen_detected"
    assert determine_conclusion([db.classify("817", gut)]) == "organism_detected"
    # Not-listed organisms and disabled classification (None) do not count.
    assert determine_conclusion([NOT_LISTED_CALL, None]) == "organism_detected"
    # Dicts (as stored in Report.metadata) work the same as calls.
    assert determine_conclusion([db.classify("817", blood).to_dict()]) == "pathogen_detected"
