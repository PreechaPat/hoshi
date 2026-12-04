"""Read values out of a rendered medical report, for assertions.

Tests check one named value (a field, the result label, an organism row) so
that the same text appearing elsewhere on the page cannot satisfy them. The
patterns follow ``templates/medical/medical_report.html.j2``.
"""

from __future__ import annotations

import html as _html
import re

_TAG = re.compile(r"<[^>]+>")


def _text(fragment: str) -> str:
    return " ".join(_html.unescape(_TAG.sub("", fragment)).split())


def result_label(page: str) -> str:
    """The result shown in the result box, e.g. ``PATHOGEN DETECTED``."""
    match = re.search(r'<span class="conclusion [^"]*">(.*?)</span>', page, re.S)
    assert match, "no result label in report"
    return _text(match.group(1))


def fields(page: str) -> dict[str, str]:
    """``{label: value}`` for the patient / specimen / request fields and the
    header lines (``Report ID``, ``Reported``, ``Status``)."""
    found = {
        _text(label): _text(value)
        for label, value in re.findall(
            r'<span class="field-label">(.*?)</span><span class="field-value">(.*?)</span>',
            page,
            re.S,
        )
    }
    for label, value in re.findall(
        r'<p class="meta"><strong>(.*?):</strong>(.*?)</p>', page, re.S
    ):
        found[_text(label)] = _text(value)
    return found


def evidence(page: str) -> dict[str, str]:
    """``{label: value}`` for the two-column method / evidence tables."""
    found = {}
    for row in re.findall(r"<tr>(.*?)</tr>", page, re.S):
        match = re.fullmatch(r"\s*<th[^>]*>(.*?)</th>\s*<td>(.*?)</td>\s*", row, re.S)
        if match:
            found[_text(match.group(1))] = _text(match.group(2))
    return found


def organism_rows(page: str) -> list[dict[str, str]]:
    """Rows of the species table, in display order."""
    table = re.search(r'<table class="species-table">(.*?)</table>', page, re.S)
    if not table:
        return []
    rows = []
    for row in re.findall(r"<tr>(.*?)</tr>", table.group(1), re.S):
        cells = [_text(c) for c in re.findall(r"<td[^>]*>(.*?)</td>", row, re.S)]
        if cells:
            name, abundance, identity, classification = cells
            rows.append(
                {
                    "name": name,
                    "abundance": abundance,
                    "identity": identity,
                    "classification": classification,
                }
            )
    return rows
