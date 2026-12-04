"""Tests for the ``hoshi convert`` command.

Focuses on the CLI glue: format selection, file vs. stdout output, and the
Savont → species-count-table path added for issue #1.
"""

import pandas as pd

from hoshi import cli

SAVONT_SAMPLE_DIR = "test_data/savont_output/test_ind/savont-out-sample01"
EMU_SAMPLE = "test_data/emu_output/test_ind/sample02/sample02_rel-abundance.tsv"

_COUNT_TABLE_COLUMNS = [
    "relative_abundance",
    "estimated_count",
    "sequence_identity",
    "tax_id",
    "species",
    "genus",
    "family",
    "order",
    "class",
    "phylum",
    "superkingdom",
]


def test_convert_savont_to_table_writes_file(tmp_path):
    out = tmp_path / "species_counts.tsv"
    code = cli.main(
        [
            "convert",
            "--input-format", "savont",
            "--output-format", "table",
            SAVONT_SAMPLE_DIR,
            "-o", str(out),
        ]
    )
    assert code == 0
    assert out.exists()

    # Count values are covered in test_ingress / test_egress; this checks the CLI writes the table.
    df = pd.read_csv(out, sep="\t")
    assert list(df.columns) == _COUNT_TABLE_COLUMNS
    assert not df.empty


# ─── Empty input (no reads/ASVs, e.g. a negative control) ────────────

SAVONT_EMPTY_DIR = "test_data/savont_output/test_ind/savont-out-empty"
EMU_EMPTY = "test_data/emu_output/empty/empty_rel-abundance.tsv"


def test_convert_empty_savont_to_table_is_header_only(tmp_path):
    out = tmp_path / "empty.tsv"
    code = cli.main(
        ["convert", "--input-format", "savont", "--output-format", "table",
         SAVONT_EMPTY_DIR, "-o", str(out)]
    )
    assert code == 0
    df = pd.read_csv(out, sep="\t")
    assert list(df.columns) == _COUNT_TABLE_COLUMNS
    assert df.empty


def test_convert_empty_emu_to_table_is_header_only(tmp_path):
    out = tmp_path / "empty.tsv"
    code = cli.main(
        ["convert", "--input-format", "emu", "--output-format", "table",
         EMU_EMPTY, "-o", str(out)]
    )
    assert code == 0
    df = pd.read_csv(out, sep="\t")
    assert list(df.columns) == _COUNT_TABLE_COLUMNS
    assert df.empty


def test_convert_empty_input_to_kraken2_succeeds(tmp_path):
    for fmt, path in (("savont", SAVONT_EMPTY_DIR), ("emu", EMU_EMPTY)):
        out = tmp_path / f"{fmt}.kraken2.txt"
        code = cli.main(
            ["convert", "--input-format", fmt, "--output-format", "kraken2",
             path, "-o", str(out)]
        )
        assert code == 0
        assert out.read_text() == "", fmt  # no reads -> empty report, as experiment_to_kraken2
