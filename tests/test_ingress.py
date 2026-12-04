
import pytest

from hoshi.lib.ingress import (
    read_emu_abundance,
    read_savont_abundance_into_summarizedexperiment,
)
from hoshi.lib.egress import build_count_table


def test_read_emu_abundance_from_path():
    df = read_emu_abundance("test_data/emu_output/emu-mock01.tsv")

    expected_columns = {
        "tax_id",
        "abundance",
        "superkingdom",
        "phylum",
        "class",
        "order",
        "family",
        "genus",
        "species",
        "estimated counts"
    }
    assert expected_columns.issubset(set(df.columns))

    abundance_value = df.loc[df["tax_id"] == "1290", "abundance"].iat[0]
    assert abundance_value == pytest.approx(0.2755103097)
    assert df["estimated counts"].dtype.kind == "f"


def test_read_emu_abundance_reorders_and_limits_columns():
    df = read_emu_abundance("test_data/emu_output/emu-mock01.tsv", reorder=True)

    expected_columns = [
        "tax_id",
        "abundance",
        "estimated counts",
        "superkingdom",
        "phylum",
        "class",
        "order",
        "family",
        "genus",
        "species",
    ]

    assert list(df.columns) == expected_columns
    assert df["estimated counts"].dtype.kind == "i"


# ─── Savont reader tests ─────────────────────────────────────────────────────

SAVONT_SAMPLE_DIR = "test_data/savont_output/test_ind/savont-out-sample01"


def _savont_count_table():
    """Savont sample rolled up to a species count table via the canonical path."""
    se = read_savont_abundance_into_summarizedexperiment(
        SAVONT_SAMPLE_DIR, sample_name="sample01"
    )
    return build_count_table(se)


def test_savont_count_table_returns_expected_columns():
    df = _savont_count_table()

    expected_columns = [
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
    assert list(df.columns) == expected_columns


def test_savont_count_table_tax_id_is_regular_column():
    df = _savont_count_table()

    # tax_id should be a regular column, not the index
    assert "tax_id" in df.columns
    assert df.index.name != "tax_id"


def test_savont_count_table_values():
    df = _savont_count_table()

    # Total reads = 365 + 257 + 225 + 214 + 205 + 104 + 72 + 52 + 44 = 1538
    assert df["estimated_count"].sum() == 1538

    # Relative abundances should sum to 1.0
    assert df["relative_abundance"].sum() == pytest.approx(1.0)

    # Clostridioides difficile (tax_id 1496) has ASVs 0 (365) + 1 (257) = 622 reads
    row = df[df["tax_id"] == "1496"]
    assert len(row) == 1
    assert row["estimated_count"].iat[0] == 622
    assert row["relative_abundance"].iat[0] == pytest.approx(622 / 1538)
    assert row["species"].iat[0] == "Clostridioides difficile"


def test_savont_count_table_sorted_by_abundance():
    df = _savont_count_table()

    abundances = df["relative_abundance"].tolist()
    assert abundances == sorted(abundances, reverse=True)


def test_savont_into_summarizedexperiment_single_sample():
    se = read_savont_abundance_into_summarizedexperiment(SAVONT_SAMPLE_DIR, sample_name="sample01")

    assert se.metadata["source"] == "savont"
    assert se.n_samples == 1
    assert se.sample_ids[0] == "sample01"
    assert se.n_features > 0

    # Single-sample: feature ids stay raw (Savont's ASV id), never scoped.
    assert not any(str(fid).startswith("sample01:") for fid in se.feature_ids)

    # row_data should have taxonomy columns (not tax_id since it's the index)
    assert "species" in se.row_data.columns
    assert "genus" in se.row_data.columns
    assert "phylum" in se.row_data.columns

    # Abundance matrix should sum to ~1.0 per sample
    assert se.assays["abundance"]["sample01"].sum() == pytest.approx(1.0)


# ─── Savont → species count table (issue #1) ─────────────────────────────────
# Savont's native species_abundance.tsv lists abundance + taxonomy but drops the
# tax_id and the estimated read count. Converting a Savont sample to the count
# table must restore both, using the same read counts as the abundance table
# (1538 total reads for this sample; Clostridioides difficile == 622).


def test_savont_count_table_restores_tax_id_and_estimated_count():
    se = read_savont_abundance_into_summarizedexperiment(
        SAVONT_SAMPLE_DIR, sample_name="sample01"
    )
    df = build_count_table(se)

    expected_columns = [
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
    assert list(df.columns) == expected_columns

    # tax_id is restored and numeric; total reads match the Savont sample (1538).
    assert all(str(t).isdigit() for t in df["tax_id"])
    assert df["estimated_count"].sum() == pytest.approx(1538)
    assert df["relative_abundance"].sum() == pytest.approx(1.0)

    # Savont reports per-OTU alignment identity, so sequence_identity is populated
    # (as a 0–100 percentage) for every species row.
    assert df["sequence_identity"].notna().all()
    assert ((df["sequence_identity"] >= 0) & (df["sequence_identity"] <= 100)).all()

    # Clostridioides difficile (tax_id 1496): 622 reads, abundance 622/1538.
    row = df[df["tax_id"] == "1496"]
    assert len(row) == 1
    assert row["estimated_count"].iat[0] == pytest.approx(622)
    assert row["relative_abundance"].iat[0] == pytest.approx(622 / 1538)
    assert row["species"].iat[0] == "Clostridioides difficile"
