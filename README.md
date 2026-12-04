# Hoshi — 16S rRNA Sequencing Report Generator

Hoshi turns the output of 16S rRNA taxonomic classifiers into readable HTML/PDF
reports. Heterogeneous tool outputs (EMU, Savont, …) are read into a single
internal representation — a Bioconductor-style `SummarizedExperiment` — and every
report renders from that common shape, so the reporting layer never depends on
which classifier produced the data.

## Features

- **Multiple input formats** — Savont output directories (default) and EMU
  `*_rel-abundance.tsv` files, behind one `AbundanceReader` interface.
- **Single-sample report** — responsive HTML with a species table, alpha
  diversity, and an interactive taxonomy Sankey; optional A4 PDF.
- **Multi-sample report** — one combined HTML with a tab per sample.
- **Medical detection report** — clinical-style HTML/PDF for 16S bacterial
  detection, with optional patient/QC/interpretation metadata and pathogen
  classification.
- **Format conversion** — export a sample to Kraken2 report format.
- **Taxonomy enrichment** — fill lineage columns for a `tax_id` table from an
  NCBI taxdb.

## Requirements

- Python **3.12+**
- [`uv`](https://docs.astral.sh/uv/) for dependency management (recommended)
- Runtime deps: `jinja2`, `pandas`, `plotly`, `kaleido`, `taxopy`, `weasyprint`
  (installed automatically)

> PDF output uses **WeasyPrint**, which relies on native libraries
> (`libpango`, `libcairo`, `libgdk-pixbuf`). On Debian/Ubuntu:
> `apt-get install libpango-1.0-0 libpangocairo-1.0-0 libgdk-pixbuf-2.0-0`.
> A `Dockerfile` is provided if you'd rather not install these system-wide.
> To build and push the image for the current commit straight to GHCR (no git
> push needed), run `scripts/publish-image.sh`; it prints the image reference
> (`ghcr.io/<owner>/hoshi:sha-<sha10>`). One-time setup:
> `gh auth refresh -h github.com -s write:packages`.

## Setup

```bash
# From the project root:
uv sync                       # create the venv and install deps (incl. dev group)
uv run hoshi --help           # verify the CLI

# Or, without uv:
pip install -e .
hoshi --help
```

## Quickstart

### Single-sample report

```bash
# Savont output directory (default input format)
uv run hoshi report-single test_data/savont_output/test_ind/savont-out-sample01 \
    -n sample01 -o dist/sample01_report.html

# EMU output directory, with a PDF alongside the HTML
uv run hoshi report-single --input-format emu \
    test_data/emu_output/test_ind/sample01 \
    -n sample01 -o dist/sample01_report.html --pdf
```

### Multi-sample report

```bash
uv run hoshi report-multi \
    test_data/savont_output/test_ind/savont-out-sample01 \
    test_data/savont_output/test_ind/savont-out-soil \
    -o dist/multi_report.html
```

### Medical detection report

```bash
# Savont directory + optional clinical metadata JSON
uv run hoshi report-medical \
    test_data/savont_output/test_ind/savont-out-sample01 \
    -m test_data/medical/metadata_only.json \
    -o dist/sample01_medical.html --pdf

# EMU TSV file as input
uv run hoshi report-medical --input-format emu \
    test_data/emu_output/emu-mock01.tsv \
    -o dist/mock01_medical.html
```

### Convert to Kraken2 format

```bash
uv run hoshi convert test_data/emu_output/emu-mock01.tsv -o dist/mock01_kraken2.txt
```

### Convert Savont output to a species count table

Savont's native species output lists relative abundance and taxonomy but drops
both the NCBI `tax_id` and the estimated read count. This re-emits the species
table (one row per species) with those two columns restored.

```bash
uv run hoshi convert --input-format savont --output-format table \
    test_data/savont_output/test_ind/savont-out-sample01 \
    -o dist/sample01_species_counts.tsv
```

Output columns: `relative_abundance`, `estimated_count`, `sequence_identity`,
`tax_id`, `species`, `genus`, `family`, `order`, `class`, `phylum`,
`superkingdom`. `sequence_identity` is the per-species estimated sequence
identity (a 0–100 percentage); it is populated for classifiers that report it
(Savont) and left `N/A` for those that do not (EMU).

### Enrich a tax_id table with lineage

```bash
uv run hoshi enrich my_table.tsv -o my_table_enriched.tsv
```

## Commands

| Command          | Purpose                                          | Input                                 | Output      |
|------------------|--------------------------------------------------|---------------------------------------|-------------|
| `report-single`  | One responsive HTML report for a single sample   | Savont dir (default) or EMU dir       | HTML (+PDF) |
| `report-multi`   | Combined report, one tab per sample              | Multiple Savont/EMU dirs              | HTML (+PDF) |
| `report-medical` | Clinical 16S bacterial detection report          | Savont dir or EMU TSV + optional JSON | HTML (+PDF) |
| `convert`        | Convert a sample between formats                 | EMU TSV or Savont dir                 | Kraken2 or species count table |
| `enrich`         | Add taxonomy lineage columns to a `tax_id` table | Table with a `tax_id` column          | TSV         |

Run `uv run hoshi <command> --help` for the full flag list of any command.

### Common flags

- `--input-format {savont,emu}` — classifier input format (`report-single`,
  `report-multi`, `report-medical`). Default: `savont`.
- `-o, --output` — output path. `report-multi` prints HTML to stdout when omitted.
- `--pdf` / `--output-pdf PATH` — also render a PDF via WeasyPrint. For
  `report-multi`, `--pdf` requires `-o/--output`.
- `-n, --name` / `--title` — sample name / page title (`report-single`).

### `report-medical` specifics

- `-m, --metadata PATH` — clinical metadata JSON. Fields are grouped under
  `report_metadata` (report/patient/specimen/provider fields plus
  `authorized_by`) and `method` (`reference_db`, `method`), with `qc_items` at
  the top level. Any omitted field renders as `N/A`; an omitted `authorized_by`
  renders as a blank signature line. See
  `test_data/medical/metadata_only.json` for a complete example.
- `--pathogen-sheet PATH` — CSV mapping NCBI `tax_id` → pathogen class
  (commensal / potential / opportunistic / primary) plus the body sites where
  each organism is pathogenic or commensal. Default: the pathogen sheet bundled
  with hoshi (`src/hoshi/assets/pathogen_sheet.csv`, from TaxTriage). Pass an
  empty value to disable the column.
- `--sample-type SITE` — sample site used for classification: `blood`, `csf`,
  `sterile_fluid`, `sputum`, `nasal`, `oral`, `gut`, `urine`, `vaginal`,
  `skin`, `abscess`, `eye`, `ear`, `bile` or `unknown`. When omitted, the site
  is derived from `specimen_type` in the metadata (e.g. "Synovial fluid" →
  `sterile_fluid`, "Stool" → `gut`). An unrecognised specimen type prints a
  warning and falls back to `unknown`.
- Classification rules (`src/hoshi/lib/pathogen.py`, which also records the
  design decisions). The report shows `Class (site context)`, with the site
  context underlined:
  1. Sterile site (`blood`, `csf`, `sterile_fluid`): every listed organism is
     Primary; the subclass keeps its original class.
  2. No site (`unknown`): the class decides, subclass "Site not specified";
     primary, opportunistic and potential count.
  3. Site is one of the organism's pathogenic sites: "Pathogenic at <site>";
     counts as a pathogen.
  4. Site is one of its commensal sites: "Commensal at <site>"; does not count.
  5. Otherwise: "Not listed for <site>"; the class decides as in rule 2.

  Organisms not in the sheet are "Not listed" and do not count. The result is
  PATHOGEN DETECTED if any detected organism counts, ORGANISM DETECTED if
  organisms were found but none count, and NOT DETECTED if none were found.
  The result covers every detected organism, including those below the
  `--top` rows the table shows.
- `--conclusion test_failed` — for a sample that did not complete analysis.
  The classifier input may then be left out (a pipeline sample that failed
  before classification has none); the report shows the failed result
  (label INSUFFICIENT READS, change it with `--result`) and the QC rows from
  `--metadata`.
  ★ marks high-consequence pathogens.
- `--classifier NAME` / `--reference-db NAME` — classifier and reference
  database that produced the input, shown under Analytical Evidence. Meant for
  calling pipelines (envKRAFT passes e.g. `savont` and the database file name);
  they override `classifier` / `reference_db` from the metadata JSON.
- `--top N` — number of top organisms (rows) to show (default: 10). It does
  not change the result.

## Architecture at a glance

- **`lib/experiment.py`** — `SummarizedExperiment`: aligned assay matrices
  (`abundance`, `counts`), `row_data` (taxonomy), `col_data` (sample metadata),
  and free-form `metadata`. Validated on construction; transformations return new
  instances.
- **`lib/reader.py`** — `AbundanceReader` protocol + `build_reader(...)` factory.
  Concrete readers: `EmuReader`, `SavontReader`. Adding a classifier means adding
  a reader; reports are untouched.
- **`lib/report.py`** — `Report` composite: a `SummarizedExperiment` plus
  report-time data (e.g. per-species sequence identity, clinical metadata).
- **`command/`** — thin CLI glue + Jinja2 report generation.

```
src/hoshi/
├── cli.py                     # argparse entry point; registers sub-commands
├── lib/
│   ├── experiment.py          # SummarizedExperiment (internal standard)
│   ├── reader.py              # AbundanceReader protocol + build_reader
│   ├── emu_reader.py          # EMU reader
│   ├── savont_reader.py       # Savont reader
│   ├── ingress/               # abundance ingestion helpers (emu.py, savont.py)
│   ├── egress.py              # experiment_to_kraken2 / experiment_to_count_table
│   ├── report.py              # Report composite (SE + report-time data)
│   ├── medical.py             # medical report builder / view model
│   ├── pathogen.py            # pathogen sheet lookup
│   ├── sankey.py              # Sankey data + figure
│   ├── diversity.py           # alpha diversity
│   └── taxdb.py               # NCBI lineage lookup (enrich)
└── command/                   # thin CLI glue + report generation
    ├── convert.py  enrich.py
    ├── report_single.py  report_multi.py  report_medical.py
    └── templates/
        ├── microbiome/        # single / multi templates
        └── medical/           # medical report template
```

## Development

```bash
uv run pytest                          # run the test suite
uv run pytest tests/test_ingress.py    # focused run
uv run ruff check src tests            # lint
uv run ruff format                     # auto-format
```

Conventions (see [`AGENTS.md`](AGENTS.md) for the full guide):

- PEP 8, 4-space indents, type hints where practical.
- Tests mirror module names: `src/hoshi/lib/ingress.py` → `tests/test_ingress.py`.
- Reference inputs live under `test_data/`; keep new samples lightweight.
- Keep Jinja templates self-documenting (`{# ... #}`) and align context keys with
  DataFrame column names.
- Conventional commits: `feat: add species coverage table`.

## Known gaps

## License

See [`LICENSE`](LICENSE).
