# DNA Barcode Generator & Analysis

A comprehensive tool for generating and analyzing DNA barcodes for multiplexed Nanopore PCR sequencing experiments. The application focuses on quality control by generating highly distinct barcodes using exhaustive parallel search with Levenshtein distance filtering, and provides detailed primer/index quality analysis.

## Features

- **Index Generator** — Exhaustive parallel search for barcode sets filtered by length, GC content, edit distance, and homopolymer constraints. Results are cached in PostgreSQL to avoid redundant regeneration. Supports manual import of custom barcode lists with auto-computed statistics.
- **Primer Manager** — Store and organise primers with full IUPAC ambiguity code support. Bulk entry available.
- **Pool Manager** — Group primers into named pools. Includes per-pool quality control analysis.
- **Analysis Tab** — Batch analysis of all index–pool combinations using a comprehensive weighted scoring system optimised for Nanopore sequencing, with user-configurable hard rejection filters.

## Quality Checks

- Minimum pairwise Levenshtein distance (forward and reverse complement)
- GC content balance and melting temperature consistency
- Repeat nucleotides and homopolymer runs
- 3′ end stability
- G-quadruplex detection
- Hairpin and homodimer formation (via `primer3`)
- Heteroduplex / cross-pool interactions

## Requirements

- Python 3.x
- PostgreSQL database (connection via `DATABASE_URL` environment variable)
- See `pyproject.toml` for full Python dependencies

Key packages: `streamlit`, `primer3-py`, `python-Levenshtein`, `pandas`, `SQLAlchemy`, `psycopg2-binary`

## Setup

1. Clone the repository.
2. Install dependencies:
   ```bash
   pip install -e .
   ```
   or with `uv`:
   ```bash
   uv sync
   ```
3. Set the `DATABASE_URL` environment variable pointing to your PostgreSQL instance.
4. Initialise the database schema by running the app once (tables are created automatically on first run).
5. *(Optional)* Load the User 2 seed data:
   ```bash
   python seed_user2_data.py
   ```
6. Run the application:
   ```bash
   streamlit run app.py --server.port 5000
   ```

## Seed Data

`seed_user2_data.py` contains a snapshot of the original working dataset, including:
- 15 barcode sets (lengths 10–14 bp, various quality thresholds)
- 33 primers covering ITS, ITS-Plant, SSU, and 16S targets
- 3 primer pools (Fungal Specimens, Soil 18S-ITS-28S, 16S Bacteria)
- Pool membership assignments

Run it once against a fresh database to restore this reference dataset.

## Project Structure

```
app.py                 — Main Streamlit application
analysis_utils.py      — DNA sequence quality analysis functions
barcode_generator.py   — Parallel barcode generation engine
database.py            — SQLAlchemy models and database helpers
seed_user2_data.py     — Seed data for the original deployment
pyproject.toml         — Project metadata and dependencies
```
