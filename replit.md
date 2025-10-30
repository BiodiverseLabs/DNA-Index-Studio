# DNA Barcode Generator & Analysis

## Overview

This project provides a comprehensive tool for generating and analyzing DNA barcodes for multiplexed sequencing experiments. It focuses on quality control by generating highly distinct barcodes using exhaustive parallel search with Levenshtein distance filtering. The application ensures barcode stability and prevents cross-contamination through various quality checks. It also includes features for managing primers, creating primer pools, and performing detailed quality analysis of primer-index combinations. The aim is to optimize DNA barcodes for reliable use in molecular biology and sequencing.

## User Preferences

Preferred communication style: Simple, everyday language.

## System Architecture

### Frontend Architecture
The application uses Streamlit for an interactive web interface. It's designed as a tab-based single-page application with sections for Index Generation, Primer Management, Pool Management, and Analysis. Streamlit's `session_state` manages application state, including generated barcodes, primers, and analysis results, facilitating rapid prototyping and deployment.

### Backend Architecture
The backend is built with a modular functional programming approach. Key modules include `barcode_generator.py` for parallel barcode generation, `analysis_utils.py` for DNA sequence analysis, and `app.py` as the main controller. It uses Python's `multiprocessing` for parallel processing of barcode generation, distributing tasks across CPU cores. Memory optimization is achieved through generator-based chunk processing, allowing for the generation of longer barcodes (up to 20 bp) without excessive memory usage.

### DNA Sequence Analysis
The core analysis relies on Levenshtein distance for barcode distinctiveness, comparing both forward and reverse complements. Comprehensive quality control checks are optimized for Nanopore sequencing, addressing:
- Repeat nucleotides and motifs
- GC content balance
- Melting Temperature (Tm) consistency
- 3' End stability
- G-Quadruplex detection
- Hairpin formation
- Homodimer and heteroduplex analysis
- Cross-pool interactions

The system supports IUPAC ambiguity codes in degenerate primers and integrates `primer3` for thermodynamic calculations. A weighted scoring system, optimized for Nanopore PCR sequencing, aggregates various quality metrics into an overall score.

### Data Processing Pipeline
The pipeline allows users to specify parameters for barcode generation (length, GC range, distance threshold). It generates sequences in memory-efficient chunks, with parallel workers filtering based on constraints. Valid barcodes are collected incrementally, and real-time progress is displayed. The system also supports secondary structure analysis on primer-barcode combinations.

### Database Caching System
A PostgreSQL-backed caching system (using SQLAlchemy) automatically stores generated barcode sets. This prevents redundant regeneration for identical parameter combinations. It includes a UI for managing cached sets (loading, deleting) and ensures graceful degradation if the database is unavailable.

### Primer Management System
This system stores and organizes primers and primer pools in a PostgreSQL database. Users can create individual primers with IUPAC ambiguity support, group them into named pools, and perform quality control analysis on these pools. The system supports batch analysis of all indexes against a selected primer pool, evaluating concatenated primer+index sequences for various quality checks and providing detailed, exportable results.

## External Dependencies

### Scientific Computing Libraries
- **primer3-py**: For DNA primer design and thermodynamic analysis (hairpin, homodimer, heteroduplex detection).
- **python-Levenshtein**: For fast edit distance calculations in barcode similarity filtering.

### Web Framework
- **Streamlit**: For the interactive user interface, data visualization, and session management.

### Data Processing
- **pandas**: For data manipulation, tabular display, and export functionality.

### Standard Library Dependencies
- **multiprocessing**: For parallel processing during barcode generation.
- **itertools**: For sequence generation and combinatorial operations.
- **re**: For regular expression pattern matching.
- **typing**: For type hints.

### Database and Persistence
- **PostgreSQL**: Persistent storage for barcode set caching, primers, and primer pools.
- **SQLAlchemy**: ORM for database operations.
- **psycopg2-binary**: PostgreSQL adapter for Python.

### Development Infrastructure
- **Python 3.x**: Core runtime environment.
- **Replit**: Development and hosting platform.