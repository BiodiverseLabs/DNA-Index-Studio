# DNA Barcode Generator & Analysis

## Overview

This project is a DNA barcode generator and analysis tool designed for molecular biology and sequencing applications. It provides comprehensive quality control for generating optimized DNA barcodes (short nucleotide sequences) used in multiplexed sequencing experiments. The application uses exhaustive parallel search algorithms with Levenshtein distance filtering to ensure barcodes are sufficiently distinct from each other, preventing cross-contamination and misidentification in sequencing runs.

The tool features:
- Exhaustive barcode generation with configurable length (6-20 bp) and GC content constraints
- Default mode generates ALL possible valid barcodes meeting criteria (can also specify a target number)
- Multi-threaded parallel processing for efficient barcode search
- Comprehensive quality analysis including hairpin detection, homodimer formation, and heteroduplex analysis
- Primer management for analyzing primer-index combinations
- Interactive web interface built with Streamlit
- CSV export functionality for barcodes, primers, and analysis results

## User Preferences

Preferred communication style: Simple, everyday language.

## System Architecture

### Frontend Architecture
**Technology**: Streamlit web framework

**Design Pattern**: Tab-based single-page application with four main sections:
1. Index Generator - For creating new barcode sets
2. Primer Manager - For managing and storing primer sequences
3. Pool Manager - For creating pools of primers for batch analysis
4. Analysis - For evaluating primer-index combinations with comprehensive quality control

**State Management**: Uses Streamlit's session_state for maintaining application state across interactions, storing:
- Generated barcodes list
- Barcode statistics and quality metrics
- Primer sequences
- Primer pools

**Rationale**: Streamlit was chosen for rapid prototyping and deployment of data science applications. It provides built-in state management and reactive UI updates without requiring frontend JavaScript expertise. The tab-based layout organizes distinct workflows while maintaining easy navigation.

### Backend Architecture
**Design Pattern**: Modular functional programming with specialized utility modules

**Core Modules**:
1. `barcode_generator.py` - Handles barcode generation logic using parallel processing
2. `analysis_utils.py` - Provides DNA sequence analysis functions (hairpins, repeats, secondary structures)
3. `app.py` - Main application controller and UI definition

**Parallel Processing Strategy**: Uses Python's multiprocessing module to distribute barcode generation across CPU cores. Candidate sequences are generated in chunks (avoiding memory overflow) and processed in parallel, with each worker filtering sequences based on:
- Levenshtein distance thresholds (ensures barcodes are sufficiently different)
- GC content constraints (maintains thermodynamic stability)
- Homopolymer run limits (prevents sequencing errors)

**Memory Optimization**: Uses generator-based chunk processing to avoid loading all 4^n sequences into memory. This allows generation of longer barcodes (up to 20 bp) without running out of memory.

**Rationale**: The modular separation allows independent testing and maintenance of generation algorithms versus analysis functions. Parallel processing is essential because exhaustive barcode generation is computationally intensive - searching through all possible nucleotide combinations (4^n for length n) requires significant CPU resources. The chunk-based approach balances memory efficiency with processing speed.

### DNA Sequence Analysis
**Core Algorithm**: Levenshtein distance-based filtering

The system uses edit distance (Levenshtein distance) to ensure generated barcodes are distinguishable even with sequencing errors. Both forward sequences and reverse complements are compared to prevent issues with palindromic similarities.

**Quality Control Checks** (Nanopore-Optimized):
1. **Repeat Nucleotides**: Detects consecutive identical bases (AA, GG, CC, TT) which can cause polymerase slippage
2. **Repeated Motifs**: Identifies two-base-pair repeating patterns (ACAC, TGTG) that create unstable structures - **weighted 5x heavier than repeats**
3. **GC Content Balance**: Analyzes overall GC% and detects extreme GC windows; sequences outside 40-60% are penalized
4. **Melting Temperature (Tm)**: Calculates and validates Tm consistency across primer pools and F/R pairs (ideal ≤2°C difference)
5. **3' End Stability**: Evaluates ΔG of last 5 bases to detect overly stable ends that cause nonspecific priming
6. **G-Quadruplex Detection**: Identifies G-quadruplex motifs that cause Nanopore sequencing issues
7. **Hairpin Formation**: Uses thermodynamic calculations to predict intramolecular secondary structures
8. **Homodimer/Heteroduplex Analysis**: Evaluates self-complementarity and cross-hybridization potential
9. **Cross-Pool Interactions**: Analyzes F-F, R-R, and cross-pair primer dimers within pools

**Degenerate Primer Support**: Handles IUPAC ambiguity codes (R, Y, S, W, K, M, B, D, H, V, N) using Wallace rule approximation for Tm calculation. Sequences with degenerate bases skip thermodynamic analysis and receive neutral scoring (no penalty).

**Third-Party Integration**: primer3 library for thermodynamic calculations of secondary structures. This industry-standard tool provides accurate predictions of DNA hybridization behavior.

**Rationale**: Multiple quality checks are necessary because DNA barcodes must function reliably in complex molecular environments, particularly for Nanopore sequencing which has specific sensitivities to GC extremes, homopolymers, and G-quadruplexes. A single problematic sequence characteristic can compromise an entire sequencing experiment, so comprehensive analysis is essential.

### Data Processing Pipeline
**Flow**:
1. User specifies parameters (length, GC range, distance threshold, homopolymer limits)
2. User chooses to generate ALL valid barcodes (default) or a specific target number
3. Sequences are generated in memory-efficient chunks using itertools.product
4. Each worker processes chunks in parallel, filtering sequences based on constraints
5. Valid barcodes are collected incrementally until target is reached or search space exhausted
6. Real-time progress tracking shows sequences processed and barcodes found
7. Results displayed with statistics (GC content, distance metrics)
8. Optional: Perform secondary structure analysis on primer-barcode combinations in Analysis tab

**Optimization Strategy**: The chunk-based processing minimizes inter-process communication overhead and memory usage. Workers operate independently on subsets of candidate sequences, only returning valid results. Progress callbacks track chunk count rather than individual sequences for accurate reporting.

## External Dependencies

### Scientific Computing Libraries
- **primer3-py**: DNA primer design and thermodynamic analysis
  - Used for: Hairpin detection, homodimer analysis, heteroduplex calculations
  - Provides: Industry-standard thermodynamic parameters for DNA hybridization

- **python-Levenshtein**: Fast edit distance calculations
  - Used for: Barcode similarity filtering
  - Why chosen: C-based implementation significantly faster than pure Python for large-scale comparisons

### Web Framework
- **Streamlit**: Interactive web application framework
  - Used for: User interface, data visualization, session management
  - Provides: Reactive UI components, built-in state management, easy deployment

### Data Processing
- **pandas**: Data manipulation and tabular display
  - Used for: Organizing barcode results, quality metrics, export functionality

### Standard Library Dependencies
- **multiprocessing**: Parallel processing for barcode generation
- **itertools**: Sequence generation and combinatorial operations
- **re**: Regular expression pattern matching for motif detection
- **typing**: Type hints for code documentation and IDE support

### Database and Persistence
- **PostgreSQL**: Persistent storage for barcode set caching (Neon-backed Replit database)
- **SQLAlchemy**: ORM for database operations with connection pooling
- **psycopg2-binary**: PostgreSQL adapter for Python

### Development Infrastructure
- **Python 3.x**: Core runtime (version not explicitly specified, but modern features suggest 3.7+)
- **Replit**: Development and hosting environment

## Database Caching System

**Purpose**: Automatically cache generated barcode sets to avoid regenerating identical parameter combinations.

**Architecture**: 
- Database module (`database.py`) contains SQLAlchemy models and utility functions
- BarcodeSet table stores: parameters (length, GC range, distance, homopolymer), barcodes (JSON array), metadata (count, avg GC, creation date)
- Composite index on parameter columns for fast cache lookups
- Connection pooling with pool_pre_ping and pool_recycle for reliability

**Cache Behavior**:
1. **Before Generation**: Check if identical parameters exist in database
2. **Cache Hit**: Load barcodes instantly from database (no regeneration)
3. **Cache Miss**: Generate barcodes using parallel algorithm, then save to database
4. **Error Handling**: If database unavailable, app continues to work without caching (graceful degradation)

**User Interface**:
- "Saved Barcode Sets" section displays all cached sets with metadata
- Load button: Retrieve any previously generated set
- Delete button: Remove sets from cache
- All generated sets automatically saved (no manual action required)

**Performance Optimization**:
- Composite index on (length, min_distance, min_gc, max_gc, max_homopolymer, generate_all, target_count) for fast lookups
- Connection pooling prevents database connection overhead
- JSON column stores barcode arrays efficiently

## Primer Management System

**Purpose**: Store and organize primers for quality control analysis with DNA barcodes.

**Database Architecture**:
- **Primer table**: Stores individual primers with name, type (Forward/Reverse), sequence (IUPAC codes supported), length, and GC content
- **PrimerPool table**: Stores named collections of primers for batch analysis
- **PrimerPoolMember table**: Many-to-many relationship linking primers to pools

**Primer Pools Workflow**:
1. **Create Primers**: Add forward and reverse primers in Primer Manager tab with IUPAC ambiguity code support
2. **Create Pools**: Group related primers into named pools in Pool Manager tab
3. **Add to Pool**: Select primers from library and add them to specific pools
4. **Batch Analysis**: In Analysis tab, select a pool and index barcode to analyze ALL primer-index combinations
5. **Export Results**: Download separate CSV files for forward, reverse, and heteroduplex analysis results

**Pool-Based Analysis Features**:
- Analyzes **ALL indexes** in generated set against selected primer pool
- Each analysis evaluates **concatenated primer+index sequences** (not individual sequences)
- Composite sequence format: `primer_sequence + index_sequence`
- Comprehensive quality checks on full concatenated sequences:
  - Repeat nucleotides (homopolymers: AA, GG, CC, TT)
  - Repeated motifs (dinucleotide repeats: ACAC, TGTG)
  - Hairpin formation (intramolecular secondary structures)
  - Homodimer formation (self-complementarity)
  - Heteroduplex formation (forward/reverse cross-hybridization)

**Weighted Scoring System** (Nanopore-Optimized):
- **Overall Score (0-100)**: Aggregate quality metric combining all factors
- **Component Weights** (optimized for Nanopore PCR sequencing):
  - Base quality (20%): Average individual primer quality scores
  - Pattern penalties (20%): Repeats and motifs - **motifs weighted 5x heavier than repeats**
    - Repeat penalty: 2 points each (max 20)
    - Motif penalty: 5 points each (max 60)
  - GC content balance (10%): Penalty for sequences outside 40-60% GC and extreme GC windows
  - Tm consistency (10%): Penalty for pool Tm spread >3°C and F/R pair differences >2°C
  - Secondary structures (15%): Hairpins (60%) + G-quadruplexes (40%)
  - 3' end stability (15%): Percentage of overly stable 3' ends (ΔG < -7000 cal/mol)
  - Cross-pool dimers (10%): F-F, R-R, and heteroduplex problematic interactions

**Analysis Table Displays**:
- **Detailed view**: Individual rows for each primer-index combination
- **Columns**: Rank, Index, Primer name, Type (Fwd/Rev), Concatenated sequence, Min edit distance, Overall score, Quality score, Repeats count, Motifs count, Hairpin ΔG/status, Dimer ΔG/status
- **Edit Distance**: Minimum Levenshtein distance from each index to all other indexes in the set
- **Ranking**: Indexes sorted by overall score (best candidates at top)
- **Expandable Details**: Per-index dropdowns showing all primer combinations and heteroduplex analysis
- CSV export of complete detailed analysis results

**Database Persistence**:
- All primers persist across server restarts (stored in PostgreSQL)
- All primer pools persist across server restarts
- Pool memberships preserved in database
- Primer Region field for organizing by target (ITS, COI, 16S, etc.)