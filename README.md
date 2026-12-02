# PG Genomics

**Efficient genomic data storage and analysis inside PostgreSQL.**

PG Genomics is a native PostgreSQL extension written in C.
It introduces custom genomic data types, compact storage formats,
parallel aggregation, and specialized indexing directly into
the PostgreSQL database engine.

## Features

| Feature | Implementation |
|---|---|
| Genomic regions | Fixed-size chromosome intervals |
| DNA compression | Three-bit encoding |
| Genotype compression | Run-length encoding |
| Sequence access | Partial retrieval without full decoding |
| Reference construction | Per-position base voting |
| Genetic distance | Run-based genotype comparison |
| Parallel aggregation | Serializable and mergeable states |
| GIN indexing | Mutation-pattern searches |
| B-tree indexing | Region equality and ordered range searches |

## Architecture

```mermaid
flowchart TD
    A[Raw DNA sequences] --> B[Packed DNA]
    B --> C[Reference aggregation]
    B --> D[Genotype construction]
    C --> D
    D --> E[RLE genotypes]
    E --> F[Genetic distance]
    E --> G[GIN pattern search]
    E --> H[Population analysis]
    I[Genomic regions] --> B
    I --> J[B-tree indexing]
```

## Technology Stack

- C
- PostgreSQL 16
- SQL
- PostgreSQL Extension Building Infrastructure (PGXS)
- TOAST storage
- GIN and B-tree operator classes

## Installation

Requirements: PostgreSQL 16, matching server development
headers, a C compiler, and Make.

On Ubuntu with PostgreSQL 16 packages available:

```bash
sudo apt install build-essential postgresql-16 postgresql-server-dev-16
```

Clone and build:

```bash
git clone https://github.com/christianyousef164/pg-genomics.git
cd pg-genomics

make PG_CONFIG=/usr/lib/postgresql/16/bin/pg_config
sudo make install PG_CONFIG=/usr/lib/postgresql/16/bin/pg_config
```

With PostgreSQL running, create a database and register the extension:

```bash
sudo -u postgres createdb -p 5432 pg_genomics_demo

sudo -u postgres psql -p 5432 -d pg_genomics_demo \
    -c "CREATE EXTENSION genomics;"
```

## Usage

### Genomic region overlap

```sql
SELECT '1:100-200'::genomic_region
    && '1:150-250'::genomic_region;
```

Result: true.

### DNA length and substring

```sql
SELECT length('1:1-7 GATTACA'::dna);

SELECT substr(
    '1:1-7 GATTACA'::dna,
    '1:2-4'::genomic_region
);
```

Results: 7 and `1:2-4 ATT`.

### Genotype counts

```sql
SELECT counts('1:1-10 00100001?0'::genotype);
```

Result: `{7,2,0,1}`, representing counts of 0, 1, 2, and
unknown positions.

### Reference construction

```sql
SELECT reference(seq)
FROM (
    VALUES
        ('1:1-4 ACGN'::dna),
        ('1:1-4 AGGN'::dna)
) AS samples(seq);
```

Result: `1:1-4 ACGN`.

### Genetic distance

```sql
SELECT genetic_distance(a, b)
FROM (
    VALUES (
        '1:1-10 0000000010'::genotype,
        '1:1-10 00100001?0'::genotype
    )
) AS samples(a, b);
```

Result: approximately 0.111111.

## Performance

Recorded PostgreSQL 16 measurements on WSL2.

| Experiment | Baseline | Optimized | Observed speedup |
|---|---:|---:|---:|
| GIN genotype search | 2.653 ms | 0.101 ms | 26.27x |
| Parallel reference aggregation | 250.708 ms | 213.999 ms | 1.17x |
| B-tree region lookup | 2.550 ms | 0.023 ms | 110.87x |

The reference experiment launched three workers and produced
nine references identical to the serial results.

The B-tree benchmark uses 90,000 synthetic genomic regions.

### Five-million-base DNA benchmark

| Operation | Execution time |
|---|---:|
| Metadata-only length | 0.031 ms |
| Ten-base substring | 0.015 ms |
| Full text conversion and length | 26.161 ms |

### Compression ratios

| Population | DNA | Genotype |
|---|---:|---:|
| Wolf | 2.66x | 8.40x |
| Fox | 2.66x | 9.26x |
| Jackal | 2.66x | 9.06x |

Ratios compare each custom value with its own text representation.

These benchmarks represent individual recorded runs, not
guaranteed performance. Full execution plans and outputs are
available in [results/](results/).

## Testing

The standalone tests do not require the external dataset.

Run from the repository root after installing the extension:

```bash
(
set -e

for s in 02_smoke_tests 03_long_dna 12_bonus_region_index; do
    sudo -u postgres psql -X -p 5432 -d pg_genomics_demo \
        -v ON_ERROR_STOP=1 < "sql/$s.sql"
done
)
```

Inspect the returned values and execution plans.

For full population analysis, follow the
[dataset setup instructions](data/README.md).

## Project Structure

```text
pg-genomics/
├── genomics.c
├── genomics--0.1.sql
├── genomics.control
├── Makefile
├── sql/
├── results/
└── data/
    └── README.md
```

## Scope

PG Genomics focuses on native database storage, computation,
and indexing.

The B-tree operator class supports equality and lexicographic
region ordering, rather than arbitrary interval-overlap indexing.

The externally supplied evaluation dataset is not redistributed
with this repository.
