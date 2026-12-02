# Dataset Setup

The full population analysis requires an external dataset.
It is not redistributed with this repository.

If you have authorized access, place the dataset in:

```text
data/genomics-dataset/
├── schema.sql
├── load.sql
├── tables.sql
├── species.csv
├── individual.csv
└── raw_seq.tsv
```

Install the extension according to the main README.

Run the following from the repository root:

```bash
(
set -e

DB=pg_genomics_analysis_$(date +%Y%m%d_%H%M%S)

sudo -u postgres createdb -p 5432 "$DB"

db() {
    sudo -u postgres psql -X -p 5432 -d "$DB" \
        -v ON_ERROR_STOP=1 -P pager=off "$@"
}

db -c "CREATE EXTENSION genomics;"
db < data/genomics-dataset/schema.sql

db -c "\copy species FROM STDIN WITH (FORMAT csv, HEADER true)" \
    < data/genomics-dataset/species.csv

db -c "\copy individual FROM STDIN WITH (FORMAT csv, HEADER true)" \
    < data/genomics-dataset/individual.csv

db -c "\copy raw_seq FROM STDIN" \
    < data/genomics-dataset/raw_seq.tsv

db -c "ANALYZE;"
db < data/genomics-dataset/tables.sql
db < sql/01_populate.sql

mkdir -p recheck

db -a < sql/04_queries_Q1_Q5.sql \
    > recheck/04_queries_Q1_Q5.txt 2>&1

echo "Population analysis completed in $DB"
)
```

Expected population counts:

- 540 individuals
- 3,240 DNA values
- 9 reference sequences
- 1,620 genotypes

Inspect the query results and execution plans to verify correctness.
