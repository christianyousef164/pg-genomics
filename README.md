# Population Genomics Database Extension

INFO-H417 — Database System Architecture, ULB, 2026–2027

PostgreSQL C extension for genomic regions, packed DNA, RLE genotypes, reference and genetic-distance aggregates, and GIN pattern searches. The optional addition is a B-tree operator class for `genomic_region` (equality and coordinate ordering, not general overlap indexing).

## Build and install

Requires PostgreSQL 16, matching server development headers (`postgresql-server-dev-16` on Ubuntu), a C compiler and make. Use the PostgreSQL installation in the course image when checking submission compatibility.

From the extracted `INFOH417_Genomics` directory on Ubuntu/WSL:

```bash
make PG_CONFIG=/usr/lib/postgresql/16/bin/pg_config
sudo make install PG_CONFIG=/usr/lib/postgresql/16/bin/pg_config
```

If the course image has the correct `pg_config` on PATH, use `make` and `make install` with the appropriate installation privileges instead. Ensure the matching server is running. On Ubuntu/WSL, if necessary, start the existing service with `sudo service postgresql start`.

## Create a new database and load the supplied data

Run the following from the project root. Use a fresh database name. Stop on any error; do not rerun the load or population on an already populated database.

```bash
DB=genomics_submission_check
sudo -u postgres createdb -p 5432 "$DB"

db() {
    sudo -u postgres psql -X -p 5432 -d "$DB" -v ON_ERROR_STOP=1 -P pager=off "$@"
}

db -c "CREATE EXTENSION genomics;"
db < data/genomics-dataset/schema.sql
db -c "\copy species FROM STDIN WITH (FORMAT csv, HEADER true)" < data/genomics-dataset/species.csv
db -c "\copy individual FROM STDIN WITH (FORMAT csv, HEADER true)" < data/genomics-dataset/individual.csv
db -c "\copy raw_seq FROM STDIN" < data/genomics-dataset/raw_seq.tsv
db -c "ANALYZE;"
db < data/genomics-dataset/tables.sql
db < sql/01_populate.sql
```

These loading commands reproduce the supplied `load.sql`, using shell input redirection to avoid local file-permission issues with the PostgreSQL OS user. On systems where your database role can create the extension and read the files, use `createdb` and `psql` directly instead of `sudo -u postgres`, adjusting the port if necessary.

Expected population counts: 3,240 DNA copies, 9 references and 1,620 genotypes (540 individuals in three species).

## Run the tests and five experiments

Use the same shell and database helper defined above. Run each script in a separate connection. The following saves fresh logs without overwriting the original measurements:

```bash
mkdir -p recheck
for s in 02_smoke_tests 03_long_dna 04_queries_Q1_Q5 12_bonus_region_index; do
    db -a < "sql/$s.sql" > "recheck/$s.txt" 2>&1 || { echo "Failed: $s"; break; }
    echo "Completed: $s"
done
```

Inspect the Boolean checks, query answers and actual plans in the logs. An exit status of zero alone does not establish correctness. The final Q1 comparison uses a direct pattern, function cost 100 and JIT disabled, with index access disabled only for the baseline. Q3 uses the same planner settings for both runs except the maximum workers per gather (0 versus 4). Worker counts and timings may differ on other machines.

## Recorded results and interpretation

The `results/` folder contains the original PostgreSQL outputs from development, not new measurements from the combined final script.

| Experiment | Recorded result and plan interpretation |
|---|---|
| Smoke tests (`02_smoke_tests.txt`) | DNA length 7, substring ATT; genotype counts {7,2,0,1}; reference ACGN; distance 1/9; matching result sets for five GIN test patterns. |
| Long DNA (`03_long_dna.txt`) | 5,000,000 bases; length 0.062 ms, ten-base substring 0.038 ms, full text conversion plus length 45.319 ms. The first two avoid full decoding. |
| Q1 (`08_gin_sequential_baseline.txt`, `09_gin_final_plan.txt`) | Wolves 12, 34, 77, 121, 182, 255. Sequential scan 12.890 ms vs Bitmap Index Scan on the GIN index 2.857 ms (4.51x observed), with shared buffer hits 4,971 vs 80. The index selects candidates and the exact operator rechecks them. |
| Q2 (`04_queries_Q1_Q5_initial.txt`) | Wolves 7 (0.0014272122), 26 (0.0014956490), 55 (0.0020333953), all group 1. GroupAggregate and top-N sort; execution 24.146 ms. |
| Q3 (`11_q3_verify.txt`) | Serial 566.664 ms, parallel 446.553 ms, three workers launched. Partial GroupAggregate, Gather Merge and Finalize GroupAggregate; all nine reference values equal. |
| Q4 (`04_queries_Q1_Q5_initial.txt`) | Wolves 40, 44, 42, 41, 43, all group 1. Missing shares 5.636%, 5.563%, 5.561%, 5.490%, 5.481%. HashAggregate and top-N sort; execution 14.439 ms. The final query ranks using the unrounded fraction; independently recalculating the supplied dataset gives the same order. |
| Q5 (`04_queries_Q1_Q5_initial.txt`) | DNA text/stored ratio 2.66x for all species. Genotype ratios wolf 8.40x, fox 9.26x, jackal 9.06x. Grouped size query execution 502.694 ms. RLE benefits long runs and may lose space with frequent changes. These are datum-size comparisons, not total database footprints. |
| B-tree bonus (`12_bonus_region_index.txt`) | 90,000 synthetic regions. Four comparison operators returned true; exact lookup returned one row, ordered range query returned ten. Sequential scan 2.723 ms vs Index Only Scan 0.022 ms (123.8x observed); heap fetches still occurred. |

All reported timings are single recorded runs, not guaranteed performance. The initial Q1-Q5 log contains earlier unsuccessful attempts at GIN and partial aggregation; use the later Q1/Q3 files for those comparisons. The final combined SQL replaces those earlier attempts, includes the final Q3 verification, and retains the corrected Q4 ordering. The original measurements have not been edited.

## Files

- `genomics.c`, `genomics--0.1.sql`, `genomics.control`, `Makefile`: extension source and build configuration.
- `data/genomics-dataset/`: supplied raw data, schema, loading and table-definition scripts.
- `sql/`: population, smoke tests, long-DNA benchmark, final five queries and optional region index test.
- `results/`: original query outputs and execution plans.

No compiled binaries are required in the submitted source archive. Build them in the target environment.
