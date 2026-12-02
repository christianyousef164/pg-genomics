-- Final Q1-Q5 experiments. Run after 01_populate.sql in a new psql session.
\set ON_ERROR_STOP on
\timing on
\pset pager off

-- Q1: same direct predicate and function cost in both scan configurations.
-- The baseline disables index access for this session, as in the saved final run.
\echo '========== Q1: carrier pattern =========='
SET jit = off;
CREATE INDEX IF NOT EXISTS individual_genotype_gt_gin
ON individual_genotype USING gin (gt genotype_gin_ops);
ANALYZE individual_genotype;
SET enable_seqscan = on;
SET enable_bitmapscan = off;
SET enable_indexscan = off;
SET enable_indexonlyscan = off;

\echo 'Q1 sequential baseline (index access disabled)'
EXPLAIN (ANALYZE, BUFFERS)
SELECT ig.ind_id
FROM individual_genotype ig
JOIN individual i ON i.id = ig.ind_id
WHERE i.species = 1
  AND chrom(region(ig.gt)) = 2
  AND ig.gt @> '2:16002-16028 1?????1???????1???????????1'::genotype
ORDER BY ig.ind_id;

CREATE TEMP TABLE q1_no_index AS
SELECT ig.ind_id
FROM individual_genotype ig
JOIN individual i ON i.id = ig.ind_id
WHERE i.species = 1
  AND chrom(region(ig.gt)) = 2
  AND ig.gt @> '2:16002-16028 1?????1???????1???????????1'::genotype
ORDER BY ig.ind_id;

SET enable_bitmapscan = on;
SET enable_indexscan = on;
SET enable_indexonlyscan = on;

\echo 'Q1 with natural GIN plan (inspect the actual scan node)'
EXPLAIN (ANALYZE, BUFFERS)
SELECT ig.ind_id
FROM individual_genotype ig
JOIN individual i ON i.id = ig.ind_id
WHERE i.species = 1
  AND chrom(region(ig.gt)) = 2
  AND ig.gt @> '2:16002-16028 1?????1???????1???????????1'::genotype
ORDER BY ig.ind_id;

CREATE TEMP TABLE q1_indexed AS
SELECT ig.ind_id
FROM individual_genotype ig
JOIN individual i ON i.id = ig.ind_id
WHERE i.species = 1
  AND chrom(region(ig.gt)) = 2
  AND ig.gt @> '2:16002-16028 1?????1???????1???????????1'::genotype
ORDER BY ig.ind_id;

SELECT * FROM q1_indexed ORDER BY ind_id;
SELECT NOT EXISTS (
    (SELECT ind_id FROM q1_no_index EXCEPT ALL SELECT ind_id FROM q1_indexed)
    UNION ALL
    (SELECT ind_id FROM q1_indexed EXCEPT ALL SELECT ind_id FROM q1_no_index)
) AS q1_same_answers;

RESET enable_seqscan;
RESET enable_bitmapscan;
RESET enable_indexscan;
RESET enable_indexonlyscan;
RESET jit;

-- ============================================================
-- Q2: Three closest relatives of wolf 1 across chromosomes.
-- ============================================================
\echo '========== Q2: closest wolves to wolf 1 =========='
EXPLAIN (ANALYZE, BUFFERS)
WITH wolf1 AS (
    SELECT chrom(region(gt)) AS chromosome, gt
    FROM individual_genotype WHERE ind_id = 1
)
SELECT i.id AS wolf_id, i.grp,
       genetic_distance(other.gt, wolf1.gt) AS distance
FROM individual i
JOIN individual_genotype other ON other.ind_id = i.id
JOIN wolf1 ON chrom(region(other.gt)) = wolf1.chromosome
WHERE i.species = 1 AND i.id <> 1
GROUP BY i.id, i.grp
ORDER BY distance NULLS LAST, i.id
LIMIT 3;

WITH wolf1 AS (
    SELECT chrom(region(gt)) AS chromosome, gt
    FROM individual_genotype WHERE ind_id = 1
)
SELECT i.id AS wolf_id, i.grp,
       genetic_distance(other.gt, wolf1.gt) AS distance,
       (i.grp = (SELECT grp FROM individual WHERE id = 1)) AS same_group
FROM individual i
JOIN individual_genotype other ON other.ind_id = i.id
JOIN wolf1 ON chrom(region(other.gt)) = wolf1.chromosome
WHERE i.species = 1 AND i.id <> 1
GROUP BY i.id, i.grp
ORDER BY distance NULLS LAST, i.id
LIMIT 3;

-- ============================================================
-- Q3: Final serial/parallel comparison and equality check.
-- ============================================================
SET jit = off;
SET enable_hashagg = off;
SET parallel_setup_cost = 0;
SET parallel_tuple_cost = 0;
SET min_parallel_table_scan_size = 0;

\echo '=== SERIAL REFERENCE ==='
SET max_parallel_workers_per_gather = 0;

EXPLAIN (ANALYZE, BUFFERS)
SELECT i.species, chrom(region(d.seq)) AS chromosome,
       reference(d.seq)
FROM individual_seq d
JOIN individual i ON i.id = d.ind_id
GROUP BY i.species, chrom(region(d.seq));

CREATE TEMP TABLE q3_serial AS
SELECT i.species, chrom(region(d.seq)) AS chromosome,
       reference(d.seq) AS seq
FROM individual_seq d
JOIN individual i ON i.id = d.ind_id
GROUP BY i.species, chrom(region(d.seq));

\echo '=== PARALLEL REFERENCE ==='
SET max_parallel_workers_per_gather = 4;

EXPLAIN (ANALYZE, BUFFERS)
SELECT i.species, chrom(region(d.seq)) AS chromosome,
       reference(d.seq)
FROM individual_seq d
JOIN individual i ON i.id = d.ind_id
GROUP BY i.species, chrom(region(d.seq));

CREATE TEMP TABLE q3_parallel AS
SELECT i.species, chrom(region(d.seq)) AS chromosome,
       reference(d.seq) AS seq
FROM individual_seq d
JOIN individual i ON i.id = d.ind_id
GROUP BY i.species, chrom(region(d.seq));

\echo '=== EXACT CORRECTNESS CHECK ==='
SELECT
  (SELECT count(*) FROM q3_serial) AS serial_groups,
  (SELECT count(*) FROM q3_parallel) AS parallel_groups,
  NOT EXISTS (
    (SELECT species, chromosome, seq::text FROM q3_serial
     EXCEPT ALL
     SELECT species, chromosome, seq::text FROM q3_parallel)
    UNION ALL
    (SELECT species, chromosome, seq::text FROM q3_parallel
     EXCEPT ALL
     SELECT species, chromosome, seq::text FROM q3_serial)
  ) AS identical;

RESET jit;
RESET enable_hashagg;
RESET parallel_setup_cost;
RESET parallel_tuple_cost;
RESET min_parallel_table_scan_size;
RESET max_parallel_workers_per_gather;

-- ============================================================
-- Q4: Which 5 individuals have most unknown genotype positions?
-- ============================================================
\echo '========== Q4: missing values =========='
EXPLAIN (ANALYZE, BUFFERS)
SELECT i.id, s.name AS species, i.grp,
       SUM((counts(g.gt))[4]) AS unknown_positions,
       SUM(length(g.gt)) AS total_positions,
       SUM((counts(g.gt))[4])::numeric /
           NULLIF(SUM(length(g.gt)), 0) AS missing_fraction
FROM individual i
JOIN species s ON s.id = i.species
JOIN individual_genotype g ON g.ind_id = i.id
GROUP BY i.id, s.name, i.grp
ORDER BY missing_fraction DESC NULLS LAST, i.id
LIMIT 5;

SELECT i.id, s.name AS species, i.grp,
       SUM((counts(g.gt))[4]) AS unknown_positions,
       SUM(length(g.gt)) AS total_positions,
       ROUND(100 * SUM((counts(g.gt))[4])::numeric /
             NULLIF(SUM(length(g.gt)), 0), 3) AS missing_percent
FROM individual i
JOIN species s ON s.id = i.species
JOIN individual_genotype g ON g.ind_id = i.id
GROUP BY i.id, s.name, i.grp
ORDER BY
    SUM((counts(g.gt))[4])::numeric /
    NULLIF(SUM(length(g.gt)), 0) DESC NULLS LAST,
    i.id
LIMIT 5;

-- ============================================================
-- Q5: Stored versus text size, per species, for BOTH custom types.
-- ============================================================
\echo '========== Q5: DNA and genotype compression =========='
EXPLAIN (ANALYZE, BUFFERS)
WITH dna_sizes AS (
    SELECT i.species,
           SUM(pg_column_size(d.seq)) AS stored_bytes,
           SUM(pg_column_size(d.seq::text)) AS text_bytes
    FROM individual_seq d
    JOIN individual i ON i.id = d.ind_id
    GROUP BY i.species
), genotype_sizes AS (
    SELECT i.species,
           SUM(pg_column_size(g.gt)) AS stored_bytes,
           SUM(pg_column_size(g.gt::text)) AS text_bytes
    FROM individual_genotype g
    JOIN individual i ON i.id = g.ind_id
    GROUP BY i.species
)
SELECT s.name,
       d.stored_bytes AS dna_stored, d.text_bytes AS dna_text,
       g.stored_bytes AS genotype_stored, g.text_bytes AS genotype_text
FROM species s
JOIN dna_sizes d ON d.species = s.id
JOIN genotype_sizes g ON g.species = s.id
ORDER BY s.id;

WITH dna_sizes AS (
    SELECT i.species,
           SUM(pg_column_size(d.seq)) AS stored_bytes,
           SUM(pg_column_size(d.seq::text)) AS text_bytes
    FROM individual_seq d
    JOIN individual i ON i.id = d.ind_id
    GROUP BY i.species
), genotype_sizes AS (
    SELECT i.species,
           SUM(pg_column_size(g.gt)) AS stored_bytes,
           SUM(pg_column_size(g.gt::text)) AS text_bytes
    FROM individual_genotype g
    JOIN individual i ON i.id = g.ind_id
    GROUP BY i.species
)
SELECT s.name,
       d.stored_bytes AS dna_stored, d.text_bytes AS dna_text,
       ROUND(d.text_bytes::numeric / NULLIF(d.stored_bytes,0), 2) AS dna_ratio,
       g.stored_bytes AS genotype_stored, g.text_bytes AS genotype_text,
       ROUND(g.text_bytes::numeric / NULLIF(g.stored_bytes,0), 2) AS genotype_ratio
FROM species s
JOIN dna_sizes d ON d.species = s.id
JOIN genotype_sizes g ON g.species = s.id
ORDER BY s.id;
