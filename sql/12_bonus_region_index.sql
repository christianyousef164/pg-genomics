\set ON_ERROR_STOP on
\timing on

SET jit = off;

-- Test the comparison operators.

SELECT
    '1:10-20'::genomic_region < '1:15-25'::genomic_region AS less,
    '1:10-20'::genomic_region <= '1:10-20'::genomic_region AS less_equal,
    '2:10-20'::genomic_region > '1:10-20'::genomic_region AS greater,
    '1:10-20'::genomic_region >= '1:10-20'::genomic_region AS greater_equal;

-- Generate 90,000 synthetic genomic regions.

CREATE TEMP TABLE bonus_regions (
    r genomic_region
);

INSERT INTO bonus_regions
SELECT format('%s:%s-%s', c, p, p + 49)::genomic_region
FROM generate_series(1, 3) AS c
CROSS JOIN generate_series(1, 30000) AS p;

ANALYZE bonus_regions;

\echo '=== WITHOUT INDEX ==='

EXPLAIN (ANALYZE, BUFFERS)
SELECT r
FROM bonus_regions
WHERE r = '2:12345-12394'::genomic_region;

\echo '=== CREATE BTREE INDEX ==='

CREATE INDEX bonus_region_idx
ON bonus_regions USING btree (r);

ANALYZE bonus_regions;

\echo '=== WITH INDEX ==='

EXPLAIN (ANALYZE, BUFFERS)
SELECT r
FROM bonus_regions
WHERE r = '2:12345-12394'::genomic_region;

\echo '=== RESULT ==='

SELECT r
FROM bonus_regions
WHERE r = '2:12345-12394'::genomic_region;

\echo '=== COORDINATE RANGE SEARCH ==='

EXPLAIN (ANALYZE, BUFFERS)
SELECT r
FROM bonus_regions
WHERE r >= '2:12345-12394'::genomic_region
  AND r < '2:12355-12404'::genomic_region
ORDER BY r;

