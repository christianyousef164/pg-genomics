-- Test the extension on small, auditable cases before the big dataset.
-- Requires CREATE EXTENSION genomics in the connected database.
\set ON_ERROR_STOP on

\echo 'DNA constructor, length, region, and substring'
SELECT '1:1-7 GATTACA'::dna AS dna_value,
       length('1:1-7 GATTACA'::dna) AS dna_length,
       substr('1:1-7 GATTACA'::dna,
              '1:2-4'::genomic_region) AS dna_part;

\echo 'Genotype RLE functions'
SELECT '1:1-10 00100001?0'::genotype AS genotype_value,
       length('1:1-10 00100001?0'::genotype) AS genotype_length,
       get('1:1-10 00100001?0'::genotype, 3) AS pos3,
       counts('1:1-10 00100001?0'::genotype) AS counts,
       substr('1:1-10 00100001?0'::genotype,
              '1:2-4'::genomic_region) AS genotype_part;

\echo 'Reference: expect 1:1-4 ACGN'
SELECT reference(seq) FROM (
    VALUES ('1:1-4 ACGN'::dna), ('1:1-4 AGGN'::dna)
) t(seq);

\echo 'Distance: expected 1/9 approx 0.111111'
SELECT genetic_distance(a, b) FROM (
    VALUES ('1:1-10 0000000010'::genotype,
            '1:1-10 00100001?0'::genotype)
) t(a,b);

\echo 'GIN exact correctness across wildcard/zero/mutation cases'
CREATE TEMP TABLE gin_check (id integer, gt genotype);
INSERT INTO gin_check VALUES
(1, '1:1-10 00100001?0'),
(2, '1:1-10 0000000000'),
(3, '1:1-10 0010000100'),
(4, '2:1-10 00100001?0'),
(5, '1:1-10 ??????????'),
(6, '1:1-10 2222222222');
CREATE INDEX gin_check_idx ON gin_check USING gin (gt genotype_gin_ops);

-- Baseline without using the GIN index.
SET enable_bitmapscan = off;
CREATE TEMP TABLE baseline AS
SELECT p.pattern::text AS pattern, g.id
FROM gin_check g CROSS JOIN (
    VALUES ('1:3-8 1????1'::genotype),
           ('1:1-10 0?????????'::genotype),
           ('1:1-10 ??????????'::genotype),
           ('1:1-10 2?????????'::genotype),
           ('2:3-8 1????1'::genotype)
) p(pattern)
WHERE g.gt @> p.pattern;

-- Index-backed execution, with the same results required.
SET enable_bitmapscan = on;
SET enable_seqscan = off;
CREATE TEMP TABLE indexed AS
SELECT p.pattern::text AS pattern, g.id
FROM gin_check g CROSS JOIN (
    VALUES ('1:3-8 1????1'::genotype),
           ('1:1-10 0?????????'::genotype),
           ('1:1-10 ??????????'::genotype),
           ('1:1-10 2?????????'::genotype),
           ('2:3-8 1????1'::genotype)
) p(pattern)
WHERE g.gt @> p.pattern;

RESET enable_seqscan;
RESET enable_bitmapscan;

-- Both directions of EXCEPT must be empty, including duplicates.
SELECT NOT EXISTS (
    (SELECT * FROM baseline EXCEPT ALL SELECT * FROM indexed)
    UNION ALL
    (SELECT * FROM indexed EXCEPT ALL SELECT * FROM baseline)
) AS gin_results_identical;

-- Show selected rows for manual verification.
SELECT * FROM indexed ORDER BY pattern, id;
