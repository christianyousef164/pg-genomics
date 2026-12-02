-- Professor's required long-DNA benchmark. Record actual timings.
\set ON_ERROR_STOP on
\timing on
CREATE TEMP TABLE long_dna(seq dna);
INSERT INTO long_dna
SELECT dna('1:1-5000000'::genomic_region, repeat('ACGT', 1250000));

\echo 'metadata-only length'
EXPLAIN (ANALYZE, BUFFERS)
SELECT length(seq) FROM long_dna;

\echo 'ten-base substring'
EXPLAIN (ANALYZE, BUFFERS)
SELECT substr(seq, '1:100-109'::genomic_region) FROM long_dna;

\echo 'full decoding (comparison)'
EXPLAIN (ANALYZE, BUFFERS)
SELECT length(seq::text) FROM long_dna;

\echo 'Correctness check, expected length 5 million and 10-base output'
SELECT length(seq), substr(seq, '1:100-109'::genomic_region)
FROM long_dna;
