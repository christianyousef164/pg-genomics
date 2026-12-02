-- Run this ONCE, after loading the professor's raw schema + data,
-- after CREATE EXTENSION genomics, and after running tables.sql.
-- No data is invented. All source rows are from raw_seq.
\set ON_ERROR_STOP on
\timing on

\echo '=== Build individual_seq from both chromosome copies ==='
INSERT INTO individual_seq (ind_id, copy, seq)
SELECT r.ind_id, r.copy,
       dna(s.chromosomes[r.chrom]::genomic_region, r.letters)
FROM raw_seq r
JOIN individual i ON i.id = r.ind_id
JOIN species s ON s.id = i.species;

\echo '=== Build reference_seq for each species/chromosome ==='
INSERT INTO reference_seq (species, seq)
SELECT i.species, reference(d.seq)
FROM individual_seq d
JOIN individual i ON i.id = d.ind_id
GROUP BY i.species, chrom(region(d.seq));

\echo '=== Build each individual genotype from two DNA copies + reference ==='
INSERT INTO individual_genotype (ind_id, gt)
SELECT i.id, genotype(a.seq, b.seq, ref.seq)
FROM individual i
JOIN individual_seq a ON a.ind_id = i.id AND a.copy = 1
JOIN individual_seq b ON b.ind_id = i.id AND b.copy = 2
   AND chrom(region(b.seq)) = chrom(region(a.seq))
JOIN reference_seq ref ON ref.species = i.species
   AND chrom(region(ref.seq)) = chrom(region(a.seq));

-- Ordinary join indexes; GIN is created in the Q1 benchmark script.
CREATE INDEX individual_seq_ind_copy_idx ON individual_seq (ind_id, copy);
CREATE INDEX individual_genotype_ind_idx ON individual_genotype (ind_id);
CREATE INDEX reference_seq_species_idx ON reference_seq (species);
ANALYZE individual_seq;
ANALYZE reference_seq;
ANALYZE individual_genotype;

\echo '=== Expected 3240 individual_seq, 9 reference_seq, 1620 genotype rows ==='
SELECT (SELECT count(*) FROM individual_seq) AS dna_rows,
       (SELECT count(*) FROM reference_seq) AS reference_rows,
       (SELECT count(*) FROM individual_genotype) AS genotype_rows;
