
CREATE FUNCTION genomics_ready()
RETURNS text
AS 'MODULE_PATHNAME', 'genomics_ready'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE TYPE genomic_region;

CREATE FUNCTION genomic_region_in(cstring)
RETURNS genomic_region
AS 'MODULE_PATHNAME', 'genomic_region_in'
LANGUAGE C IMMUTABLE STRICT;

CREATE FUNCTION genomic_region_out(genomic_region)
RETURNS cstring
AS 'MODULE_PATHNAME', 'genomic_region_out'
LANGUAGE C IMMUTABLE STRICT;

CREATE TYPE genomic_region (
    INPUT = genomic_region_in,
    OUTPUT = genomic_region_out,
    INTERNALLENGTH = 12,
    ALIGNMENT = int4,
    STORAGE = plain
);



CREATE FUNCTION chrom(genomic_region)
RETURNS integer
AS 'MODULE_PATHNAME', 'genomic_region_chrom'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE FUNCTION start(genomic_region)
RETURNS integer
AS 'MODULE_PATHNAME', 'genomic_region_start'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE FUNCTION "end"(genomic_region)
RETURNS integer
AS 'MODULE_PATHNAME', 'genomic_region_end'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;


CREATE FUNCTION genomic_region_overlaps(
    genomic_region,
    genomic_region
)
RETURNS boolean
AS 'MODULE_PATHNAME', 'genomic_region_overlaps'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE OPERATOR && (
    LEFTARG = genomic_region,
    RIGHTARG = genomic_region,
    PROCEDURE = genomic_region_overlaps
);



CREATE FUNCTION genomic_region_contains(
    genomic_region, genomic_region
)
RETURNS boolean
AS 'MODULE_PATHNAME', 'genomic_region_contains'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE FUNCTION genomic_region_contained(
    genomic_region, genomic_region
)
RETURNS boolean
AS 'MODULE_PATHNAME', 'genomic_region_contained'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE FUNCTION genomic_region_equal(
    genomic_region, genomic_region
)
RETURNS boolean
AS 'MODULE_PATHNAME', 'genomic_region_equal'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;


CREATE OPERATOR @> (
    LEFTARG = genomic_region,
    RIGHTARG = genomic_region,
    PROCEDURE = genomic_region_contains
);

CREATE OPERATOR <@ (
    LEFTARG = genomic_region,
    RIGHTARG = genomic_region,
    PROCEDURE = genomic_region_contained
);

CREATE OPERATOR = (
    LEFTARG = genomic_region,
    RIGHTARG = genomic_region,
    PROCEDURE = genomic_region_equal
);



CREATE TYPE dna;

CREATE FUNCTION dna_in(cstring)
RETURNS dna
AS 'MODULE_PATHNAME', 'dna_in'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE FUNCTION dna_out(dna)
RETURNS cstring
AS 'MODULE_PATHNAME', 'dna_out'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE TYPE dna (
    INPUT = dna_in,
    OUTPUT = dna_out,
    INTERNALLENGTH = variable,
    ALIGNMENT = int4,
    STORAGE = external
);

CREATE FUNCTION length(dna)
RETURNS integer
AS 'MODULE_PATHNAME', 'dna_length'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;



CREATE FUNCTION region(dna)
RETURNS genomic_region
AS 'MODULE_PATHNAME', 'dna_region'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;


CREATE FUNCTION dna(genomic_region, text)
RETURNS dna
AS 'MODULE_PATHNAME', 'dna_from_region'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;


CREATE FUNCTION substr(dna, genomic_region)
RETURNS dna
AS 'MODULE_PATHNAME', 'dna_substr'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;


CREATE TYPE genotype;

CREATE FUNCTION genotype_in(cstring)
RETURNS genotype
AS 'MODULE_PATHNAME', 'genotype_in'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE FUNCTION genotype_out(genotype)
RETURNS cstring
AS 'MODULE_PATHNAME', 'genotype_out'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE TYPE genotype (
    INPUT = genotype_in,
    OUTPUT = genotype_out,
    INTERNALLENGTH = variable,
    ALIGNMENT = int4,
    STORAGE = external
);

CREATE FUNCTION region(genotype)
RETURNS genomic_region
AS 'MODULE_PATHNAME', 'genotype_region'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE FUNCTION length(genotype)
RETURNS integer
AS 'MODULE_PATHNAME', 'genotype_length'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE FUNCTION get(genotype, integer)
RETURNS smallint
AS 'MODULE_PATHNAME', 'genotype_get'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;

CREATE FUNCTION counts(genotype)
RETURNS integer[]
AS 'MODULE_PATHNAME', 'genotype_counts'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;


CREATE FUNCTION substr(genotype, genomic_region)
RETURNS genotype
AS 'MODULE_PATHNAME', 'genotype_substr'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;


CREATE FUNCTION genotype_contains(genotype, genotype)
RETURNS boolean
AS 'MODULE_PATHNAME', 'genotype_contains'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE COST 100;

CREATE OPERATOR @> (
    LEFTARG = genotype,
    RIGHTARG = genotype,
    PROCEDURE = genotype_contains
);

CREATE FUNCTION genotype(dna, dna, dna)
RETURNS genotype
AS 'MODULE_PATHNAME', 'genotype_from_dna'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;



CREATE FUNCTION reference_transfn(internal, dna)
RETURNS internal
AS 'MODULE_PATHNAME', 'reference_transfn'
LANGUAGE C PARALLEL SAFE;

CREATE FUNCTION reference_combinefn(internal, internal)
RETURNS internal
AS 'MODULE_PATHNAME', 'reference_combinefn'
LANGUAGE C PARALLEL SAFE;

CREATE FUNCTION reference_finalfn(internal)
RETURNS dna
AS 'MODULE_PATHNAME', 'reference_finalfn'
LANGUAGE C STRICT PARALLEL SAFE;

CREATE FUNCTION reference_serialfn(internal)
RETURNS bytea
AS 'MODULE_PATHNAME', 'reference_serialfn'
LANGUAGE C STRICT PARALLEL SAFE;

CREATE FUNCTION reference_deserialfn(bytea, internal)
RETURNS internal
AS 'MODULE_PATHNAME', 'reference_deserialfn'
LANGUAGE C STRICT PARALLEL SAFE;


CREATE AGGREGATE reference(dna) (
    SFUNC = reference_transfn,
    STYPE = internal,
    COMBINEFUNC = reference_combinefn,
    FINALFUNC = reference_finalfn,
    SERIALFUNC = reference_serialfn,
    DESERIALFUNC = reference_deserialfn,
    PARALLEL = SAFE
);

CREATE FUNCTION genetic_distance_transfn(
    internal, genotype, genotype
)
RETURNS internal
AS 'MODULE_PATHNAME', 'genetic_distance_transfn'
LANGUAGE C PARALLEL SAFE;


CREATE FUNCTION genetic_distance_combinefn(
    internal, internal
)
RETURNS internal
AS 'MODULE_PATHNAME', 'genetic_distance_combinefn'
LANGUAGE C PARALLEL SAFE;


CREATE FUNCTION genetic_distance_finalfn(internal)
RETURNS double precision
AS 'MODULE_PATHNAME', 'genetic_distance_finalfn'
LANGUAGE C PARALLEL SAFE;


CREATE FUNCTION genetic_distance_serialfn(internal)
RETURNS bytea
AS 'MODULE_PATHNAME', 'genetic_distance_serialfn'
LANGUAGE C STRICT PARALLEL SAFE;


CREATE FUNCTION genetic_distance_deserialfn(
    bytea, internal
)
RETURNS internal
AS 'MODULE_PATHNAME', 'genetic_distance_deserialfn'
LANGUAGE C STRICT PARALLEL SAFE;

CREATE AGGREGATE genetic_distance(genotype, genotype) (
    SFUNC = genetic_distance_transfn,
    STYPE = internal,
    COMBINEFUNC = genetic_distance_combinefn,
    FINALFUNC = genetic_distance_finalfn,
    SERIALFUNC = genetic_distance_serialfn,
    DESERIALFUNC = genetic_distance_deserialfn,
    PARALLEL = SAFE
);

CREATE FUNCTION genotype_gin_extract_value(genotype, internal)
RETURNS internal
AS 'MODULE_PATHNAME', 'genotype_gin_extract_value'
LANGUAGE C IMMUTABLE PARALLEL SAFE;

CREATE FUNCTION genotype_gin_extract_query(
    genotype, internal, smallint, internal, internal, internal, internal
)
RETURNS internal
AS 'MODULE_PATHNAME', 'genotype_gin_extract_query'
LANGUAGE C IMMUTABLE PARALLEL SAFE;

CREATE FUNCTION genotype_gin_consistent(
    internal, smallint, genotype, integer,
    internal, internal, internal, internal
)
RETURNS boolean
AS 'MODULE_PATHNAME', 'genotype_gin_consistent'
LANGUAGE C IMMUTABLE PARALLEL SAFE;

CREATE OPERATOR CLASS genotype_gin_ops
DEFAULT FOR TYPE genotype USING gin AS
    OPERATOR 1 @> (genotype, genotype),
    FUNCTION 1 pg_catalog.btint8cmp(bigint, bigint),
    FUNCTION 2 genotype_gin_extract_value(genotype, internal),
    FUNCTION 3 genotype_gin_extract_query(
        genotype, internal, smallint, internal, internal, internal, internal),
    FUNCTION 4 genotype_gin_consistent(
        internal, smallint, genotype, integer,
        internal, internal, internal, internal),
    STORAGE bigint;



-- BONUS: B-tree indexing for genomic_region

CREATE FUNCTION genomic_region_cmp(genomic_region, genomic_region)
RETURNS integer
AS 'MODULE_PATHNAME', 'genomic_region_cmp'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;


CREATE FUNCTION genomic_region_lt(genomic_region, genomic_region)
RETURNS boolean
AS 'MODULE_PATHNAME', 'genomic_region_lt'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;


CREATE FUNCTION genomic_region_le(genomic_region, genomic_region)
RETURNS boolean
AS 'MODULE_PATHNAME', 'genomic_region_le'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;


CREATE FUNCTION genomic_region_gt(genomic_region, genomic_region)
RETURNS boolean
AS 'MODULE_PATHNAME', 'genomic_region_gt'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;


CREATE FUNCTION genomic_region_ge(genomic_region, genomic_region)
RETURNS boolean
AS 'MODULE_PATHNAME', 'genomic_region_ge'
LANGUAGE C IMMUTABLE STRICT PARALLEL SAFE;


CREATE OPERATOR < (
    LEFTARG = genomic_region,
    RIGHTARG = genomic_region,
    PROCEDURE = genomic_region_lt,
    COMMUTATOR = >,
    RESTRICT = pg_catalog.scalarltsel
);


CREATE OPERATOR <= (
    LEFTARG = genomic_region,
    RIGHTARG = genomic_region,
    PROCEDURE = genomic_region_le,
    COMMUTATOR = >=,
    RESTRICT = pg_catalog.scalarlesel
);


CREATE OPERATOR > (
    LEFTARG = genomic_region,
    RIGHTARG = genomic_region,
    PROCEDURE = genomic_region_gt,
    COMMUTATOR = <,
    RESTRICT = pg_catalog.scalargtsel
);


CREATE OPERATOR >= (
    LEFTARG = genomic_region,
    RIGHTARG = genomic_region,
    PROCEDURE = genomic_region_ge,
    COMMUTATOR = <=,
    RESTRICT = pg_catalog.scalargesel
);


ALTER OPERATOR = (genomic_region, genomic_region)
SET (RESTRICT = pg_catalog.eqsel);


CREATE OPERATOR CLASS genomic_region_btree_ops
DEFAULT FOR TYPE genomic_region USING btree AS
    OPERATOR 1 < (genomic_region, genomic_region),
    OPERATOR 2 <= (genomic_region, genomic_region),
    OPERATOR 3 = (genomic_region, genomic_region),
    OPERATOR 4 >= (genomic_region, genomic_region),
    OPERATOR 5 > (genomic_region, genomic_region),
    FUNCTION 1 genomic_region_cmp(genomic_region, genomic_region);
