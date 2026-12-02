#include "postgres.h"
#include "access/gin.h"
#include "varatt.h"
#include "fmgr.h"
#include "utils/builtins.h"

#include <errno.h>
#include <limits.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include "utils/memutils.h"
#include "utils/array.h"
#include "catalog/pg_type_d.h"

PG_MODULE_MAGIC;

PG_FUNCTION_INFO_V1(genomics_ready);
Datum genomics_ready(PG_FUNCTION_ARGS)
{
    PG_RETURN_TEXT_P(cstring_to_text("C extension ready"));
}

typedef struct
{
    int32 chrom;
    int32 start;
    int32 end;
} GenomicRegion;

static int32
read_positive_int(const char **text)
{
    char *end;
    long value;

    if (**text < '0' || **text > '9')
        ereport(ERROR,
                (errmsg("Expected a positive integer")));

    errno = 0;
    value = strtol(*text, &end, 10);

    if (end == *text || errno == ERANGE ||
        value <= 0 || value > INT_MAX)
        ereport(ERROR,
                (errmsg("Invalid region number")));

    *text = end;
    return (int32)value;
}

PG_FUNCTION_INFO_V1(genomic_region_in);

Datum genomic_region_in(PG_FUNCTION_ARGS)
{
    const char *text = PG_GETARG_CSTRING(0);
    GenomicRegion *r = palloc(sizeof(GenomicRegion));

    r->chrom = read_positive_int(&text);

    if (*text != ':')
        ereport(ERROR, (errmsg("Expected ':'")));
    text++;

    r->start = read_positive_int(&text);
    r->end = r->start;

    if (*text == '-')
    {
        text++;
        r->end = read_positive_int(&text);
    }

    if (*text != '\0' || r->start > r->end)
        ereport(ERROR, (errmsg("Invalid genomic region")));

    PG_RETURN_POINTER(r);
}

PG_FUNCTION_INFO_V1(genomic_region_out);

Datum genomic_region_out(PG_FUNCTION_ARGS)
{
    GenomicRegion *r = (GenomicRegion *)
        PG_GETARG_POINTER(0);

    char *result;

    if (r->start == r->end)
        result = psprintf("%d:%d",
                          r->chrom, r->start);
    else
        result = psprintf("%d:%d-%d",
                          r->chrom, r->start, r->end);

    PG_RETURN_CSTRING(result);
}

PG_FUNCTION_INFO_V1(genomic_region_chrom);

Datum genomic_region_chrom(PG_FUNCTION_ARGS)
{
    GenomicRegion *r = (GenomicRegion *)
        PG_GETARG_POINTER(0);

    PG_RETURN_INT32(r->chrom);
}

PG_FUNCTION_INFO_V1(genomic_region_start);

Datum genomic_region_start(PG_FUNCTION_ARGS)
{
    GenomicRegion *r = (GenomicRegion *)
        PG_GETARG_POINTER(0);

    PG_RETURN_INT32(r->start);
}

PG_FUNCTION_INFO_V1(genomic_region_end);

Datum genomic_region_end(PG_FUNCTION_ARGS)
{
    GenomicRegion *r = (GenomicRegion *)
        PG_GETARG_POINTER(0);

    PG_RETURN_INT32(r->end);
}

PG_FUNCTION_INFO_V1(genomic_region_overlaps);

Datum genomic_region_overlaps(PG_FUNCTION_ARGS)
{
    GenomicRegion *a = (GenomicRegion *)
        PG_GETARG_POINTER(0);

    GenomicRegion *b = (GenomicRegion *)
        PG_GETARG_POINTER(1);

    PG_RETURN_BOOL(
        a->chrom == b->chrom &&
        a->start <= b->end &&
        b->start <= a->end);
}

PG_FUNCTION_INFO_V1(genomic_region_contains);

Datum genomic_region_contains(PG_FUNCTION_ARGS)
{
    GenomicRegion *a = (GenomicRegion *)
        PG_GETARG_POINTER(0);
    GenomicRegion *b = (GenomicRegion *)
        PG_GETARG_POINTER(1);

    PG_RETURN_BOOL(
        a->chrom == b->chrom &&
        a->start <= b->start &&
        a->end >= b->end);
}

PG_FUNCTION_INFO_V1(genomic_region_contained);

Datum genomic_region_contained(PG_FUNCTION_ARGS)
{
    GenomicRegion *a = (GenomicRegion *)
        PG_GETARG_POINTER(0);
    GenomicRegion *b = (GenomicRegion *)
        PG_GETARG_POINTER(1);

    PG_RETURN_BOOL(
        a->chrom == b->chrom &&
        a->start >= b->start &&
        a->end <= b->end);
}

PG_FUNCTION_INFO_V1(genomic_region_equal);

Datum genomic_region_equal(PG_FUNCTION_ARGS)
{
    GenomicRegion *a = (GenomicRegion *)
        PG_GETARG_POINTER(0);
    GenomicRegion *b = (GenomicRegion *)
        PG_GETARG_POINTER(1);

    PG_RETURN_BOOL(
        a->chrom == b->chrom &&
        a->start == b->start &&
        a->end == b->end);
}

typedef struct
{
    int32 vl_len_;

    int32 chrom;
    int32 start;
    int32 end;
    int32 length;

    uint8 packed[FLEXIBLE_ARRAY_MEMBER];
} DnaValue;

static void
dna_set_base(uint8 data[], size_t index, unsigned code)
{
    for (int i = 0; i < 3; i++)
    {
        size_t position = index * 3 + i;

        size_t byte = position / 8;
        int place = position % 8;

        int bit = (code >> i) & 1;

        data[byte] |= bit << place;
    }
}

static unsigned
dna_get_base(const uint8 data[], size_t index)
{
    unsigned code = 0;

    for (int i = 0; i < 3; i++)
    {
        size_t position = index * 3 + i;

        size_t byte = position / 8;
        int place = position % 8;

        int bit = (data[byte] >> place) & 1;

        code |= bit << i;
    }

    return code;
}

static DnaValue *
dna_create(int32 chrom, int32 start, int32 end,
           const char *sequence)
{
    Size n = strlen(sequence);
    Size bytes;
    Size total;
    DnaValue *dna;
    Size i;

    if (chrom < 1 || start < 1 || end < start ||
        n > INT_MAX ||
        n != (Size)((int64)end - start + 1))
        ereport(ERROR, (errmsg("Invalid DNA region or length")));

    bytes = (n * 3 + 7) / 8;
    total = offsetof(DnaValue, packed) + bytes;

    if (!AllocSizeIsValid(total))
        ereport(ERROR, (errmsg("DNA too large")));

    dna = palloc0(total);
    SET_VARSIZE(dna, total);

    dna->chrom = chrom;
    dna->start = start;
    dna->end = end;
    dna->length = (int32)n;

    for (i = 0; i < n; i++)
    {
        unsigned code;

        switch (sequence[i])
        {
        case 'A':
        case 'a':
            code = 0;
            break;
        case 'C':
        case 'c':
            code = 1;
            break;
        case 'G':
        case 'g':
            code = 2;
            break;
        case 'T':
        case 't':
            code = 3;
            break;
        case 'N':
        case 'n':
            code = 4;
            break;
        default:
            ereport(ERROR, (errmsg("Invalid DNA letter")));
        }

        dna_set_base(dna->packed, i, code);
    }

    return dna;
}

PG_FUNCTION_INFO_V1(dna_in);

Datum dna_in(PG_FUNCTION_ARGS)
{
    const char *text = PG_GETARG_CSTRING(0);

    int32 chrom = read_positive_int(&text);

    if (*text != ':')
        ereport(ERROR, (errmsg("Expected ':'")));
    text++;

    int32 start = read_positive_int(&text);
    int32 end = start;

    if (*text == '-')
    {
        text++;
        end = read_positive_int(&text);
    }

    if (*text != ' ')
        ereport(ERROR, (errmsg("Expected space before DNA")));
    text++;

    DnaValue *dna = dna_create(chrom, start, end, text);

    PG_RETURN_POINTER(dna);
}

PG_FUNCTION_INFO_V1(dna_out);

Datum dna_out(PG_FUNCTION_ARGS)
{
    DnaValue *dna = (DnaValue *)
        PG_GETARG_VARLENA_P(0);

    char *sequence;
    char *result;
    int i;

    sequence = palloc(dna->length + 1);

    for (i = 0; i < dna->length; i++)
    {

        unsigned code = dna_get_base(dna->packed, i);

        if (code > 4)
            ereport(ERROR, (errmsg("Invalid DNA code")));

        sequence[i] = "ACGTN"[code];
    }

    sequence[dna->length] = '\0';

    result = psprintf("%d:%d-%d %s",
                      dna->chrom,
                      dna->start,
                      dna->end,
                      sequence);

    pfree(sequence);

    PG_RETURN_CSTRING(result);
}

PG_FUNCTION_INFO_V1(dna_length);

Datum dna_length(PG_FUNCTION_ARGS)
{
    DnaValue *dna;
    int32 result;

    dna = (DnaValue *)
        PG_DETOAST_DATUM_SLICE(PG_GETARG_DATUM(0), 0, 16);

    result = dna->length;

    pfree(dna);

    PG_RETURN_INT32(result);
}

PG_FUNCTION_INFO_V1(dna_region);

Datum dna_region(PG_FUNCTION_ARGS)
{
    DnaValue *dna;
    GenomicRegion *r;

    dna = (DnaValue *)
        PG_DETOAST_DATUM_SLICE(PG_GETARG_DATUM(0), 0, 12);

    r = palloc(sizeof(GenomicRegion));

    r->chrom = dna->chrom;
    r->start = dna->start;
    r->end = dna->end;

    pfree(dna);

    PG_RETURN_POINTER(r);
}

PG_FUNCTION_INFO_V1(dna_from_region);

Datum dna_from_region(PG_FUNCTION_ARGS)
{
    GenomicRegion *r;
    char *sequence;
    DnaValue *dna;

    r = (GenomicRegion *)PG_GETARG_POINTER(0);

    sequence = text_to_cstring(PG_GETARG_TEXT_PP(1));

    dna = dna_create(r->chrom, r->start,
                     r->end, sequence);

    pfree(sequence);

    PG_RETURN_POINTER(dna);
}

PG_FUNCTION_INFO_V1(dna_substr);

Datum dna_substr(PG_FUNCTION_ARGS)
{
    DnaValue *dna;
    GenomicRegion *r;
    struct varlena *part;
    char *letters;
    DnaValue *result;

    Size start, count, skip, first_byte, bytes;
    Size i;

    dna = (DnaValue *)
        PG_DETOAST_DATUM_SLICE(PG_GETARG_DATUM(0), 0, 12);

    r = (GenomicRegion *)PG_GETARG_POINTER(1);

    if (dna->chrom != r->chrom ||
        r->start < dna->start ||
        r->end > dna->end)
        ereport(ERROR, (errmsg("Region outside DNA")));

    start = r->start - dna->start;
    count = r->end - r->start + 1;

    first_byte = (start / 8) * 3;
    skip = start % 8;
    bytes = ((skip + count) * 3 + 7) / 8;

    part = PG_DETOAST_DATUM_SLICE(
        PG_GETARG_DATUM(0), 16 + first_byte, bytes);

    letters = palloc(count + 1);

    for (i = 0; i < count; i++)
    {
        unsigned code = dna_get_base(
            (const uint8 *)VARDATA(part), skip + i);

        if (code > 4)
            ereport(ERROR, (errmsg("Invalid DNA code")));

        letters[i] = "ACGTN"[code];
    }

    letters[count] = '\0';

    result = dna_create(r->chrom, r->start,
                        r->end, letters);

    pfree(letters);
    pfree(part);
    pfree(dna);

    PG_RETURN_POINTER(result);
}

typedef struct
{
    char value;
    int32 count;
} GenotypeRun;

typedef struct
{
    int32 vl_len_;

    int32 chrom;
    int32 start;
    int32 end;
    int32 length;

    int32 n_runs;
    GenotypeRun runs[FLEXIBLE_ARRAY_MEMBER];

} GenotypeValue;

static GenotypeValue *
genotype_create(int32 chrom, int32 start, int32 end,
                const char *values)
{
    Size n = strlen(values);
    int32 n_runs = 0;
    Size i;
    int run = 0;
    Size total;
    GenotypeValue *g;

    if (chrom < 1 || start < 1 || end < start ||
        n > INT_MAX ||
        n != (Size)((int64)end - start + 1))
        ereport(ERROR, (errmsg("Invalid genotype length")));

    for (i = 0; i < n; i++)
    {
        if (values[i] != '0' && values[i] != '1' &&
            values[i] != '2' && values[i] != '?')
            ereport(ERROR, (errmsg("Invalid genotype value")));

        if (i == 0 || values[i] != values[i - 1])
            n_runs++;
    }

    total = offsetof(GenotypeValue, runs) + (Size)n_runs * sizeof(GenotypeRun);

    if (!AllocSizeIsValid(total))
        ereport(ERROR, (errmsg("Genotype too large")));

    g = palloc0(total);
    SET_VARSIZE(g, total);

    g->chrom = chrom;
    g->start = start;
    g->end = end;
    g->length = (int32)n;
    g->n_runs = n_runs;
    for (i = 0; i < n; i++)
    {
        if (i == 0 || values[i] != values[i - 1])
        {
            g->runs[run].value = values[i];
            g->runs[run].count = 1;
            run++;
        }
        else
        {
            g->runs[run - 1].count++;
        }
    }

    return g;
}

PG_FUNCTION_INFO_V1(genotype_in);

Datum genotype_in(PG_FUNCTION_ARGS)
{
    const char *text = PG_GETARG_CSTRING(0);

    int32 chrom, start, end;
    GenotypeValue *g;

    chrom = read_positive_int(&text);

    if (*text != ':')
        ereport(ERROR, (errmsg("Expected ':'")));
    text++;

    start = read_positive_int(&text);
    end = start;

    if (*text == '-')
    {
        text++;
        end = read_positive_int(&text);
    }

    if (*text != ' ')
        ereport(ERROR, (errmsg("Expected space")));
    text++;

    g = genotype_create(chrom, start, end, text);

    PG_RETURN_POINTER(g);
}

PG_FUNCTION_INFO_V1(genotype_out);

Datum genotype_out(PG_FUNCTION_ARGS)
{
    GenotypeValue *g = (GenotypeValue *)
        PG_GETARG_VARLENA_P(0);

    char *sequence = palloc(g->length + 1);
    char *result;
    int i, j;
    int pos = 0;

    for (i = 0; i < g->n_runs; i++)
    {

        for (j = 0; j < g->runs[i].count; j++)
        {
            sequence[pos] = g->runs[i].value;
            pos++;
        }
    }

    sequence[pos] = '\0';

    result = psprintf("%d:%d-%d %s",
                      g->chrom, g->start,
                      g->end, sequence);

    pfree(sequence);

    PG_RETURN_CSTRING(result);
}

PG_FUNCTION_INFO_V1(genotype_region);

Datum genotype_region(PG_FUNCTION_ARGS)
{
    GenotypeValue *g;
    GenomicRegion *r;

    g = (GenotypeValue *)
        PG_DETOAST_DATUM_SLICE(PG_GETARG_DATUM(0), 0, 16);

    r = palloc(sizeof(GenomicRegion));

    r->chrom = g->chrom;
    r->start = g->start;
    r->end = g->end;

    pfree(g);

    PG_RETURN_POINTER(r);
}

PG_FUNCTION_INFO_V1(genotype_length);

Datum genotype_length(PG_FUNCTION_ARGS)
{
    GenotypeValue *g;
    int32 n;

    g = (GenotypeValue *)
        PG_DETOAST_DATUM_SLICE(PG_GETARG_DATUM(0), 0, 16);

    n = g->length;

    pfree(g);

    PG_RETURN_INT32(n);
}

PG_FUNCTION_INFO_V1(genotype_get);

Datum genotype_get(PG_FUNCTION_ARGS)
{
    GenotypeValue *g = (GenotypeValue *)
        PG_GETARG_VARLENA_P(0);

    int pos = PG_GETARG_INT32(1);
    int64 first = g->start;
    int64 last;
    int i;

    if (pos < g->start || pos > g->end)
        ereport(ERROR, (errmsg("Invalid position")));

    for (i = 0; i < g->n_runs; i++)
    {

        last = first + g->runs[i].count - 1;

        if (pos <= last)
        {

            if (g->runs[i].value == '?')
                PG_RETURN_NULL();

            PG_RETURN_INT16(g->runs[i].value - '0');
        }

        first = last + 1;
    }

    ereport(ERROR, (errmsg("Invalid genotype runs")));
    PG_RETURN_NULL();
}

PG_FUNCTION_INFO_V1(genotype_counts);

Datum genotype_counts(PG_FUNCTION_ARGS)
{
    GenotypeValue *g = (GenotypeValue *)
        PG_GETARG_VARLENA_P(0);

    int32 counts[4] = {0, 0, 0, 0};
    Datum result[4];
    int i;

    for (i = 0; i < g->n_runs; i++)
    {

        char value = g->runs[i].value;
        int count = g->runs[i].count;

        if (value == '0')
            counts[0] += count;
        else if (value == '1')
            counts[1] += count;
        else if (value == '2')
            counts[2] += count;
        else if (value == '?')
            counts[3] += count;
        else
            ereport(ERROR, (errmsg("Invalid genotype run")));
    }

    for (i = 0; i < 4; i++)
        result[i] = Int32GetDatum(counts[i]);

    PG_RETURN_ARRAYTYPE_P(
        construct_array(result, 4, INT4OID, 4, true, 'i'));
}

PG_FUNCTION_INFO_V1(genotype_substr);

Datum genotype_substr(PG_FUNCTION_ARGS)
{
    GenotypeValue *g = (GenotypeValue *)
        PG_GETARG_VARLENA_P(0);

    GenomicRegion *r = (GenomicRegion *)
        PG_GETARG_POINTER(1);

    GenotypeValue *result;
    int64 first = g->start;
    int64 last, from, to;
    Size total;
    int i;

    if (g->chrom != r->chrom ||
        r->start < g->start ||
        r->end > g->end)
        ereport(ERROR, (errmsg("Region outside genotype")));

    total = offsetof(GenotypeValue, runs) + (Size)g->n_runs * sizeof(GenotypeRun);

    if (!AllocSizeIsValid(total))
        ereport(ERROR, (errmsg("Genotype too large")));

    result = palloc0(total);

    result->chrom = r->chrom;
    result->start = r->start;
    result->end = r->end;
    result->length = r->end - r->start + 1;
    result->n_runs = 0;

    for (i = 0; i < g->n_runs; i++)
    {

        last = first + g->runs[i].count - 1;

        from = Max(first, r->start);
        to = Min(last, r->end);

        if (from <= to)
        {
            int j = result->n_runs;

            result->runs[j].value = g->runs[i].value;
            result->runs[j].count = to - from + 1;

            result->n_runs++;
        }

        first = last + 1;
    }

    SET_VARSIZE(result,
                offsetof(GenotypeValue, runs) + (Size)result->n_runs * sizeof(GenotypeRun));

    PG_RETURN_POINTER(result);
}

PG_FUNCTION_INFO_V1(genotype_contains);

Datum genotype_contains(PG_FUNCTION_ARGS)
{
    GenotypeValue *g = (GenotypeValue *)
        PG_GETARG_VARLENA_P(0);

    GenotypeValue *p = (GenotypeValue *)
        PG_GETARG_VARLENA_P(1);

    int i = 0, j = 0;
    int64 g_first = g->start;
    int64 p_first = p->start;
    int64 g_last, p_last;

    if (g->chrom != p->chrom ||
        p->start < g->start ||
        p->end > g->end)
        PG_RETURN_BOOL(false);

    while (i < g->n_runs && j < p->n_runs)
    {

        g_last = g_first + g->runs[i].count - 1;
        p_last = p_first + p->runs[j].count - 1;

        if (g_last < p_first)
        {
            g_first = g_last + 1;
            i++;
            continue;
        }

        if (p->runs[j].value != '?' &&
            p->runs[j].value != g->runs[i].value)
            PG_RETURN_BOOL(false);

        if (g_last <= p_last)
        {
            g_first = g_last + 1;
            i++;
        }

        if (p_last <= g_last)
        {
            p_first = p_last + 1;
            j++;
        }
    }

    PG_RETURN_BOOL(j == p->n_runs);
}

PG_FUNCTION_INFO_V1(genotype_from_dna);

Datum genotype_from_dna(PG_FUNCTION_ARGS)
{
    DnaValue *a = (DnaValue *)PG_GETARG_VARLENA_P(0);
    DnaValue *b = (DnaValue *)PG_GETARG_VARLENA_P(1);
    DnaValue *ref = (DnaValue *)PG_GETARG_VARLENA_P(2);

    GenotypeValue *g;
    Size size;
    int i;
    unsigned x, y, z;
    char value;

    if (a->chrom != b->chrom || a->chrom != ref->chrom ||
        a->start != b->start || a->start != ref->start ||
        a->end != b->end || a->end != ref->end)
        ereport(ERROR, (errmsg("DNA regions must match")));

    size = offsetof(GenotypeValue, runs) + (Size)a->length * sizeof(GenotypeRun);

    if (!AllocSizeIsValid(size))
        ereport(ERROR, (errmsg("Genotype too large")));

    g = palloc0(size);

    g->chrom = a->chrom;
    g->start = a->start;
    g->end = a->end;
    g->length = a->length;
    g->n_runs = 0;

    for (i = 0; i < a->length; i++)
    {

        x = dna_get_base(a->packed, i);
        y = dna_get_base(b->packed, i);
        z = dna_get_base(ref->packed, i);

        if (x == 4 || y == 4)
            value = '?';
        else
            value = '0' + (x != z) + (y != z);

        if (g->n_runs > 0 &&
            g->runs[g->n_runs - 1].value == value)
        {

            g->runs[g->n_runs - 1].count++;
        }
        else
        {
            g->runs[g->n_runs].value = value;
            g->runs[g->n_runs].count = 1;
            g->n_runs++;
        }
    }

    size = offsetof(GenotypeValue, runs) + (Size)g->n_runs * sizeof(GenotypeRun);

    g = repalloc(g, size);
    SET_VARSIZE(g, size);

    PG_RETURN_POINTER(g);
}

typedef struct
{
    int32 chrom;
    int32 start;
    int32 end;
    int32 length;

    int32 votes[FLEXIBLE_ARRAY_MEMBER];
} ReferenceState;

static char
reference_best_base(const int32 votes[4])
{
    const char letters[] = "ACGT";
    int best = 0;

    for (int i = 1; i < 4; i++)
    {
        if (votes[i] > votes[best])
            best = i;
    }

    if (votes[best] == 0)
        return 'N';

    return letters[best];
}

static Size
reference_state_size(int32 length)
{
    Size header = offsetof(ReferenceState, votes);

    if (length <= 0 ||
        (Size)length > (MaxAllocSize - header) /
                           (4 * sizeof(int32)))
        ereport(ERROR, (errmsg("Reference is too large")));

    return header + (Size)length * 4 * sizeof(int32);
}

static ReferenceState *
reference_new(int32 chrom, int32 start, int32 end,
              int32 length, MemoryContext context)
{
    ReferenceState *s = MemoryContextAllocZero(
        context, reference_state_size(length));

    s->chrom = chrom;
    s->start = start;
    s->end = end;
    s->length = length;

    return s;
}

PG_FUNCTION_INFO_V1(reference_transfn);

Datum reference_transfn(PG_FUNCTION_ARGS)
{
    MemoryContext aggcontext;
    ReferenceState *s;
    DnaValue *dna;
    int i;

    if (!AggCheckCallContext(fcinfo, &aggcontext))
        ereport(ERROR, (errmsg("Not an aggregate")));

    s = PG_ARGISNULL(0) ? NULL : (ReferenceState *)PG_GETARG_POINTER(0);

    if (PG_ARGISNULL(1))
    {
        if (s == NULL)
            PG_RETURN_NULL();

        PG_RETURN_POINTER(s);
    }

    dna = (DnaValue *)PG_GETARG_VARLENA_P(1);

    if (s == NULL)
    {
        s = reference_new(dna->chrom, dna->start,
                          dna->end, dna->length,
                          aggcontext);
    }
    else if (s->chrom != dna->chrom ||
             s->start != dna->start ||
             s->end != dna->end ||
             s->length != dna->length)
    {
        ereport(ERROR, (errmsg("DNA regions must match")));
    }

    for (i = 0; i < dna->length; i++)
    {
        unsigned code = dna_get_base(dna->packed, i);
        Size k;

        if (code > 4)
            ereport(ERROR, (errmsg("Invalid DNA code")));

        if (code == 4)
            continue;

        k = (Size)i * 4 + code;

        if (s->votes[k] == INT_MAX)
            ereport(ERROR, (errmsg("Vote count overflow")));

        s->votes[k]++;
    }

    PG_RETURN_POINTER(s);
}

PG_FUNCTION_INFO_V1(reference_combinefn);

Datum reference_combinefn(PG_FUNCTION_ARGS)
{
    MemoryContext aggcontext;
    ReferenceState *a;
    ReferenceState *b;
    Size i;

    if (!AggCheckCallContext(fcinfo, &aggcontext))
        ereport(ERROR, (errmsg("Not an aggregate")));

    a = PG_ARGISNULL(0) ? NULL : (ReferenceState *)PG_GETARG_POINTER(0);

    b = PG_ARGISNULL(1) ? NULL : (ReferenceState *)PG_GETARG_POINTER(1);

    if (b == NULL)
    {
        if (a == NULL)
            PG_RETURN_NULL();

        PG_RETURN_POINTER(a);
    }

    if (a == NULL)
    {
        Size size = reference_state_size(b->length);

        a = MemoryContextAlloc(aggcontext, size);
        memcpy(a, b, size);

        PG_RETURN_POINTER(a);
    }

    if (a->chrom != b->chrom ||
        a->start != b->start ||
        a->end != b->end ||
        a->length != b->length)
        ereport(ERROR, (errmsg("DNA regions must match")));

    for (i = 0; i < (Size)a->length * 4; i++)
    {
        if (b->votes[i] > INT_MAX - a->votes[i])
            ereport(ERROR, (errmsg("Vote count overflow")));

        a->votes[i] += b->votes[i];
    }

    PG_RETURN_POINTER(a);
}

PG_FUNCTION_INFO_V1(reference_finalfn);

Datum reference_finalfn(PG_FUNCTION_ARGS)
{
    ReferenceState *s;
    char *letters;
    DnaValue *result;
    int i;

    if (PG_ARGISNULL(0))
        PG_RETURN_NULL();

    s = (ReferenceState *)PG_GETARG_POINTER(0);

    letters = palloc((Size)s->length + 1);

    for (i = 0; i < s->length; i++)
    {
        letters[i] =
            reference_best_base(&s->votes[(Size)i * 4]);
    }

    letters[s->length] = '\0';

    result = dna_create(s->chrom, s->start,
                        s->end, letters);

    pfree(letters);

    PG_RETURN_POINTER(result);
}

PG_FUNCTION_INFO_V1(reference_serialfn);

Datum reference_serialfn(PG_FUNCTION_ARGS)
{
    ReferenceState *s =
        (ReferenceState *)PG_GETARG_POINTER(0);

    Size size = reference_state_size(s->length);
    bytea *out;

    if (!AllocSizeIsValid(VARHDRSZ + size))
        ereport(ERROR, (errmsg("Reference state too large")));

    out = palloc(VARHDRSZ + size);

    SET_VARSIZE(out, VARHDRSZ + size);

    memcpy(VARDATA(out), s, size);

    PG_RETURN_BYTEA_P(out);
}

PG_FUNCTION_INFO_V1(reference_deserialfn);

Datum reference_deserialfn(PG_FUNCTION_ARGS)
{
    bytea *data = PG_GETARG_BYTEA_PP(0);

    Size bytes = VARSIZE_ANY_EXHDR(data);
    ReferenceState header;
    ReferenceState *s;
    Size size;
    Size i;

    if (bytes < offsetof(ReferenceState, votes))
        ereport(ERROR, (errmsg("Invalid serialized state")));

    memcpy(&header, VARDATA_ANY(data),
           offsetof(ReferenceState, votes));

    if (header.chrom < 1 ||
        header.start < 1 ||
        header.end < header.start ||
        (int64)header.end - header.start + 1 != header.length)
        ereport(ERROR, (errmsg("Invalid reference region")));

    size = reference_state_size(header.length);

    if (bytes != size)
        ereport(ERROR, (errmsg("Invalid serialized length")));

    s = palloc(size);
    memcpy(s, VARDATA_ANY(data), size);

    for (i = 0; i < (Size)s->length * 4; i++)
    {
        if (s->votes[i] < 0)
            ereport(ERROR, (errmsg("Invalid vote count")));
    }

    PG_RETURN_POINTER(s);
}

typedef struct
{
    int64 difference;
    int64 known;
} DistanceState;

PG_FUNCTION_INFO_V1(genetic_distance_transfn);

Datum genetic_distance_transfn(PG_FUNCTION_ARGS)
{
    MemoryContext context;
    DistanceState *s;
    GenotypeValue *a, *b;
    int i = 0, j = 0;
    int64 left_a, left_b;

    if (!AggCheckCallContext(fcinfo, &context))
        ereport(ERROR, (errmsg("Not an aggregate")));

    s = PG_ARGISNULL(0) ? NULL : (DistanceState *)PG_GETARG_POINTER(0);

    if (PG_ARGISNULL(1) || PG_ARGISNULL(2))
    {
        if (s == NULL)
            PG_RETURN_NULL();
        PG_RETURN_POINTER(s);
    }

    a = (GenotypeValue *)PG_GETARG_VARLENA_P(1);
    b = (GenotypeValue *)PG_GETARG_VARLENA_P(2);

    if (a->chrom != b->chrom ||
        a->start != b->start ||
        a->end != b->end)
        ereport(ERROR, (errmsg("Genotype regions must match")));

    if (a->n_runs <= 0 || b->n_runs <= 0)
        ereport(ERROR, (errmsg("Invalid genotype runs")));

    if (s == NULL)
        s = MemoryContextAllocZero(context,
                                   sizeof(DistanceState));

    left_a = a->runs[0].count;
    left_b = b->runs[0].count;

    while (i < a->n_runs && j < b->n_runs)
    {
        int64 take = Min(left_a, left_b);
        char x = a->runs[i].value;
        char y = b->runs[j].value;

        if (take <= 0)
            ereport(ERROR, (errmsg("Invalid run length")));

        /* Ignore unknown positions */
        if (x != '?' && y != '?')
        {
            int diff = abs(x - y);

            if (s->known > INT64_MAX - take ||
                s->difference > INT64_MAX - (int64)diff * take)
                ereport(ERROR, (errmsg("Distance count overflow")));

            s->known += take;
            s->difference += (int64)diff * take;
        }

        left_a -= take;
        left_b -= take;

        if (left_a == 0)
        {
            i++;
            if (i < a->n_runs)
                left_a = a->runs[i].count;
        }

        if (left_b == 0)
        {
            j++;
            if (j < b->n_runs)
                left_b = b->runs[j].count;
        }
    }

    if (i != a->n_runs || j != b->n_runs)
        ereport(ERROR, (errmsg("Invalid genotype runs")));

    PG_RETURN_POINTER(s);
}

PG_FUNCTION_INFO_V1(genetic_distance_combinefn);

Datum genetic_distance_combinefn(PG_FUNCTION_ARGS)
{
    MemoryContext context;
    DistanceState *a, *b;

    if (!AggCheckCallContext(fcinfo, &context))
        ereport(ERROR, (errmsg("Not an aggregate")));

    a = PG_ARGISNULL(0) ? NULL : (DistanceState *)PG_GETARG_POINTER(0);

    b = PG_ARGISNULL(1) ? NULL : (DistanceState *)PG_GETARG_POINTER(1);

    if (b == NULL)
    {
        if (a == NULL)
            PG_RETURN_NULL();
        PG_RETURN_POINTER(a);
    }

    if (a == NULL)
    {
        a = MemoryContextAlloc(context, sizeof(DistanceState));
        a->difference = b->difference;
        a->known = b->known;
        PG_RETURN_POINTER(a);
    }

    if (b->difference > INT64_MAX - a->difference ||
        b->known > INT64_MAX - a->known)
        ereport(ERROR, (errmsg("Distance count overflow")));

    a->difference += b->difference;
    a->known += b->known;

    PG_RETURN_POINTER(a);
}

PG_FUNCTION_INFO_V1(genetic_distance_finalfn);

Datum genetic_distance_finalfn(PG_FUNCTION_ARGS)
{
    DistanceState *s;

    if (PG_ARGISNULL(0))
        PG_RETURN_NULL();

    s = (DistanceState *)PG_GETARG_POINTER(0);

    if (s->known == 0)
        PG_RETURN_NULL();

    PG_RETURN_FLOAT8(
        (double)s->difference / (2.0 * s->known));
}

PG_FUNCTION_INFO_V1(genetic_distance_serialfn);

Datum genetic_distance_serialfn(PG_FUNCTION_ARGS)
{
    DistanceState *s =
        (DistanceState *)PG_GETARG_POINTER(0);

    Size size = sizeof(DistanceState);
    bytea *out = palloc(VARHDRSZ + size);

    SET_VARSIZE(out, VARHDRSZ + size);

    memcpy(VARDATA(out), s, size);

    PG_RETURN_BYTEA_P(out);
}

PG_FUNCTION_INFO_V1(genetic_distance_deserialfn);

Datum genetic_distance_deserialfn(PG_FUNCTION_ARGS)
{
    MemoryContext context;
    bytea *data;
    DistanceState *s;

    if (!AggCheckCallContext(fcinfo, &context))
        ereport(ERROR, (errmsg("Not an aggregate")));

    data = PG_GETARG_BYTEA_PP(0);

    if (VARSIZE_ANY_EXHDR(data) != sizeof(DistanceState))
        ereport(ERROR, (errmsg("Invalid distance state")));

    s = MemoryContextAlloc(context, sizeof(DistanceState));

    memcpy(s, VARDATA_ANY(data), sizeof(DistanceState));

    if (s->difference < 0 || s->known < 0)
        ereport(ERROR, (errmsg("Invalid distance counters")));

    PG_RETURN_POINTER(s);
}
static Datum *
genotype_gin_keys(GenotypeValue *g, int32 *nkeys)
{
    Size count = 0;
    int i, k = 0;
    int64 first;
    Datum *keys;

    for (i = 0; i < g->n_runs; i++)
    {
        char value = g->runs[i].value;
        int32 n = g->runs[i].count;

        if (n <= 0 || (value != '0' && value != '1' &&
                       value != '2' && value != '?'))
            ereport(ERROR, (errmsg("Invalid genotype run")));

        if (value == '1' || value == '2')
        {
            if ((Size)n > MaxAllocSize / sizeof(Datum) - count)
                ereport(ERROR, (errmsg("Too many GIN keys")));
            count += n;
        }
    }

    *nkeys = (int32)count;
    if (count == 0)
        return NULL;

    keys = palloc(count * sizeof(Datum));
    first = g->start;

    for (i = 0; i < g->n_runs; i++)
    {
        char value = g->runs[i].value;
        int32 n = g->runs[i].count;
        int32 j;

        if (value == '1' || value == '2')
        {
            for (j = 0; j < n; j++)
            {
                int64 pos = first + j;
                keys[k++] = Int64GetDatum(pos * 4 + (value - '0'));
            }
        }
        first += n;
    }

    return keys;
}

/* GIN: extract keys from a stored genotype. */
PG_FUNCTION_INFO_V1(genotype_gin_extract_value);
Datum genotype_gin_extract_value(PG_FUNCTION_ARGS)
{
    GenotypeValue *g = (GenotypeValue *)PG_GETARG_VARLENA_P(0);
    int32 *nkeys = (int32 *)PG_GETARG_POINTER(1);
    PG_RETURN_POINTER(genotype_gin_keys(g, nkeys));
}

/* GIN: extract required keys from the right-hand pattern. */
PG_FUNCTION_INFO_V1(genotype_gin_extract_query);
Datum genotype_gin_extract_query(PG_FUNCTION_ARGS)
{
    GenotypeValue *pattern = (GenotypeValue *)PG_GETARG_VARLENA_P(0);
    int32 *nkeys = (int32 *)PG_GETARG_POINTER(1);
    int32 *search_mode = (int32 *)PG_GETARG_POINTER(6);
    Datum *keys;

    if (PG_GETARG_INT16(2) != 1)
        ereport(ERROR, (errmsg("Unknown GIN strategy")));

    keys = genotype_gin_keys(pattern, nkeys);

    /* No 1/2 keys? A pattern with only 0 and ? can match a genotype
     * containing no indexed keys at all. Scan all index entries and recheck.
     */
    if (*nkeys == 0)
        *search_mode = GIN_SEARCH_MODE_ALL;

    PG_RETURN_POINTER(keys);
}

/* GIN: AND the indexed 1/2 keys, then recheck ALL pattern conditions.
 * We must recheck the chromosome, zeros, ?, and entire region.
 */
PG_FUNCTION_INFO_V1(genotype_gin_consistent);
Datum genotype_gin_consistent(PG_FUNCTION_ARGS)
{
    bool *check = (bool *)PG_GETARG_POINTER(0);
    int32 nkeys = PG_GETARG_INT32(3);
    bool *recheck = (bool *)PG_GETARG_POINTER(5);
    int i;

    *recheck = true;

    for (i = 0; i < nkeys; i++)
    {
        if (!check[i])
            PG_RETURN_BOOL(false);
    }
    PG_RETURN_BOOL(true);
}

/* BONUS: B-tree indexing for genomic_region */

static int32
region_compare(GenomicRegion *a, GenomicRegion *b)
{
    if (a->chrom < b->chrom)
        return -1;

    if (a->chrom > b->chrom)
        return 1;

    if (a->start < b->start)
        return -1;

    if (a->start > b->start)
        return 1;

    if (a->end < b->end)
        return -1;

    if (a->end > b->end)
        return 1;

    return 0;
}

PG_FUNCTION_INFO_V1(genomic_region_cmp);

Datum genomic_region_cmp(PG_FUNCTION_ARGS)
{
    GenomicRegion *a =
        (GenomicRegion *)PG_GETARG_POINTER(0);

    GenomicRegion *b =
        (GenomicRegion *)PG_GETARG_POINTER(1);

    PG_RETURN_INT32(region_compare(a, b));
}

PG_FUNCTION_INFO_V1(genomic_region_lt);

Datum genomic_region_lt(PG_FUNCTION_ARGS)
{
    GenomicRegion *a =
        (GenomicRegion *)PG_GETARG_POINTER(0);

    GenomicRegion *b =
        (GenomicRegion *)PG_GETARG_POINTER(1);

    PG_RETURN_BOOL(region_compare(a, b) < 0);
}

PG_FUNCTION_INFO_V1(genomic_region_le);

Datum genomic_region_le(PG_FUNCTION_ARGS)
{
    GenomicRegion *a =
        (GenomicRegion *)PG_GETARG_POINTER(0);

    GenomicRegion *b =
        (GenomicRegion *)PG_GETARG_POINTER(1);

    PG_RETURN_BOOL(region_compare(a, b) <= 0);
}

PG_FUNCTION_INFO_V1(genomic_region_gt);

Datum genomic_region_gt(PG_FUNCTION_ARGS)
{
    GenomicRegion *a =
        (GenomicRegion *)PG_GETARG_POINTER(0);

    GenomicRegion *b =
        (GenomicRegion *)PG_GETARG_POINTER(1);

    PG_RETURN_BOOL(region_compare(a, b) > 0);
}

PG_FUNCTION_INFO_V1(genomic_region_ge);

Datum genomic_region_ge(PG_FUNCTION_ARGS)
{
    GenomicRegion *a =
        (GenomicRegion *)PG_GETARG_POINTER(0);

    GenomicRegion *b =
        (GenomicRegion *)PG_GETARG_POINTER(1);

    PG_RETURN_BOOL(region_compare(a, b) >= 0);
}
