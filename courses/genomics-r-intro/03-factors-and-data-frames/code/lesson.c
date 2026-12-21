/*
 * Factors and data frames: the course's table of variant calls, read, summed up, cut into
 * pieces and sorted, and the spreadsheet that describes the samples.
 * Three E. coli samples from a long-term evolution experiment, each called against the
 * ancestor's genome. One row per variant of a sample.
 *
 * sample.h and json.h are small helpers of ours: see Setup.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "sample.h"

static const Json *variants;

/* The name of a table's column number i, counted from 0. */
static const char *column_name(const Json *table, size_t i) {
    return jstr(jat(jget(jget(table, "$table"), "columns"), i));
}

static size_t column_count(const Json *table) { return jlen(jget(jget(table, "$table"), "columns")); }

/* Prints a value as BioLang does: text as it is, a whole number without ".0", a missing value as NA. */
static void print_value(const Json *value) {
    if (jnil(value)) printf("NA");
    else if (value->type == J_STRING) printf("%s", value->string);
    else if (value->type == J_NUMBER && value->is_integer) printf("%lld", value->integer);
    else printf("%g", jnum(value));
}

static int by_value(const void *a, const void *b) {
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

static double median(double *xs, size_t n) {
    qsort(xs, n, sizeof *xs, by_value);
    return n % 2 ? xs[n / 2] : (xs[n / 2 - 1] + xs[n / 2]) / 2;
}

/* Rows by DP, rising; rows with the same DP keep their order. */
static int by_depth(const void *a, const void *b) {
    size_t i = *(const size_t *)a, j = *(const size_t *)b;
    double x = jnum(jcell(variants, i, "DP")), y = jnum(jcell(variants, j, "DP"));
    return x != y ? (x > y) - (x < y) : (i > j) - (i < j);
}

/* Rows by DP, falling; rows with the same DP keep their order. */
static int by_depth_down(const void *a, const void *b) {
    size_t i = *(const size_t *)a, j = *(const size_t *)b;
    double x = jnum(jcell(variants, i, "DP")), y = jnum(jcell(variants, j, "DP"));
    return x != y ? (x < y) - (x > y) : (i > j) - (i < j);
}

int main(void) {
    uint64_t bl = open_session();

    /* Read the table of variant calls. */
    Json *table = call(bl, "read_csv", "[\"data/combined_tidy_vcf.csv\"]");
    variants = table;
    size_t n = jlen(variants), ncol = column_count(variants);
    printf("dim %zu %zu\n", n, ncol);
    /* R's summary() gives each column's smallest, middle, mean and largest value. */
    double *s = malloc(n * sizeof *s);
    const char *summed[3] = {"POS", "QUAL", "DP"};
    for (int k = 0; k < 3; k++) {
        double sum = 0;
        for (size_t i = 0; i < n; i++) sum += s[i] = jnum(jcell(variants, i, summed[k]));
        double mean = sum / n, middle = median(s, n);
        printf("%s min %.3f median %.3f mean %.3f max %.3f\n", summed[k], s[0], middle, mean, s[n - 1]);
    }
    free(s);

    /* Keep four columns. */
    /* R's variants[, c(1:3, 6)] keeps the 1st to 3rd and the 6th column. */
    const size_t kept[4] = {0, 1, 2, 5};
    printf("subset");
    for (int k = 0; k < 4; k++) printf(" %s", column_name(variants, kept[k]));
    printf("\n");
    const char **alt_alleles = malloc(n * sizeof *alt_alleles);
    for (size_t i = 0; i < n; i++) alt_alleles[i] = jstr(jcell(variants, i, column_name(variants, kept[3])));
    printf("first ALT");
    for (size_t i = 0; i < 6; i++) printf(" %s", alt_alleles[i]);
    printf("\n");

    /* Count the bases the SNPs change to. */
    /* R makes the one-letter ALTs a factor: its levels are the bases, in alphabetical order. */
    const char *bases[4] = {"A", "T", "G", "C"};
    const char **snps = malloc(n * sizeof *snps);
    size_t n_snps = 0;
    for (int b = 0; b < 4; b++)
        for (size_t i = 0; i < n; i++)
            if (alt_alleles[i] && strcmp(alt_alleles[i], bases[b]) == 0) snps[n_snps++] = bases[b];
    const char *levels[4];
    size_t n_levels = 0;
    for (size_t i = 0; i < n_snps; i++) {
        size_t l = 0;
        while (l < n_levels && strcmp(levels[l], snps[i]) != 0) l++;
        if (l == n_levels) levels[n_levels++] = snps[i];
    }
    sort_strings(levels, n_levels);
    int counts[4] = {0};
    for (size_t i = 0; i < n_snps; i++)
        for (size_t l = 0; l < n_levels; l++)
            if (strcmp(levels[l], snps[i]) == 0) counts[l]++;
    printf("levels");
    for (size_t l = 0; l < n_levels; l++) printf(" %s", levels[l]);
    printf(" counts");
    for (size_t l = 0; l < n_levels; l++) printf(" %d", counts[l]);
    printf("\n");
    /* plot() of a factor draws one bar for each level. */
    Text alts = {0};
    text_printf(&alts, "{\"$table\": {\"columns\": [\"ALT\"], \"rows\": [");
    for (size_t i = 0; i < n_snps; i++) text_printf(&alts, "%s[\"%s\"]", i ? ", " : "", snps[i]);
    text_printf(&alts, "]}}");
    /* Levels in the order of their counts, from the rarest base to the commonest. */
    const char *ordered[4];
    int used[4] = {0};
    for (size_t k = 0; k < n_levels; k++) {
        size_t best = n_levels;
        for (size_t l = 0; l < n_levels; l++)
            if (!used[l] && (best == n_levels || counts[l] < counts[best])) best = l;
        used[best] = 1;
        ordered[k] = levels[best];
    }
    const char *const *orders[2] = {(const char *const *)levels, (const char *const *)ordered};
    for (int k = 0; k < 2; k++) {
        Text args = {0};
        text_printf(&args, "[%s, {\"x\": \"ALT\", \"x_levels\": ", alts.data);
        text_strings(&args, orders[k], n_levels);
        text_printf(&args, ", \"theme\": \"base\", \"width\": 504, \"height\": 504, \"xlabel\": \"\", \"ylabel\": \"\","
                           " \"legend\": false, \"layers\": [{\"geom\": \"bar\"}]}]");
        Json *svg = call(bl, "layered_plot", args.data);
        json_free(call_on(bl, "save_svg", svg, k ? ", \"snps_ordered.svg\"" : ", \"snps.svg\""));
        json_free(svg);
        text_clear(&args);
    }
    text_clear(&alts);
    printf("ordered levels");
    for (size_t l = 0; l < n_levels; l++) printf(" %s", ordered[l]);
    printf("\n");

    /* Pick values by row and column. */
    /* R counts rows and columns from 1, C from 0: R's variants[2, 4] is row 1, column 3. */
    printf("[1, 1] ");
    print_value(jcell(variants, 0, column_name(variants, 0)));
    printf("\n[2, 4] ");
    print_value(jcell(variants, 1, column_name(variants, 3)));
    printf("\n[801, 29] ");
    print_value(jcell(variants, 800, column_name(variants, 28)));
    printf("\nfirst four sample_id");
    for (size_t i = 0; i < 4; i++) printf(" %s", jstr(jcell(variants, i, "sample_id")));
    printf("\nfirst ten REF>ALT");
    for (size_t i = 0; i < 10; i++) printf(" %s>%s", jstr(jcell(variants, i, "REF")), jstr(jcell(variants, i, "ALT")));
    printf("\n");
    size_t ref_a = 0;
    long long first_positions[6];
    for (size_t i = 0; i < n; i++)
        if (strcmp(jstr(jcell(variants, i, "REF")), "A") == 0) {
            if (ref_a < 6) first_positions[ref_a] = jint(jcell(variants, i, "POS"));
            ref_a++;
        }
    printf("REF A rows %zu, first positions", ref_a);
    for (size_t i = 0; i < 6; i++) printf(" %lld", first_positions[i]);
    printf("\n");
    size_t *SRR2584863_variants = malloc(n * sizeof *SRR2584863_variants), n_sample = 0;
    for (size_t i = 0; i < n; i++)
        if (strcmp(jstr(jcell(variants, i, "sample_id")), "SRR2584863") == 0) SRR2584863_variants[n_sample++] = i;
    printf("SRR2584863 dim %zu %zu\n", n_sample, ncol);

    /* Change a value's type. */
    /* A list of text stays text until it is turned into numbers; "X" is not a number. */
    const char *snp_chromosomes_2[4] = {"3", "11", "X", "6"};
    printf("as numbers");
    for (int k = 0; k < 4; k++) {
        char *end;
        double x = strtod(snp_chromosomes_2[k], &end);
        if (*end == '\0') printf(" %lld", (long long)x);
        else printf(" NA");
    }
    printf("\n");
    const char *positions_text[4] = {"8762685", "66560624", "67545785", "154039662"};
    long long snp_positions_2[4];
    printf("positions as numbers");
    for (int k = 0; k < 4; k++) printf(" %lld", snp_positions_2[k] = strtoll(positions_text[k], NULL, 10));
    printf("\n");
    /* R's as.numeric() of a factor gives each value's level number, counted from 1. */
    printf("level numbers");
    for (size_t i = 0; i < 6; i++) {
        size_t l = 0;
        while (strcmp(levels[l], snps[i]) != 0) l++;
        printf(" %zu", l + 1);
    }
    printf("\n");

    /* Sort the rows. */
    size_t *order = malloc(n * sizeof *order);
    for (size_t i = 0; i < n; i++) order[i] = i;
    qsort(order, n, sizeof *order, by_depth_down);
    printf("max DP %lld\n", jint(jcell(variants, order[0], "DP")));
    for (size_t i = 0; i < n; i++) order[i] = i;
    qsort(order, n, sizeof *order, by_depth);
    printf("lowest DP");
    for (size_t i = 0; i < 6; i++) printf(" %lld", jint(jcell(variants, order[i], "DP")));
    for (size_t i = 0; i < n; i++) order[i] = i;
    qsort(order, n, sizeof *order, by_depth_down);
    printf("\nhighest DP");
    for (size_t i = 0; i < 6; i++) printf(" %lld", jint(jcell(variants, order[i], "DP")));
    printf("\n");
    free(order);

    /* Rename a column and save. */
    printf("first columns");
    for (size_t i = 0; i < 3; i++) {
        const char *name = column_name(variants, i);
        printf(" %s", strcmp(name, "sample_id") == 0 ? "strain" : name);
    }
    printf("\n");
    FILE *out = fopen("SRR2584863_variants.csv", "w");
    fprintf(out, "POS,sample_id,REF,ALT,DP\n");
    for (size_t k = 0; k < n_sample; k++) {
        size_t i = SRR2584863_variants[k];
        fprintf(out, "%lld,%s,%s,%s,%lld\n", jint(jcell(variants, i, "POS")), jstr(jcell(variants, i, "sample_id")),
                jstr(jcell(variants, i, "REF")), jstr(jcell(variants, i, "ALT")), jint(jcell(variants, i, "DP")));
    }
    fclose(out);

    /* Read the samples' spreadsheet. */
    /* BioLang reads the workbook, so C needs no Excel reader of its own. */
    Json *Ecoli_metadata = call(bl, "read_excel", "[\"data/Ecoli_metadata.xlsx\"]");
    size_t m = jlen(Ecoli_metadata);
    printf("metadata dim %zu %zu\n", m, column_count(Ecoli_metadata));
    const char **cit = malloc(m * sizeof *cit);
    size_t n_cit = 0;
    for (size_t i = 0; i < m; i++) {
        const char *c = jstr(jcell(Ecoli_metadata, i, "cit"));
        size_t k = 0;
        while (k < n_cit && strcmp(cit[k], c) != 0) k++;
        if (k == n_cit) cit[n_cit++] = c;
    }
    sort_strings(cit, n_cit);
    printf("cit levels");
    for (size_t k = 0; k < n_cit; k++) printf(" %s", cit[k]);
    printf(" counts");
    for (size_t k = 0; k < n_cit; k++) {
        int count = 0;
        for (size_t i = 0; i < m; i++) count += strcmp(jstr(jcell(Ecoli_metadata, i, "cit")), cit[k]) == 0;
        printf(" %d", count);
    }
    printf("\n[7, 7] ");
    print_value(jcell(Ecoli_metadata, 6, column_name(Ecoli_metadata, 6)));
    double *genome_size = malloc(m * sizeof *genome_size);
    for (size_t i = 0; i < m; i++) genome_size[i] = jnum(jcell(Ecoli_metadata, i, "genome_size"));
    printf("\nmedian genome_size %g\n", median(genome_size, m));
    free(genome_size);
    out = fopen("exercise_solution.csv", "w");
    fprintf(out, "sample_id,generation,cit,genome_size_bp\n");
    for (size_t i = 0; i < m; i++)
        fprintf(out, "%s,%lld,%s,%lld\n", jstr(jcell(Ecoli_metadata, i, "sample")), jint(jcell(Ecoli_metadata, i, "generation")),
                jstr(jcell(Ecoli_metadata, i, "cit")), llround(jnum(jcell(Ecoli_metadata, i, "genome_size")) * 1000000));
    fclose(out);
    printf("saved SRR2584863_variants.csv exercise_solution.csv snps.svg snps_ordered.svg\n");

    free(cit);
    free(SRR2584863_variants);
    free(snps);
    free(alt_alleles);
    json_free(Ecoli_metadata);
    json_free(table);
    return 0;
}
