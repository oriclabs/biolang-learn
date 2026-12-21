/*
 * Data wrangling: the course's table of variant calls, cut down to the columns and rows a
 * question needs, given new columns, counted and summed up by sample, and reshaped.
 * Three E. coli samples from a long-term evolution experiment, each called against the
 * ancestor's genome. One row per variant of a sample.
 *
 * sample.h and json.h are small helpers of ours: see Setup.
 */
#include <ctype.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "sample.h"

#define MAX_GROUPS 16

static const Json *variants;

static const char *text_of(size_t row, const char *column) { return jstr(jcell(variants, row, column)); }
static double number_of(size_t row, const char *column) { return jnum(jcell(variants, row, column)); }
static int is(size_t row, const char *column, const char *value) { return strcmp(text_of(row, column), value) == 0; }

static int by_value(const void *a, const void *b) {
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

/* The distinct values of a text column, sorted; how many, at most MAX_GROUPS. */
static size_t distinct(const char *column, const char **found) {
    size_t n = 0;
    for (size_t i = 0; i < jlen(variants); i++) {
        const char *value = text_of(i, column);
        size_t k = 0;
        while (k < n && strcmp(found[k], value) != 0) k++;
        if (k == n && n < MAX_GROUPS) found[n++] = value;
    }
    sort_strings(found, n);
    return n;
}

/* Whether a column name holds `letter`, in either case. */
static int holds(const char *name, char letter) {
    for (; *name; name++)
        if (tolower((unsigned char)*name) == letter) return 1;
    return 0;
}

int main(void) {
    uint64_t bl = open_session();

    /* Read the table. */
    /* BioLang reads the CSV file; C does the wrangling. */
    Json *table = call(bl, "read_csv", "[\"data/combined_tidy_vcf.csv\"]");
    variants = table;
    const Json *columns = jget(jget(table, "$table"), "columns");
    size_t n = jlen(variants), ncol = jlen(columns);
    printf("rows %zu columns %zu\n", n, ncol);
    printf("columns");
    for (size_t c = 0; c < ncol; c++) printf(" %s", jstr(jat(columns, c)));
    printf("\n");

    /* Pick columns. */
    printf("four columns sample_id REF ALT DP\n");
    size_t without = 0;
    for (size_t c = 0; c < ncol; c++) without += strcmp(jstr(jat(columns, c)), "CHROM") != 0;
    printf("without CHROM %zu\n", without);
    /* dplyr's ends_with() and contains() ignore case: so does this test. */
    printf("ending in B");
    for (size_t c = 0; c < ncol; c++) {
        const char *name = jstr(jat(columns, c));
        size_t len = strlen(name);
        if (len && toupper((unsigned char)name[len - 1]) == 'B') printf(" %s", name);
    }
    printf("\nPOS and the columns with an i POS");
    for (size_t c = 0; c < ncol; c++) {
        const char *name = jstr(jat(columns, c));
        if (holds(name, 'i') && strcmp(name, "Indiv") != 0 && strcmp(name, "FILTER") != 0) printf(" %s", name);
    }
    printf("\n");

    /* Pick rows. */
    int first = 0, t_or_g = 0, indels = 0, idv = 0, good = 0, first_good = 0, either = 0, window = 0;
    for (size_t i = 0; i < n; i++) {
        double qual = number_of(i, "QUAL"), pos = number_of(i, "POS");
        int indel = jbool(jcell(variants, i, "INDEL"));
        if (is(i, "sample_id", "SRR2584863")) {
            first++;
            first_good += qual >= 100;
            either += number_of(i, "MQ") >= 50 || qual >= 100;
        }
        t_or_g += is(i, "REF", "T") || is(i, "REF", "G");
        indels += indel;
        idv += !jnil(jcell(variants, i, "IDV"));
        good += qual >= 100;
        window += pos >= 1e6 && pos <= 2e6 && qual > 200 && !indel;
    }
    printf("SRR2584863 %d\n", first);
    printf("REF T or G %d\n", t_or_g);
    printf("indels %d\n", indels);
    printf("IDV given %d\n", idv);
    printf("QUAL >= 100 %d\n", good);
    printf("SRR2584863 with QUAL >= 100 %d\n", first_good);
    printf("SRR2584863 with MQ >= 50 or QUAL >= 100 %d\n", either);
    printf("SNPs from 1 to 2 Mb with QUAL > 200 %d\n", window);

    /* Chain the steps with pipes. */
    /* C keeps the numbers of the rows that pass, where dplyr uses %>%. */
    size_t *SRR2584863_variants = malloc(n * sizeof *SRR2584863_variants), n_sample = 0;
    for (size_t i = 0; i < n; i++)
        if (is(i, "sample_id", "SRR2584863")) SRR2584863_variants[n_sample++] = i;
    printf("SRR2584863 rows %zu columns REF ALT DP\n", n_sample);
    /* dplyr's slice(1:6) is rows 0 to 5 here; slice(10:25) is rows 9 to 24. */
    printf("first six DP");
    for (size_t k = 0; k < 6; k++) printf(" %lld", jint(jcell(variants, SRR2584863_variants[k], "DP")));
    printf("\nrows 10 to 25 DP");
    for (size_t k = 9; k < 25; k++) printf(" %lld", jint(jcell(variants, SRR2584863_variants[k], "DP")));
    printf("\ndeep rows 5 to 11 positions");
    size_t deep = 0;
    for (size_t i = 0; i < n; i++)
        if (is(i, "sample_id", "SRR2584863") && number_of(i, "DP") >= 10) {
            if (deep >= 4 && deep < 11) printf(" %lld", jint(jcell(variants, i, "POS")));
            deep++;
        }
    printf("\n");

    /* Add a column. */
    /* QUAL is PHRED-scaled: the chance that the site does not vary is 10^(-QUAL/10). */
    size_t least = 0;
    double lowest = INFINITY;
    for (size_t i = 0; i < n; i++) {
        double p = 1 - pow(10, 0 - number_of(i, "QUAL") / 10);
        if (p < lowest) least = i, lowest = p;
    }
    printf("columns sample_id POS QUAL POLPROB; least sure QUAL %g POLPROB %.4f\n", number_of(least, "QUAL"), lowest);

    /* Count and sum up groups. */
    const char *ids[MAX_GROUPS];
    size_t samples = distinct("sample_id", ids);
    printf("per sample");
    for (size_t s = 0; s < samples; s++) {
        int count = 0;
        for (size_t i = 0; i < n; i++) count += is(i, "sample_id", ids[s]);
        printf("%s %s %d", s ? "," : "", ids[s], count);
    }
    printf("\nINDEL false %d, true %d\n", (int)n - indels, indels);
    double *depth = malloc(n * sizeof *depth);
    FILE *out = fopen("depth.csv", "w");
    fprintf(out, "sample_id,mean_DP,median_DP,min_DP,max_DP\n");
    for (size_t s = 0; s < samples; s++) {
        size_t m = 0;
        double sum = 0;
        for (size_t i = 0; i < n; i++)
            if (is(i, "sample_id", ids[s])) sum += depth[m++] = number_of(i, "DP");
        qsort(depth, m, sizeof *depth, by_value);
        double mean = sum / m, median = m % 2 ? depth[m / 2] : (depth[m / 2 - 1] + depth[m / 2]) / 2;
        printf("%s mean %.2f median %.1f min %g max %g\n", ids[s], mean, median, depth[0], depth[m - 1]);
        fprintf(out, "%s,%.17g,%.17g,%g,%g\n", ids[s], mean, median, depth[0], depth[m - 1]);
    }
    fclose(out);
    free(depth);

    /* Reshape the table between long and wide. */
    /* A group for each sample and chromosome: the key joins the two, and each group's rows give them back. */
    const char *chroms[MAX_GROUPS];
    size_t n_chroms = distinct("CHROM", chroms);
    const char *wide[3] = {"SRR2584863", "SRR2584866", "SRR2589044"};
    double cells[MAX_GROUPS][3];
    int given[MAX_GROUPS][3];
    for (size_t c = 0; c < n_chroms; c++)
        for (int w = 0; w < 3; w++) {
            double sum = 0;
            size_t m = 0;
            for (size_t i = 0; i < n; i++)
                if (is(i, "CHROM", chroms[c]) && is(i, "sample_id", wide[w])) sum += number_of(i, "DP"), m++;
            given[c][w] = m > 0;
            cells[c][w] = m ? sum / m : 0;
        }
    printf("wide CHROM %s %s %s\n", wide[0], wide[1], wide[2]);
    out = fopen("variants_wide.csv", "w");
    fprintf(out, "CHROM,%s,%s,%s\n", wide[0], wide[1], wide[2]);
    for (size_t c = 0; c < n_chroms; c++) {
        fprintf(out, "%s", chroms[c]);
        for (int w = 0; w < 3; w++) {
            if (given[c][w]) fprintf(out, ",%.17g", cells[c][w]);
            else fprintf(out, ",");
        }
        fprintf(out, "\n");
    }
    fclose(out);
    printf("long again %zu rows:", n_chroms * 3);
    for (size_t c = 0; c < n_chroms; c++)
        for (int w = 0; w < 3; w++) printf("%s %s %.2f", c || w ? "," : "", wide[w], cells[c][w]);
    printf("\nsaved depth.csv variants_wide.csv\n");

    free(SRR2584863_variants);
    json_free(table);
    return 0;
}
