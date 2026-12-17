/*
 * Manipulating and analysing data: the RNA-seq table of mouse genes, cut down to the columns
 * and rows wanted, summarised by group, pivoted wide and long, and joined to gene descriptions,
 * as the course's dplyr and tidyr episode does it.
 * Expression of 1,474 genes in 22 samples of mouse cerebellum and spinal cord, after
 * influenza infection (Blackmore and others, 2017). One row per gene and sample.
 *
 * sample.h and json.h are small helpers of ours: see Setup.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "sample.h"

/* The columns of the RNA-seq table this program uses, one array per column. */
static size_t n;
static const char **gene, **sample_id, **sex, **infection, **chromosome, **phenotype, **biotype, **human;
static long long *expression, *time_day, *mouse;

static int same(const char *a, const char *b) { return a && b && strcmp(a, b) == 0; }

/* A text column of a table, as an array; a missing value is NULL. */
static const char **text_column(const Json *t, const char *name) {
    const char **values = malloc(jlen(t) * sizeof *values);
    for (size_t i = 0; i < jlen(t); i++) values[i] = jnil(jcell(t, i, name)) ? NULL : jstr(jcell(t, i, name));
    return values;
}

static long long *int_column(const Json *t, const char *name) {
    long long *values = malloc(jlen(t) * sizeof *values);
    for (size_t i = 0; i < jlen(t); i++) values[i] = jint(jcell(t, i, name));
    return values;
}

static const Json *columns_of(const Json *t) { return jget(jget(t, "$table"), "columns"); }

/* Writes a CSV cell: text in quotes when it holds a comma or a quote; a missing value empty. */
static void put_text(FILE *out, const char *s) {
    if (!s) return;
    if (!strpbrk(s, ",\"\n")) { fputs(s, out); return; }
    fputc('"', out);
    for (; *s; s++) {
        if (*s == '"') fputc('"', out);
        fputc(*s, out);
    }
    fputc('"', out);
}

/* Grouping: each row gets a key; the rows are sorted by key as text, byte by byte, as dplyr's
 * group_by() does, rows with the same key keeping their order. A group is a run of one key. */
static char **keys;
static int by_key(const void *a, const void *b) {
    size_t i = *(const size_t *)a, j = *(const size_t *)b;
    int c = strcmp(keys[i], keys[j]);
    return c ? c : (i > j) - (i < j);
}

typedef struct {
    size_t *rows;   /* the rows, group after group */
    size_t *starts; /* where each group starts in rows; starts[count] is the end */
    size_t count;
} Groups;

/* Groups the rows that pass `keep` (all when NULL) by a key that `key` writes. */
static Groups group(int (*keep)(size_t), void (*key)(size_t, char *, size_t)) {
    Groups g = {malloc(n * sizeof(size_t)), malloc((n + 1) * sizeof(size_t)), 0};
    keys = malloc(n * sizeof *keys);
    size_t m = 0;
    for (size_t i = 0; i < n; i++) {
        keys[i] = NULL;
        if (keep && !keep(i)) continue;
        char buffer[256];
        key(i, buffer, sizeof buffer);
        keys[i] = malloc(strlen(buffer) + 1);
        strcpy(keys[i], buffer);
        g.rows[m++] = i;
    }
    qsort(g.rows, m, sizeof *g.rows, by_key);
    for (size_t k = 0; k < m; k++)
        if (k == 0 || strcmp(keys[g.rows[k]], keys[g.rows[k - 1]]) != 0) g.starts[g.count++] = k;
    g.starts[g.count] = m;
    return g;
}

static const char *group_key(const Groups *g, size_t k) { return keys[g->rows[g->starts[k]]]; }
static size_t group_size(const Groups *g, size_t k) { return g->starts[k + 1] - g->starts[k]; }
static size_t first_row(const Groups *g, size_t k) { return g->rows[g->starts[k]]; }

static void free_groups(Groups *g) {
    for (size_t i = 0; i < n; i++) free(keys[i]);
    free(keys);
    free(g->rows);
    free(g->starts);
}

/* The mean of a group's expression, or of its log. */
static double group_mean(const Groups *g, size_t k, int logged) {
    double total = 0;
    for (size_t r = g->starts[k]; r < g->starts[k + 1]; r++)
        total += logged ? log((double)expression[g->rows[r]]) : (double)expression[g->rows[r]];
    return total / group_size(g, k);
}

static int by_value(const void *a, const void *b) {
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

static double group_median(const Groups *g, size_t k) {
    size_t m = group_size(g, k);
    double *v = malloc(m * sizeof *v);
    for (size_t r = 0; r < m; r++) v[r] = (double)expression[g->rows[g->starts[k] + r]];
    qsort(v, m, sizeof *v, by_value);
    double middle = m % 2 ? v[m / 2] : (v[m / 2 - 1] + v[m / 2]) / 2;
    free(v);
    return middle;
}

/* Sorting group numbers by a count, largest first; ties keep their order. */
static const long long *ranked;
static int largest_first(const void *a, const void *b) {
    size_t i = *(const size_t *)a, j = *(const size_t *)b;
    if (ranked[i] != ranked[j]) return ranked[i] > ranked[j] ? -1 : 1;
    return (i > j) - (i < j);
}

static size_t *rank_largest_first(const long long *values, size_t count) {
    size_t *order = malloc(count * sizeof *order);
    for (size_t k = 0; k < count; k++) order[k] = k;
    ranked = values;
    qsort(order, count, sizeof *order, largest_first);
    return order;
}

/* The keys and tests of the groups and filters below. */
static void key_gene(size_t i, char *b, size_t s) { snprintf(b, s, "%s", gene[i]); }
static void key_sample(size_t i, char *b, size_t s) { snprintf(b, s, "%s", sample_id[i]); }
static void key_three(size_t i, char *b, size_t s) { snprintf(b, s, "%s %s %lld", gene[i], infection[i], time_day[i]); }
static void key_time(size_t i, char *b, size_t s) { snprintf(b, s, "%lld", time_day[i]); }
static void key_infection(size_t i, char *b, size_t s) { snprintf(b, s, "%s", infection[i]); }
static void key_infection_time(size_t i, char *b, size_t s) { snprintf(b, s, "%s %lld", infection[i], time_day[i]); }
static void key_biotype(size_t i, char *b, size_t s) { snprintf(b, s, "%s", biotype[i]); }
static void key_gene_time(size_t i, char *b, size_t s) { snprintf(b, s, "%s %lld", gene[i], time_day[i]); }
static void key_sex_chromosome(size_t i, char *b, size_t s) { snprintf(b, s, "%s %s", sex[i], chromosome[i]); }
static int is_dok3(size_t i) { return same(gene[i], "Dok3"); }
static int in_first_sample(size_t i) { return same(sample_id[i], "GSM2545336"); }
static int is_methylation(size_t i) { return same(phenotype[i], "abnormal DNA methylation"); }
static int on_x_or_y(size_t i) { return same(chromosome[i], "Y") || same(chromosome[i], "X"); }

/* The different values of a text column in order of first appearance; how many. */
static size_t appearing(const char **column, const char **found, size_t most) {
    size_t count = 0;
    for (size_t i = 0; i < n; i++) {
        size_t k = 0;
        while (k < count && strcmp(found[k], column[i]) != 0) k++;
        if (k == count && count < most) found[count++] = column[i];
    }
    return count;
}

/* Where a text is in a list, or -1. */
static long find(const char **list, size_t count, const char *s) {
    for (size_t k = 0; k < count; k++)
        if (same(list[k], s)) return (long)k;
    return -1;
}

/* An outer join of the first ten rows of gene, sample and expression with an annotation table
 * on its gene column: every row of both, first the left's, then the annotation's that found
 * no partner. Writes it to `file` when that is not NULL; gives the number of rows, and the
 * genes only in the annotation (separated by spaces) in `only`. */
static size_t outer_join(const Json *annot, const char *by, const char *file, char *only, size_t only_size) {
    size_t a = jlen(annot), rows = 10, n_cols = jlen(columns_of(annot));
    FILE *out = file ? fopen(file, "w") : NULL;
    if (out) {
        fprintf(out, "gene,sample,expression");
        for (size_t c = 0; c < n_cols; c++)
            if (!same(jstr(jat(columns_of(annot), c)), by)) fprintf(out, ",%s", jstr(jat(columns_of(annot), c)));
        fprintf(out, "\n");
    }
    for (size_t i = 0; i < 10; i++) {
        size_t match = a;
        for (size_t r = 0; r < a; r++)
            if (same(jstr(jcell(annot, r, by)), gene[i])) match = r;
        if (!out) continue;
        fprintf(out, "%s,%s,%lld", gene[i], sample_id[i], expression[i]);
        for (size_t c = 0; c < n_cols; c++) {
            const char *name = jstr(jat(columns_of(annot), c));
            if (same(name, by)) continue;
            fputc(',', out);
            if (match < a) put_text(out, jstr(jcell(annot, match, name)));
        }
        fprintf(out, "\n");
    }
    if (only) only[0] = '\0';
    for (size_t r = 0; r < a; r++) {
        const char *g = jstr(jcell(annot, r, by));
        int found = 0;
        for (size_t i = 0; i < 10; i++) found |= same(gene[i], g);
        if (found) continue;
        rows++;
        if (out) {
            fprintf(out, "%s,,", g);
            for (size_t c = 0; c < n_cols; c++) {
                const char *name = jstr(jat(columns_of(annot), c));
                if (same(name, by)) continue;
                fputc(',', out);
                put_text(out, jstr(jcell(annot, r, name)));
            }
            fprintf(out, "\n");
        }
        if (only) {
            if (only[0]) strncat(only, " ", only_size - strlen(only) - 1);
            strncat(only, g, only_size - strlen(only) - 1);
        }
    }
    if (out) fclose(out);
    return rows;
}

int main(void) {
    uint64_t bl = open_session();

    /* Read the table. */
    /* BioLang reads the CSV file; C does the rest. */
    Json *rna = call(bl, "read_csv", "[\"data/rnaseq.csv\"]");
    n = jlen(rna);
    size_t n_cols = jlen(columns_of(rna));
    printf("rna %zu rows, %zu columns\n", n, n_cols);
    gene = text_column(rna, "gene");
    sample_id = text_column(rna, "sample");
    sex = text_column(rna, "sex");
    infection = text_column(rna, "infection");
    chromosome = text_column(rna, "chromosome_name");
    phenotype = text_column(rna, "phenotype_description");
    biotype = text_column(rna, "gene_biotype");
    human = text_column(rna, "hsapiens_homolog_associated_gene_name");
    expression = int_column(rna, "expression");
    time_day = int_column(rna, "time");
    mouse = int_column(rna, "mouse");

    /* Pick columns. */
    const char *four[] = {"gene", "sample", "tissue", "expression"};
    printf("gene, sample, tissue, expression: %zu columns\n", sizeof four / sizeof four[0]);
    size_t without = 0;
    for (size_t c = 0; c < n_cols; c++) {
        const char *name = jstr(jat(columns_of(rna), c));
        without += !same(name, "tissue") && !same(name, "organism");
    }
    printf("without tissue and organism: %zu columns\n", without);

    /* Pick rows. */
    size_t male = 0, male_not_infected = 0, no_human = 0;
    for (size_t i = 0; i < n; i++) {
        male += same(sex[i], "Male");
        male_not_infected += same(sex[i], "Male") && same(infection[i], "NonInfected");
        no_human += human[i] == NULL;
    }
    printf("male rows %zu\nmale and not infected %zu\n", male, male_not_infected);
    printf("no human gene named %zu, named %zu\n", no_human, n - no_human);

    /* Join steps with pipes. */
    /* C keeps the rows that pass one test after another, where R uses |> and %>%. */
    printf("rna3 %zu rows, %d columns\n", male, 4);
    const char *high_genes[16];
    size_t high = 0, n_high_genes = 0;
    for (size_t i = 0; i < n; i++)
        if (expression[i] > 50000 && same(sex[i], "Female") && time_day[i] == 0) {
            high++;
            if (find(high_genes, n_high_genes, gene[i]) < 0 && n_high_genes < 16) high_genes[n_high_genes++] = gene[i];
        }
    printf("above 50000 in females on day 0: %zu rows; genes", high);
    for (size_t k = 0; k < n_high_genes; k++) printf(" %s", high_genes[k]);
    printf("\n");

    /* Make new columns. */
    long long *time_hours = malloc(n * sizeof *time_hours), *time_mn = malloc(n * sizeof *time_mn);
    for (size_t i = 0; i < n; i++) time_hours[i] = time_day[i] * 24, time_mn[i] = time_hours[i] * 60;
    printf("first row: day %lld, %lld hours, %lld minutes\n", time_day[0], time_hours[0], time_mn[0]);
    free(time_hours);
    free(time_mn);
    size_t sex_genes = 0;
    for (size_t i = 0; i < n; i++) {
        double logged = log((double)expression[i]); /* log(0) is minus infinity */
        sex_genes += (same(chromosome[i], "X") || same(chromosome[i], "Y")) && phenotype[i] && logged > 5;
    }
    printf("X or Y, described, log expression above 5: %zu rows\n", sex_genes);

    /* Summarise groups. */
    /* A key made of several columns' values groups the rows by all of them. */
    Groups g = group(NULL, key_gene);
    printf("by gene %zu rows; first %s %.2f\n", g.count, group_key(&g, 0), group_mean(&g, 0, 0));
    free_groups(&g);
    g = group(NULL, key_sample);
    printf("by sample %zu rows; first %s %.2f\n", g.count, group_key(&g, 0), group_mean(&g, 0, 0));
    free_groups(&g);
    g = group(NULL, key_three);
    printf("by gene, infection and day %zu rows; first %s mean %.2f median %.1f\n", g.count, group_key(&g, 0),
           group_mean(&g, 0, 0), group_median(&g, 0));
    free_groups(&g);
    g = group(is_dok3, key_time);
    FILE *out = fopen("dok3.csv", "w");
    fprintf(out, "time,mean\n");
    printf("Dok3 by day");
    for (size_t k = 0; k < g.count; k++) {
        double mean = group_mean(&g, k, 0);
        printf("%s %lld: %.1f", k ? "," : "", time_day[first_row(&g, k)], mean);
        fprintf(out, "%lld,%.17g\n", time_day[first_row(&g, k)], mean);
    }
    printf("\n");
    fclose(out);
    free_groups(&g);

    /* Count. */
    g = group(NULL, key_infection);
    printf("by infection");
    for (size_t k = 0; k < g.count; k++) printf("%s %s %zu", k ? "," : "", group_key(&g, k), group_size(&g, k));
    printf("\n");
    free_groups(&g);
    g = group(NULL, key_infection_time);
    long long *sizes = malloc(g.count * sizeof *sizes);
    for (size_t k = 0; k < g.count; k++) sizes[k] = (long long)group_size(&g, k);
    size_t *order = rank_largest_first(sizes, g.count);
    out = fopen("infection_counts.csv", "w");
    fprintf(out, "time,infection,n\n");
    printf("by infection and day");
    for (size_t k = 0; k < g.count; k++) {
        size_t row = first_row(&g, order[k]);
        printf("%s %s %lld %lld", k ? "," : "", infection[row], time_day[row], sizes[order[k]]);
        fprintf(out, "%lld,%s,%lld\n", time_day[row], infection[row], sizes[order[k]]);
    }
    printf("\n");
    fclose(out);
    free(order);
    free(sizes);
    free_groups(&g);
    g = group(NULL, key_sample);
    long long per_sample[64], *depth = malloc(g.count * sizeof *depth);
    size_t n_per_sample = 0;
    for (size_t k = 0; k < g.count; k++) {
        long long size = (long long)group_size(&g, k);
        size_t p = 0;
        while (p < n_per_sample && per_sample[p] != size) p++;
        if (p == n_per_sample && n_per_sample < 64) per_sample[n_per_sample++] = size;
        depth[k] = 0;
        for (size_t r = g.starts[k]; r < g.starts[k + 1]; r++) depth[k] += expression[g.rows[r]];
    }
    printf("rows per sample");
    for (size_t p = 0; p < n_per_sample; p++) printf(" %lld", per_sample[p]);
    printf("\n");
    order = rank_largest_first(depth, g.count);
    printf("deepest %s %lld, shallowest %s %lld\n", group_key(&g, order[0]), depth[order[0]], group_key(&g, order[21]), depth[order[21]]);
    out = fopen("seq_depth.csv", "w");
    fprintf(out, "sample,seq_depth\n");
    for (size_t k = 0; k < g.count; k++) fprintf(out, "%s,%lld\n", group_key(&g, order[k]), depth[order[k]]);
    fclose(out);
    free(order);
    free(depth);
    free_groups(&g);
    g = group(in_first_sample, key_biotype);
    sizes = malloc(g.count * sizeof *sizes);
    for (size_t k = 0; k < g.count; k++) sizes[k] = (long long)group_size(&g, k);
    order = rank_largest_first(sizes, g.count);
    printf("biotypes in GSM2545336 %zu; most %s %lld\n", g.count, group_key(&g, order[0]), sizes[order[0]]);
    out = fopen("biotypes.csv", "w");
    fprintf(out, "gene_biotype,n\n");
    for (size_t k = 0; k < g.count; k++) fprintf(out, "%s,%lld\n", group_key(&g, order[k]), sizes[order[k]]);
    fclose(out);
    free(order);
    free(sizes);
    free_groups(&g);
    g = group(is_methylation, key_gene_time);
    printf("abnormal DNA methylation genes by day %zu rows; first %s %.3f\n", g.count, group_key(&g, 0), group_mean(&g, 0, 1));
    free_groups(&g);

    /* Pivot wider. */
    /* One row per gene, one column per sample, both in order of first appearance. */
    static const char *genes[4096], *samples[64];
    size_t n_genes = appearing(gene, genes, 4096), n_samples = appearing(sample_id, samples, 64);
    long long *wide = calloc(n_genes * n_samples, sizeof *wide);
    for (size_t i = 0; i < n; i++)
        wide[find(genes, n_genes, gene[i]) * n_samples + find(samples, n_samples, sample_id[i])] = expression[i];
    printf("rna_wide %zu rows, %zu columns\n", n_genes, n_samples + 1);
    const char *three_genes[3] = {"Asl", "Apod", "Cyp2d22"}, *three_samples[3] = {"GSM2545336", "GSM2545337", "GSM2545338"};
    /* The rows of the three genes in the three samples, sorted by sample; Cyp2d22 kept only in the third. */
    size_t picked[16], n_picked = 0;
    for (int s = 0; s < 3; s++)
        for (size_t i = 0; i < n; i++)
            if (same(sample_id[i], three_samples[s]) && find(three_genes, 3, gene[i]) >= 0 &&
                !(same(gene[i], "Cyp2d22") && !same(sample_id[i], "GSM2545338")) && n_picked < 16)
                picked[n_picked++] = i;
    printf("with missing values %zu rows\n", n_picked);
    const char *wide_genes[3];
    size_t n_wide_genes = 0;
    long long cells[3][3];
    int given[3][3] = {{0}};
    for (size_t k = 0; k < n_picked; k++) {
        size_t i = picked[k];
        long row = find(wide_genes, n_wide_genes, gene[i]);
        if (row < 0) row = (long)n_wide_genes, wide_genes[n_wide_genes++] = gene[i];
        long col = find(three_samples, 3, sample_id[i]);
        cells[row][col] = expression[i], given[row][col] = 1;
    }
    int missing = 0;
    for (size_t r = 0; r < n_wide_genes; r++)
        for (int c = 0; c < 3; c++) missing += !given[r][c];
    printf("wide %zu rows, %d missing\n", n_wide_genes, missing);
    /* values_fill = 0 in R: missing cells become 0. */
    out = fopen("wide_filled.csv", "w");
    fprintf(out, "gene,%s,%s,%s\n", three_samples[0], three_samples[1], three_samples[2]);
    for (size_t r = 0; r < n_wide_genes; r++) {
        fprintf(out, "%s", wide_genes[r]);
        for (int c = 0; c < 3; c++) fprintf(out, ",%lld", given[r][c] ? cells[r][c] : 0);
        fprintf(out, "\n");
    }
    fclose(out);
    printf("Cyp2d22 filled");
    for (int c = 0; c < 3; c++) printf(" %lld", given[2][c] ? cells[2][c] : 0);
    printf("\n");

    /* Pivot longer. */
    /* Each wide row gives one long row for each of its sample columns: gene, sample, expression. */
    printf("rna_long %zu rows, %d columns\n", n_genes * n_samples, 3);
    printf("missing values back to long %zu rows, %d missing\n", n_wide_genes * 3, missing);
    long long mice[64];
    size_t n_mice = 0;
    for (size_t i = 0; i < n; i++) {
        size_t k = 0;
        while (k < n_mice && mice[k] != mouse[i]) k++;
        if (k == n_mice && n_mice < 64) mice[n_mice++] = mouse[i];
    }
    printf("rna1 %zu rows, %zu columns; long again %zu rows\n", n_genes, n_mice + 1, n_genes * n_mice);
    g = group(on_x_or_y, key_sex_chromosome);
    /* Wider: one row per chromosome, a column for each sex, in order of first appearance. */
    const char *chromosomes[4], *sexes[4];
    size_t n_chromosomes = 0, n_sexes = 0;
    double means[4][4];
    for (size_t k = 0; k < g.count; k++) {
        size_t row = first_row(&g, k);
        long c = find(chromosomes, n_chromosomes, chromosome[row]), s = find(sexes, n_sexes, sex[row]);
        if (c < 0) c = (long)n_chromosomes, chromosomes[n_chromosomes++] = chromosome[row];
        if (s < 0) s = (long)n_sexes, sexes[n_sexes++] = sex[row];
        means[c][s] = group_mean(&g, k, 0);
    }
    free_groups(&g);
    long female = find(sexes, n_sexes, "Female"), male_col = find(sexes, n_sexes, "Male");
    long x = find(chromosomes, n_chromosomes, "X"), y = find(chromosomes, n_chromosomes, "Y");
    printf("mean on X: female %.2f male %.2f; on Y: female %.2f male %.2f\n", means[x][female], means[x][male_col],
           means[y][female], means[y][male_col]);
    out = fopen("sex_chromosomes.csv", "w");
    fprintf(out, "chromosome_name,Female,Male\n");
    for (size_t c = 0; c < n_chromosomes; c++) fprintf(out, "%s,%.17g,%.17g\n", chromosomes[c], means[c][female], means[c][male_col]);
    fclose(out);
    printf("long again %zu rows\n", n_chromosomes * 2);

    /* Compare the times. */
    g = group(NULL, key_gene_time);
    /* Wider: one row per gene, a column time<day> for each day, in order of first appearance. */
    long long days[8];
    size_t n_days = 0;
    double *time_means = malloc(n_genes * 8 * sizeof *time_means);
    const char **time_genes = malloc(n_genes * sizeof *time_genes);
    size_t n_time_genes = 0;
    for (size_t k = 0; k < g.count; k++) {
        size_t row = first_row(&g, k);
        long d = -1;
        for (size_t j = 0; j < n_days; j++)
            if (days[j] == time_day[row]) d = (long)j;
        if (d < 0) d = (long)n_days, days[n_days++] = time_day[row];
        if (n_time_genes == 0 || !same(time_genes[n_time_genes - 1], gene[row])) time_genes[n_time_genes++] = gene[row];
        time_means[(n_time_genes - 1) * 8 + d] = group_mean(&g, k, 0);
    }
    free_groups(&g);
    printf("rna_time %zu rows, columns gene", n_time_genes);
    for (size_t d = 0; d < n_days; d++) printf(" time%lld", days[d]);
    printf("\n");
    long d0 = -1, d4 = -1, d8 = -1;
    for (size_t d = 0; d < n_days; d++) {
        if (days[d] == 0) d0 = (long)d;
        if (days[d] == 4) d4 = (long)d;
        if (days[d] == 8) d8 = (long)d;
    }
    out = fopen("rna_time.csv", "w");
    fprintf(out, "gene");
    for (size_t d = 0; d < n_days; d++) fprintf(out, ",time%lld", days[d]);
    fprintf(out, ",time_8_vs_0,time_8_vs_4\n");
    for (size_t r = 0; r < n_time_genes; r++) {
        const double *m = time_means + r * 8;
        double vs_0 = m[d8] / m[d0], vs_4 = m[d8] / m[d4];
        if (r == 0) printf("%s: day 8 / day 0 %.3f, day 8 / day 4 %.3f\n", time_genes[r], vs_0, vs_4);
        fprintf(out, "%s", time_genes[r]);
        for (size_t d = 0; d < n_days; d++) fprintf(out, ",%.17g", m[d]);
        fprintf(out, ",%.17g,%.17g\n", vs_0, vs_4);
    }
    fclose(out);
    printf("fold changes long %zu rows\n", n_time_genes * 2);
    free(time_means);
    free(time_genes);

    /* Join tables. */
    Json *annot1 = call(bl, "read_csv", "[\"data/annot1.csv\"]");
    size_t joined = outer_join(annot1, "gene", "joined.csv", NULL, 0);
    printf("rna_mini joined to annot1 %zu rows, %zu columns\n", joined, 3 + jlen(columns_of(annot1)) - 1);
    /* annot2 names its gene column external_gene_name: join gene to it. */
    Json *annot2 = call(bl, "read_csv", "[\"data/annot2.csv\"]");
    printf("joined to annot2 %zu rows\n", outer_join(annot2, "external_gene_name", NULL, NULL, 0));
    Json *annot3 = call(bl, "read_csv", "[\"data/annot3.csv\"]");
    char only[512];
    size_t joined3 = outer_join(annot3, "gene", NULL, only, sizeof only);
    printf("joined to annot3 %zu rows; only in annot3: %s\n", joined3, only);

    /* Save the table. */
    out = fopen("rna_wide.csv", "w");
    fprintf(out, "gene");
    for (size_t s = 0; s < n_samples; s++) fprintf(out, ",%s", samples[s]);
    fprintf(out, "\n");
    for (size_t r = 0; r < n_genes; r++) {
        fprintf(out, "%s", genes[r]);
        for (size_t s = 0; s < n_samples; s++) fprintf(out, ",%lld", wide[r * n_samples + s]);
        fprintf(out, "\n");
    }
    fclose(out);
    free(wide);
    printf("saved dok3.csv infection_counts.csv seq_depth.csv biotypes.csv wide_filled.csv sex_chromosomes.csv rna_time.csv joined.csv rna_wide.csv\n");

    json_free(annot1);
    json_free(annot2);
    json_free(annot3);
    json_free(rna);
    return 0;
}
