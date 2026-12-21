/*
 * Importing and annotating the data: read counts of mouse cerebellum, the samples and the
 * genes read from three files, checked against each other and kept together, as the course
 * builds its SummarizedExperiment; then genes kept by type and looked up by their Entrez ID.
 * Study GSE96870 (Blackmore and others, 2017): 22 samples, female and male mice, before and
 * 4 and 8 days after influenza infection.
 *
 * sample.h and json.h are small helpers of ours: see Setup.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "sample.h"

#define MAX_SAMPLES 64
#define FIRST 500

static int same(const char *a, const char *b) { return a && b && strcmp(a, b) == 0; }

static int same_lists(const char *const *a, size_t na, const char *const *b, size_t nb) {
    if (na != nb) return 0;
    for (size_t i = 0; i < na; i++)
        if (!same(a[i], b[i])) return 0;
    return 1;
}

static const char *yes_no(int b) { return b ? "true" : "false"; }

static const Json *columns_of(const Json *t) { return jget(jget(t, "$table"), "columns"); }

/* A text column of a table, as an array. */
static const char **text_column(const Json *t, const char *name) {
    const char **values = malloc(jlen(t) * sizeof *values);
    for (size_t i = 0; i < jlen(t); i++) values[i] = jstr(jcell(t, i, name));
    return values;
}

static int by_number(const void *a, const void *b) {
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

static double mean(const double *xs, size_t n) {
    double s = 0;
    for (size_t i = 0; i < n; i++) s += xs[i];
    return s / n;
}

/* R's quantile, type 7, of values already sorted. */
static double quantile(const double *sorted, size_t n, double p) {
    double h = (n - 1) * p;
    size_t lo = (size_t)floor(h), hi = lo + 1 < n ? lo + 1 : n - 1;
    return sorted[lo] + (h - lo) * (sorted[hi] - sorted[lo]);
}

static void summary_of(const double *v, size_t n, char *out, size_t size) {
    double *s = malloc(n * sizeof *s);
    memcpy(s, v, n * sizeof *s);
    qsort(s, n, sizeof *s, by_number);
    double median = n % 2 ? s[n / 2] : (s[n / 2 - 1] + s[n / 2]) / 2;
    snprintf(out, size, "min %.2f q1 %.2f median %.2f mean %.2f q3 %.2f max %.2f", s[0], quantile(s, n, 0.25), median,
             mean(v, n), quantile(s, n, 0.75), s[n - 1]);
    free(s);
}

/*
 * Put them together.
 * Like SummarizedExperiment(), refuse parts that do not belong together: the counts' samples
 * must be colData's samples and the counts' genes rowRanges' genes, in order. Gives NULL when
 * they belong together, or what is wrong.
 */
static char error_text[256];
static const char *make_se(const char *const *assay_genes, size_t n_genes, const char *const *samples, size_t n_samples,
                           const char *const *row_genes, size_t n_row_genes, const char *const *col_samples,
                           size_t n_col_samples) {
    if (!same_lists(samples, n_samples, col_samples, n_col_samples)) {
        snprintf(error_text, sizeof error_text, "the samples of the counts (%zu) are not the samples of colData (%zu)",
                 n_samples, n_col_samples);
        return error_text;
    }
    if (!same_lists(assay_genes, n_genes, row_genes, n_row_genes))
        return "the genes of the counts are not the genes of rowRanges, in order";
    return NULL;
}

/* One sample of colData, with its label, group and the group's place in the course's order. */
typedef struct {
    const char *sample, *sex, *time, *infection;
    long long mouse;
    char label[64], group[48];
    int rank;
    size_t at;
} Sample;

static int by_rank(const void *a, const void *b) {
    const Sample *x = a, *y = b;
    if (x->rank != y->rank) return (x->rank > y->rank) - (x->rank < y->rank);
    return (x->at > y->at) - (x->at < y->at);
}

static void put_text(FILE *out, const char *s) {
    if (!strpbrk(s, ",\"\n")) { fputs(s, out); return; }
    fputc('"', out);
    for (; *s; s++) {
        if (*s == '"') fputc('"', out);
        fputc(*s, out);
    }
    fputc('"', out);
}

int main(void) {
    uint64_t bl = open_session();

    /* Read the counts.
     * One row per gene, one column per sample. BioLang reads the files; C holds them. */
    Json *counts = call(bl, "read_csv", "[\"data/GSE96870_counts_cerebellum.csv\"]");
    size_t n_genes = jlen(counts);
    const char *count_samples[MAX_SAMPLES];
    size_t n_samples = 0;
    for (size_t c = 0; c < jlen(columns_of(counts)); c++) {
        const char *name = jstr(jat(columns_of(counts), c));
        if (!same(name, "gene") && n_samples < MAX_SAMPLES) count_samples[n_samples++] = name;
    }
    printf("counts %zu genes x %zu samples\n", n_genes, n_samples);

    /* Read the sample information. */
    Json *coldata_table = call(bl, "read_csv", "[\"data/GSE96870_coldata_cerebellum.csv\"]");
    size_t n_coldata = jlen(coldata_table);
    printf("coldata %zu samples x %zu columns\n", n_coldata, jlen(columns_of(coldata_table)) - 1);

    /* Read the gene information.
     * Where each gene lies, its Entrez ID, product and kind (gbkey). */
    Json *rowranges = call(bl, "read_tsv", "[\"data/GSE96870_rowranges.tsv\"]");
    size_t n_rows = jlen(rowranges);
    printf("rowranges %zu genes x %zu columns\n", n_rows, jlen(columns_of(rowranges)) - 1);
    const char **gbkey = text_column(rowranges, "gbkey");
    const char **kinds = malloc(n_rows * sizeof *kinds);
    memcpy(kinds, gbkey, n_rows * sizeof *kinds);
    sort_strings(kinds, n_rows); /* byte order */
    const char *kind_names[64];
    long long kind_counts[64];
    size_t n_kinds = 0;
    for (size_t i = 0; i < n_rows; i++) {
        if (n_kinds > 0 && same(kinds[i], kind_names[n_kinds - 1])) {
            kind_counts[n_kinds - 1]++;
        } else if (n_kinds < 64) {
            kind_names[n_kinds] = kinds[i];
            kind_counts[n_kinds++] = 1;
        }
    }
    printf("kinds of gene: ");
    for (size_t k = 0; k < n_kinds; k++) printf("%s%s %lld", k ? ", " : "", kind_names[k], kind_counts[k]);
    printf("\n");

    /* Check that the names match.
     * The samples of the counts must be the samples of coldata, in the same order; the genes of
     * the counts the genes of rowranges. */
    const char **coldata_samples = text_column(coldata_table, "sample");
    const char **count_genes = text_column(counts, "gene");
    const char **row_genes = text_column(rowranges, "gene");
    printf("samples in the same order: %s\n", yes_no(same_lists(count_samples, n_samples, coldata_samples, n_coldata)));
    printf("genes in the same order: %s\n", yes_no(same_lists(count_genes, n_genes, row_genes, n_rows)));
    /* If they were not, this puts coldata in the counts' order. */
    size_t coldata_row[MAX_SAMPLES];
    const char *ordered_samples[MAX_SAMPLES];
    for (size_t i = 0; i < n_samples; i++) {
        for (size_t r = 0; r < n_coldata; r++)
            if (same(coldata_samples[r], count_samples[i])) { coldata_row[i] = r; break; }
        ordered_samples[i] = coldata_samples[coldata_row[i]];
    }
    printf("samples in the same order now: %s\n", yes_no(same_lists(count_samples, n_samples, ordered_samples, n_samples)));

    /* Put them together. */
    const char *wrong = make_se(count_genes, n_genes, count_samples, n_samples, row_genes, n_rows, ordered_samples, n_samples);
    if (wrong) { fprintf(stderr, "%s\n", wrong); return 1; }
    printf("se %zu genes x %zu samples\n", n_genes, n_samples);
    /* Too few samples, or the genes in another order, are refused. */
    wrong = make_se(count_genes, n_genes, count_samples, n_samples, row_genes, n_rows, ordered_samples, 3);
    printf("%s%s\n", wrong ? "refused: " : "", wrong ? wrong : "made");
    const char **moved = malloc(n_rows * sizeof *moved);
    for (size_t i = 0; i < n_rows; i++) moved[i] = row_genes[(i + 1) % n_rows];
    wrong = make_se(count_genes, n_genes, count_samples, n_samples, moved, n_rows, ordered_samples, n_samples);
    printf("%s%s\n", wrong ? "refused: " : "", wrong ? wrong : "made");

    /* Look inside. */
    printf("first gene %s:", count_genes[0]);
    for (size_t j = 0; j < 6 && j < n_samples; j++) printf(" %lld", jint(jcell(counts, 0, count_samples[j])));
    printf("\n");
    /* Better sample names, of sex, day and mouse, and groups in the course's order. The counts'
     * columns follow the samples; this program reads each count by its sample's name. */
    static const char *GROUPS[6] = {"Female_Day0", "Male_Day0", "Female_Day4", "Male_Day4", "Female_Day8", "Male_Day8"};
    Sample col_data[MAX_SAMPLES];
    for (size_t i = 0; i < n_samples; i++) {
        size_t r = coldata_row[i];
        Sample *s = &col_data[i];
        s->sample = jstr(jcell(coldata_table, r, "sample"));
        s->sex = jstr(jcell(coldata_table, r, "sex"));
        s->time = jstr(jcell(coldata_table, r, "time"));
        s->infection = jstr(jcell(coldata_table, r, "infection"));
        s->mouse = jint(jcell(coldata_table, r, "mouse"));
        snprintf(s->label, sizeof s->label, "%s_%s_%lld", s->sex, s->time, s->mouse);
        snprintf(s->group, sizeof s->group, "%s_%s", s->sex, s->time);
        s->rank = -1;
        for (int g = 0; g < 6; g++)
            if (same(s->group, GROUPS[g])) s->rank = g;
        s->at = i;
    }
    /* Samples of one group keep their order: the place breaks ties. */
    qsort(col_data, n_samples, sizeof *col_data, by_rank);
    printf("labels in order:");
    for (size_t i = 0; i < n_samples; i++) printf(" %s", col_data[i].label);
    printf("\n");

    /* Answer the course's questions.
     * How many samples are infected; the mean count of the first 500 genes in the infected and
     * the other samples; how many female samples are infected and from day 8. */
    const char *infected[MAX_SAMPLES], *others[MAX_SAMPLES];
    size_t n_infected = 0, n_others = 0, female8 = 0;
    for (size_t i = 0; i < n_samples; i++) {
        const Sample *s = &col_data[i];
        if (same(s->infection, "InfluenzaA")) infected[n_infected++] = s->sample;
        if (same(s->infection, "NonInfected")) others[n_others++] = s->sample;
        if (same(s->sex, "Female") && same(s->infection, "InfluenzaA") && same(s->time, "Day8")) female8++;
    }
    printf("InfluenzaA %zu, NonInfected %zu\n", n_infected, n_others);
    double means_infected[FIRST], means_noninfected[FIRST], values[MAX_SAMPLES];
    for (size_t g = 0; g < FIRST; g++) {
        for (size_t j = 0; j < n_infected; j++) values[j] = jnum(jcell(counts, g, infected[j]));
        means_infected[g] = mean(values, n_infected);
        for (size_t j = 0; j < n_others; j++) values[j] = jnum(jcell(counts, g, others[j]));
        means_noninfected[g] = mean(values, n_others);
    }
    char line[256];
    summary_of(means_infected, FIRST, line, sizeof line);
    printf("infected: %s\n", line);
    summary_of(means_noninfected, FIRST, line, sizeof line);
    printf("not infected: %s\n", line);
    printf("female, infected, day 8: %zu\n", female8);

    /* Keep the mRNA genes. */
    size_t keep = 0;
    for (size_t i = 0; i < n_rows; i++)
        if (same(gbkey[i], "mRNA")) keep++;
    printf("mRNA genes %zu x %zu samples\n", keep, n_samples);

    /* Look up genes.
     * org.Mm.eg.db's mapIds() gives a gene's symbol from its Entrez ID; the course's gene table
     * has both, so it answers the same. */
    printf("Entrez 497097 is");
    for (size_t i = 0; i < n_rows; i++) {
        char entrez[32];
        snprintf(entrez, sizeof entrez, "%lld", jint(jcell(rowranges, i, "ENTREZID")));
        if (same(entrez, "497097")) printf(" %s", row_genes[i]);
    }
    printf("\n");
    /* The other names of the first six human genes of the hgu95av2 chip, from NCBI Gene: the first,
     * the last and all of them, as mapIds() gives them with multiVals first, last and list. */
    Json *summaries = call(bl, "ncbi_summary", "[[\"10\", \"100\", \"1000\", \"10000\", \"100008586\", \"10001\"], \"gene\"]");
    /* The annotation package lists a gene's other names in byte order, then its symbol. */
    for (size_t k = 0; k < jlen(summaries); k++) {
        const Json *g = jat(summaries, k);
        const char *other = jstr(jget(g, "otheraliases"));
        char *copy = malloc(strlen(other) + 1);
        strcpy(copy, other);
        const char *names[128];
        size_t n_names = 0;
        for (char *a = copy; a && *a && n_names < 127;) {
            char *end = strstr(a, ", ");
            if (end) *end = '\0';
            if (*a) names[n_names++] = a;
            a = end ? end + 2 : NULL;
        }
        sort_strings(names, n_names);
        names[n_names++] = jstr(jget(g, "name"));
        printf("  %s: first %s, last %s, all", jstr(jget(g, "uid")), names[0], names[n_names - 1]);
        for (size_t i = 0; i < n_names; i++) printf(" %s", names[i]);
        printf("\n");
        free(copy);
    }

    /* Save the results. */
    FILE *out = fopen("samples.csv", "w");
    fputs("sample,Label,Group,sex,time,infection,mouse\n", out);
    for (size_t i = 0; i < n_samples; i++) {
        const Sample *s = &col_data[i];
        const char *cells[6] = {s->sample, s->label, s->group, s->sex, s->time, s->infection};
        for (int c = 0; c < 6; c++) {
            put_text(out, cells[c]);
            fputc(',', out);
        }
        fprintf(out, "%lld\n", s->mouse);
    }
    fclose(out);
    out = fopen("gene_types.csv", "w");
    fputs("gbkey,genes\n", out);
    for (size_t k = 0; k < n_kinds; k++) {
        put_text(out, kind_names[k]);
        fprintf(out, ",%lld\n", kind_counts[k]);
    }
    fclose(out);
    printf("saved samples.csv gene_types.csv\n");

    json_free(summaries);
    free(moved);
    free(kinds);
    free(gbkey);
    free(coldata_samples);
    free(count_genes);
    free(row_genes);
    json_free(rowranges);
    json_free(coldata_table);
    json_free(counts);
    return 0;
}
