/*
 * Starting with data: an RNA-seq table of mouse genes, read and looked at, then factors,
 * tables of mixed types, matrices, dates and lists, as the course's episode works through them.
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

static const Json *rna;

/* The name of column number c, counted from 0. */
static const char *column_name(size_t c) { return jstr(jat(jget(jget(rna, "$table"), "columns"), c)); }

/* Prints a value as BioLang does: text as it is, a whole number without ".0". */
static void print_value(FILE *out, const Json *value) {
    if (value->type == J_STRING) fprintf(out, "%s", value->string);
    else if (value->type == J_NUMBER && value->is_integer) fprintf(out, "%lld", value->integer);
    else fprintf(out, "%g", jnum(value));
}

static void print_cell(size_t r, size_t c) { print_value(stdout, jcell(rna, r, column_name(c))); }

static void print_row(const char *label, size_t r) {
    printf("%s", label);
    for (size_t c = 0; c < 3; c++) {
        printf(" ");
        print_cell(r, c);
    }
    printf("\n");
}

/* Writes the first n rows of some columns as CSV. */
static void write_rows(const char *file, const char *const *columns, size_t k, size_t n) {
    FILE *out = fopen(file, "w");
    for (size_t c = 0; c < k; c++) fprintf(out, "%s%s", c ? "," : "", columns[c]);
    fprintf(out, "\n");
    for (size_t r = 0; r < n; r++) {
        for (size_t c = 0; c < k; c++) {
            if (c) fprintf(out, ",");
            print_value(out, jcell(rna, r, columns[c]));
        }
        fprintf(out, "\n");
    }
    fclose(out);
}

/* How many different values a text column has. */
static size_t distinct(const char *column) {
    size_t n = jlen(rna), found = 0;
    const char **seen = malloc(n * sizeof *seen);
    for (size_t i = 0; i < n; i++) seen[i] = jstr(jcell(rna, i, column));
    sort_strings(seen, n);
    for (size_t i = 0; i < n; i++) found += i == 0 || strcmp(seen[i], seen[i - 1]) != 0;
    free(seen);
    return found;
}

/* A date as a count of days since 1970-01-01, and back (Howard Hinnant's civil-date algorithms). */
static long days_from_civil(long y, long m, long d) {
    y -= m <= 2;
    long era = (y >= 0 ? y : y - 399) / 400, yoe = y - era * 400;
    long doy = (153 * (m + (m > 2 ? -3 : 9)) + 2) / 5 + d - 1, doe = yoe * 365 + yoe / 4 - yoe / 100 + doy;
    return era * 146097 + doe - 719468;
}

static void civil_from_days(long z, char text[11]) {
    z += 719468;
    long era = (z >= 0 ? z : z - 146096) / 146097, doe = z - era * 146097;
    long yoe = (doe - doe / 1460 + doe / 36524 - doe / 146096) / 365, doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    long mp = (5 * doy + 2) / 153, d = doy - (153 * mp + 2) / 5 + 1, m = mp < 10 ? mp + 3 : mp - 9;
    snprintf(text, 11, "%04ld-%02ld-%02ld", yoe + era * 400 + (m <= 2), m, d);
}

/* lubridate's ymd() reads year-month-day text; dmy() day-month-year. A date here is a day count. */
static long ymd(const char *text) {
    long y, m, d;
    sscanf(text, "%ld-%ld-%ld", &y, &m, &d);
    return days_from_civil(y, m, d);
}

static long dmy(const char *text) {
    long y, m, d;
    sscanf(text, "%ld-%ld-%ld", &d, &m, &y);
    return days_from_civil(y, m, d);
}

static int by_day(const void *a, const void *b) {
    long x = *(const long *)a, y = *(const long *)b;
    return (x > y) - (x < y);
}

int main(void) {
    uint64_t bl = open_session();

    /* Read the table. */
    /* BioLang reads the CSV file; C reads its cells. */
    Json *table = call(bl, "read_csv", "[\"data/rnaseq.csv\"]");
    rna = table;
    size_t n_rows = jlen(rna), n_cols = jlen(jget(jget(rna, "$table"), "columns"));
    printf("dim %zu %zu\nfirst genes", n_rows, n_cols);
    for (size_t r = 0; r < 6; r++) printf(" %s", jstr(jcell(rna, r, "gene")));
    printf("\n");

    /* Look at its columns. */
    printf("columns");
    for (size_t c = 0; c < n_cols; c++) printf(" %s", column_name(c));
    printf("\n%zu genes, %zu samples\n", distinct("gene"), distinct("sample"));

    /* Pick rows and columns. */
    /* R counts rows and columns from 1, C from 0: R's rna[1, 6] is row 0, column 5. */
    printf("[1, 1] ");
    print_cell(0, 0);
    printf("; [1, 6] ");
    print_cell(0, 5);
    printf("\nfirst three of column 7");
    for (size_t r = 0; r < 3; r++) {
        printf(" ");
        print_cell(r, 6);
    }
    printf("\n");
    print_row("row 200", 199);
    print_row("last row", n_rows - 1);
    /* R's rna[n_rows / 2, ] takes row 16214: R drops the half of 16214.5. */
    print_row("middle row", n_rows / 2 - 1);
    printf("without the first column %zu columns; head %d rows\n", n_cols - 1, 6);
    const char *head_columns[6] = {"gene", "sample", "expression", "sex", "infection", "time"};
    write_rows("rna_head.csv", head_columns, 6, 6);

    /* Make factors. */
    /* R's factor keeps categories with a fixed order of levels; here a list of levels does. */
    const char *sex[5] = {"male", "female", "female", "male", "female"};
    const char *sorted[5];
    memcpy(sorted, sex, sizeof sex);
    sort_strings(sorted, 5);
    const char *levels[5];
    size_t n_levels = 0;
    for (size_t i = 0; i < 5; i++)
        if (i == 0 || strcmp(sorted[i], sorted[i - 1]) != 0) levels[n_levels++] = sorted[i];
    printf("levels");
    for (size_t l = 0; l < n_levels; l++) printf(" %s", levels[l]);
    printf(" (%zu)\n", n_levels);
    const char *order[2] = {"male", "female"};
    printf("counts");
    for (int l = 0; l < 2; l++) {
        int count = 0;
        for (int i = 0; i < 5; i++) count += strcmp(sex[i], order[l]) == 0;
        printf("%s %s %d", l ? "," : "", order[l], count);
    }
    printf("\n");
    /* New names for the levels: male becomes M, female F. */
    const char *renamed[5], *renamed_order[2] = {"M", "F"};
    for (int i = 0; i < 5; i++) renamed[i] = strcmp(sex[i], "male") == 0 ? "M" : "F";
    const char *const *values[2] = {(const char *const *)sex, (const char *const *)renamed};
    const char *const *orders[2] = {(const char *const *)order, (const char *const *)renamed_order};
    const char *files[2] = {", \"sex.svg\"", ", \"sex_mf.svg\""};
    for (int k = 0; k < 2; k++) {
        if (k == 1) {
            printf("renamed");
            for (int i = 0; i < 5; i++) printf(" %s", renamed[i]);
            printf("\n");
        }
        Text args = {0};
        text_printf(&args, "[{\"$table\": {\"columns\": [\"sex\"], \"rows\": [");
        for (int i = 0; i < 5; i++) text_printf(&args, "%s[\"%s\"]", i ? ", " : "", values[k][i]);
        text_printf(&args, "]}}, {\"x\": \"sex\", \"x_levels\": ");
        text_strings(&args, orders[k], 2);
        text_printf(&args, ", \"theme\": \"base\", \"width\": 504, \"height\": 504, \"xlabel\": \"\", \"ylabel\": \"\","
                           " \"legend\": false, \"layers\": [{\"geom\": \"bar\"}]}]");
        Json *svg = call(bl, "layered_plot", args.data);
        json_free(call_on(bl, "save_svg", svg, files[k]));
        json_free(svg);
        text_clear(&args);
    }

    /* Mix types in a table. */
    /* BioLang's typeof() names each value's type once it is in BioLang. */
    struct {
        const char *country, *climate, *temperature, *northern_hemisphere;
        int has_kangaroo;
    } country_climate[4] = {
        {"Canada", "cold", "10", "TRUE", 0},
        {"Panama", "hot", "30", "TRUE", 0},
        {"South Africa", "temperate", "18", "FALSE", 0},
        {"Australia", "hot/temperate", "15", "FALSE", 1},
    };
    Json *temperature = callf(bl, "typeof", "[\"%s\"]", country_climate[0].temperature);
    Json *has_kangaroo = callf(bl, "typeof", "[%d]", country_climate[0].has_kangaroo);
    printf("country_climate %d rows; temperature is %s, has_kangaroo is %s\n", 4, jstr(temperature), jstr(has_kangaroo));
    json_free(temperature);
    json_free(has_kangaroo);

    /* Make a matrix. */
    /* R fills matrix(1:9, ncol = 3) column by column: 1, 2, 3 go down the first column. */
    int m[3][3];
    printf("matrix rows");
    for (int r = 0; r < 3; r++) {
        for (int c = 0; c < 3; c++) m[r][c] = 1 + r + 3 * c;
        printf("%s %d %d %d", r ? " /" : "", m[r][0], m[r][1], m[r][2]);
    }
    printf("\n");
    json_free(call(bl, "set_seed", "[123]"));
    Json *draws = call(bl, "rnorm", "[3000]");
    static double big[1000][3];
    for (int r = 0; r < 1000; r++)
        for (int c = 0; c < 3; c++) big[r][c] = jnum(jat(draws, r + 1000 * c));
    printf("random matrix %d %d\n", (int)(sizeof big / sizeof big[0]), (int)(sizeof big[0] / sizeof big[0][0]));
    json_free(draws);

    /* Work with dates. */
    char text[11], pasted[10][16], dates[10][11];
    civil_from_days(ymd("2015-01-01"), text);
    printf("my_date %s\n", text);
    const int x[10][4] = {
        {1996, 2, 24, 4}, {1992, 3, 8, 5}, {1987, 3, 1, 1}, {1986, 10, 5, 9}, {2000, 1, 8, 3},
        {1990, 8, 17, 8}, {2002, 3, 13, 10}, {1994, 4, 10, 2}, {1997, 5, 11, 6}, {1985, 5, 24, 7},
    };
    long days[10];
    printf("pasted");
    for (int i = 0; i < 10; i++) {
        snprintf(pasted[i], sizeof pasted[i], "%d-%d-%d", x[i][0], x[i][1], x[i][2]);
        printf(" %s", pasted[i]);
        days[i] = ymd(pasted[i]);
        civil_from_days(days[i], dates[i]);
    }
    printf("\ndates");
    for (int i = 0; i < 10; i++) printf(" %s", dates[i]);
    printf("\n");
    qsort(days, 10, sizeof *days, by_day);
    /* The median date lies halfway between the 5th and 6th: count the days from the earliest. */
    double middle_days = ((days[4] - days[0]) + (days[5] - days[0])) / 2.0;
    char earliest[11], middle[11], latest[11];
    civil_from_days(days[0], earliest);
    civil_from_days(days[0] + (long)floor(middle_days), middle);
    civil_from_days(days[9], latest);
    printf("earliest %s median %s latest %s\n", earliest, middle, latest);
    int same = 1;
    for (int i = 0; i < 10; i++) {
        char day_first[16], from_dmy[11];
        snprintf(day_first, sizeof day_first, "%d-%d-%d", x[i][2], x[i][1], x[i][0]);
        civil_from_days(dmy(day_first), from_dmy);
        same = same && strcmp(from_dmy, dates[i]) == 0;
    }
    printf("day first gives the same %s\n", same ? "true" : "false");
    FILE *out = fopen("dates.csv", "w");
    fprintf(out, "year,month,day,value,date\n");
    for (int i = 0; i < 10; i++) fprintf(out, "%d,%d,%d,%d,%s\n", x[i][0], x[i][1], x[i][2], x[i][3], dates[i]);
    fclose(out);

    /* Keep different things in a list. */
    /* A list can hold values of any kind: numbers, letters, a table and another list. */
    /* C has no list of mixed things: a struct holds the four, each with its own type. */
    struct {
        int numbers[10];
        char letters[26];
        const int (*table)[4];
        int three[3];
    } l = {{1, 2, 3, 4, 5, 6, 7, 8, 9, 10}, {0}, x, {1, 2, 3}};
    for (int i = 0; i < 26; i++) l.letters[i] = (char)('a' + i);
    printf("list of %d; first", 4);
    for (int i = 0; i < 10; i++) printf(" %d", l.numbers[i]);
    printf("; letters %d; table rows %d\n", (int)sizeof l.letters, (int)(sizeof x / sizeof x[0]));

    /* Save the table. */
    write_rows("my_rna.csv", head_columns, 3, 6);
    printf("saved rna_head.csv dates.csv my_rna.csv sex.svg sex_mf.svg\n");
    json_free(table);
    return 0;
}
