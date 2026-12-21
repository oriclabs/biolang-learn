/*
 * Introduction to R, in C with BioLang: values, names, functions, vectors, missing
 * values, sequences and random numbers, as the course's episode works through them.
 * No data file: every value is typed in or drawn at random, as the course does.
 *
 * sample.h and json.h are small helpers of ours: see Setup.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "sample.h"

/* Prints whole numbers joined by spaces, after a label. */
static void print_ints(const char *label, const int *xs, size_t n) {
    printf("%s", label);
    for (size_t i = 0; i < n; i++) printf("%s%d", i ? " " : "", xs[i]);
}

/* Prints true and false joined by spaces, after a label. */
static void print_tests(const char *label, const int *xs, size_t n) {
    printf("%s", label);
    for (size_t i = 0; i < n; i++) printf("%s%s", i ? " " : "", xs[i] ? "true" : "false");
}

/* Prints text joined by spaces, after a label. */
static void print_words(const char *label, const char *const *xs, size_t n) {
    printf("%s", label);
    for (size_t i = 0; i < n; i++) printf("%s%s", i ? " " : "", xs[i]);
}

static int by_value(const void *a, const void *b) {
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

static double mean(const double *xs, size_t n) {
    double sum = 0;
    for (size_t i = 0; i < n; i++) sum += xs[i];
    return sum / n;
}

/* The sample standard deviation, divided by n - 1. */
static double sd(const double *xs, size_t n) {
    double m = mean(xs, n), sum = 0;
    for (size_t i = 0; i < n; i++) sum += (xs[i] - m) * (xs[i] - m);
    return sqrt(sum / (n - 1));
}

/* The numbers of a list BioLang returned, in a malloc'd array. */
static double *numbers(const Json *list) {
    double *xs = malloc(jlen(list) * sizeof *xs);
    for (size_t i = 0; i < jlen(list); i++) xs[i] = jnum(jat(list, i));
    return xs;
}

/* Whether a string is in a list of strings. */
static int member(const char *s, const char *const *xs, size_t n) {
    for (size_t i = 0; i < n; i++)
        if (strcmp(s, xs[i]) == 0) return 1;
    return 0;
}

int main(void) {
    uint64_t bl = open_session();

    /* Do arithmetic. */
    printf("3 + 5 = %d\n", 3 + 5);
    printf("12 / 7 = %.6f\n", 12.0 / 7);

    /* Create objects. */
    double weight_kg = 55;
    printf("weight_kg %g, in pounds %.1f\n", weight_kg, 2.2 * weight_kg);
    weight_kg = 57.5;
    double weight_lb = 2.2 * weight_kg;
    printf("weight_kg %.1f, weight_lb %.1f\n", weight_kg, weight_lb);
    /* The course's quiz: which values do mass and age end with? */
    double mass = 47.5;
    int age = 122;
    mass = mass * 2.0;
    age = age - 20;
    double mass_index = mass / age;
    printf("mass %.1f age %d mass_index %.6f\n", mass, age, mass_index);

    /* Call functions. */
    printf("round(3.14159) %ld\n", lround(3.14159));
    printf("round(3.14159, 2) %g\n", round(3.14159 * 100) / 100);

    /* Make vectors. */
    int weight_g[8] = {50, 60, 65, 82};
    size_t n_weight = 4;
    const char *molecules[4] = {"dna", "rna", "protein"};
    print_ints("weight_g ", weight_g, n_weight);
    printf(" (%zu values)\n", n_weight);
    print_words("molecules ", molecules, 3);
    printf(" (%d values)\n", 3);
    memmove(weight_g + 1, weight_g, n_weight * sizeof *weight_g);
    weight_g[0] = 30;
    n_weight++;
    weight_g[n_weight++] = 90;
    print_ints("weight_g ", weight_g, n_weight);
    printf("\n");

    /* See how types mix. */
    /* R turns a vector of mixed values into one type; in C each value is written as BioLang reads it. */
    /* BioLang's typeof() names each value's type once it is in BioLang. */
    const char *num_char[] = {"1", "2", "3", "\"a\"", NULL};
    const char *num_logical[] = {"1", "2", "3", "true", "false", NULL};
    const char *char_logical[] = {"\"a\"", "\"b\"", "\"c\"", "true", NULL};
    const char *tricky[] = {"1", "2", "3", "\"4\"", NULL};
    const char *const *mixed[4] = {num_char, num_logical, char_logical, tricky};
    const char *names[4] = {"num_char", "num_logical", "char_logical", "tricky"};
    for (int k = 0; k < 4; k++) {
        printf("%s types", names[k]);
        for (const char *const *v = mixed[k]; *v; v++) {
            Json *type = callf(bl, "typeof", "[%s]", *v);
            printf(" %s", jstr(type));
            json_free(type);
        }
        printf("\n");
    }

    /* Pick values. */
    /* C counts from 0: R's molecules[2] is molecules[1] here. */
    const char *picked[6];
    const char *molecules_2[4] = {"dna", "rna", "peptide", "protein"};
    printf("second %s; ", molecules_2[1]);
    const int third_second[2] = {2, 1}, more[6] = {0, 1, 2, 1, 0, 3};
    for (int i = 0; i < 2; i++) picked[i] = molecules_2[third_second[i]];
    print_words("third and second ", picked, 2);
    for (int i = 0; i < 6; i++) picked[i] = molecules_2[more[i]];
    print_words("\nmore ", picked, 6);
    size_t kept = 0;
    for (int i = 1; i < 4; i++) picked[kept++] = molecules_2[i];
    print_words("\nall but the first ", picked, kept);
    kept = 0;
    for (int i = 0; i < 4; i++)
        if (i != 0 && i != 2) picked[kept++] = molecules_2[i];
    print_words("; all but the 1st and 3rd ", picked, kept);
    printf("\n");
    const int weights[5] = {21, 34, 39, 54, 55}, keep[5] = {1, 0, 1, 1, 0};
    int chosen[5], tests[5];
    size_t n_chosen = 0;
    for (int i = 0; i < 5; i++)
        if (keep[i]) chosen[n_chosen++] = weights[i];
    print_ints("by a mask ", chosen, n_chosen);
    for (int i = 0; i < 5; i++) tests[i] = weights[i] > 50;
    print_tests("\ntests ", tests, 5);
    n_chosen = 0;
    for (int i = 0; i < 5; i++)
        if (weights[i] > 50) chosen[n_chosen++] = weights[i];
    print_ints("\nabove 50 ", chosen, n_chosen);
    n_chosen = 0;
    for (int i = 0; i < 5; i++)
        if (weights[i] < 30 || weights[i] > 50) chosen[n_chosen++] = weights[i];
    print_ints("\nbelow 30 or above 50 ", chosen, n_chosen);
    int both = 0;
    for (int i = 0; i < 5; i++) both += weights[i] >= 30 && weights[i] == 21;
    printf("\nat least 30 and 21 %d values\n", both);
    const char *molecules_3[4] = {"dna", "rna", "protein", "peptide"};
    const char *wanted[5] = {"rna", "dna", "metabolite", "peptide", "glycerol"};
    kept = 0;
    for (int i = 0; i < 4; i++)
        if (strcmp(molecules_3[i], "rna") == 0 || strcmp(molecules_3[i], "dna") == 0) picked[kept++] = molecules_3[i];
    print_words("rna or dna ", picked, kept);
    int in_list[4];
    kept = 0;
    for (int i = 0; i < 4; i++)
        if ((in_list[i] = member(molecules_3[i], wanted, 5))) picked[kept++] = molecules_3[i];
    print_tests("\nin the list ", in_list, 4);
    print_words("\nthose ", picked, kept);
    printf("\n");

    /* Compare text. */
    /* Text is compared letter by letter: "four" comes after "five" as "o" comes after "i". */
    printf("\"four\" > \"five\" %s\n", strcmp("four", "five") > 0 ? "true" : "false");

    /* Name the values. */
    /* R's named vector is a C struct: each value is reached by its name. */
    struct { int A, B, C, D, E; } x = {1, 5, 3, 5, 10};
    const char *x_names[5] = {"A", "B", "C", "D", "E"};
    print_words("names ", x_names, 5);
    printf("\nA and C %d %d\n", x.A, x.C);

    /* Handle missing values. */
    /* NAN stands for a missing value here: leave it out before computing, as na.rm = TRUE does. */
    const double heights[5] = {2, 4, 4, NAN, 6};
    double present[32];
    size_t n_present = 0;
    for (int i = 0; i < 5; i++)
        if (!isnan(heights[i])) present[n_present++] = heights[i];
    double highest = present[0];
    for (size_t i = 1; i < n_present; i++) highest = fmax(highest, present[i]);
    printf("mean %.1f max %g without the missing value\n", mean(present, n_present), highest);
    const double heights_2[21] = {63, 69, 60, 65, NAN, 68, 61, 70, 61, 59, 64, 69, 63, 63, NAN, 72, 65, 64, 70, 63, 65};
    double heights_no_na[21];
    size_t n_heights = 0;
    int above_67 = 0;
    for (int i = 0; i < 21; i++)
        if (!isnan(heights_2[i])) {
            heights_no_na[n_heights++] = heights_2[i];
            above_67 += heights_2[i] > 67;
        }
    qsort(heights_no_na, n_heights, sizeof *heights_no_na, by_value);
    double median = n_heights % 2 ? heights_no_na[n_heights / 2] : (heights_no_na[n_heights / 2 - 1] + heights_no_na[n_heights / 2]) / 2;
    printf("%zu heights, median %.1f, above 67: %d\n", n_heights, median, above_67);

    /* Make sequences. */
    int seq[32], falses[2] = {0, 0};
    for (int i = 0; i < 3; i++) seq[i] = 0;
    print_ints("three zeros ", seq, 3);
    print_tests("; two false ", falses, 2);
    for (int i = 0; i < 5; i++) seq[i] = -1;
    print_ints("\nrep(-1, 5) ", seq, 5);
    for (int i = 0; i < 15; i++) seq[i] = i % 3 + 1;
    print_ints("\nrep(c(1, 2, 3), 5) ", seq, 15);
    for (int i = 0; i < 15; i++) seq[i] = i / 5 + 1;
    print_ints("\neach 5 times ", seq, 15);
    size_t n_seq = 0;
    for (int v = 1; v < 21; v += 2) seq[n_seq++] = v;
    print_ints("\nseq(1, 20, by = 2) ", seq, n_seq);
    for (int i = 0; i < 5; i++) seq[i] = i + 1;
    print_ints("\n1:5 ", seq, 5);
    /* R's seq(1, 20, length.out = 3): three numbers spaced evenly from 1 to 20. */
    printf("\nthree from 1 to 20");
    for (int i = 0; i < 3; i++) printf(" %.1f", 1 + i * (20 - 1) / 2.0);
    printf("\n");

    /* Draw random numbers. */
    /* A seed makes the draws the same every run. BioLang's generator is not R's: the numbers */
    /* differ from the course's, but every language here gets BioLang's. */
    const char *one_to_ten = "[[1, 2, 3, 4, 5, 6, 7, 8, 9, 10], 10]";
    json_free(call(bl, "set_seed", "[123]"));
    Json *first = call(bl, "sample", one_to_ten);
    json_free(call(bl, "set_seed", "[123]"));
    Json *again = call(bl, "sample", one_to_ten);
    int same = jlen(first) == jlen(again), seen[11] = {0};
    for (size_t i = 0; i < jlen(first); i++) {
        long long v = jint(jat(first, i));
        same = same && v == jint(jat(again, i));
        if (v >= 1 && v <= 10) seen[v] = 1;
    }
    int all = jlen(first) == 10;
    for (int v = 1; v <= 10; v++) all = all && seen[v];
    printf("the same seed, the same order: %s; all of 1 to 10: %s\n", same ? "true" : "false", all ? "true" : "false");
    json_free(first);
    json_free(again);
    json_free(call(bl, "set_seed", "[1]"));
    int in_range = 1;
    for (int i = 0; i < 10; i++) {
        Json *v = call(bl, "random_int", "[1, 5]");
        in_range = in_range && jint(v) >= 1 && jint(v) <= 5;
        json_free(v);
    }
    printf("ten draws from 1 to 5, all in range: %s\n", in_range ? "true" : "false");
    json_free(call(bl, "set_seed", "[1]"));
    Json *n01 = call(bl, "rnorm", "[1000]");
    Json *n100 = call(bl, "rnorm", "[1000, 100, 5]");
    double *a = numbers(n01), *b = numbers(n100);
    printf("N(0, 1) mean %.2f sd %.2f; N(100, 5) mean %.1f sd %.1f\n", mean(a, jlen(n01)), sd(a, jlen(n01)),
           mean(b, jlen(n100)), sd(b, jlen(n100)));
    free(a);
    free(b);
    Json *svg = call_on(bl, "density", n01, ", {\"title\": \"\", \"xlab\": \"N(0, 1)\", \"theme\": \"base\"}");
    json_free(call_on(bl, "save_svg", svg, ", \"normal_0_1.svg\""));
    json_free(svg);
    svg = call_on(bl, "density", n100, ", {\"title\": \"\", \"xlab\": \"N(100, 5)\", \"theme\": \"base\"}");
    json_free(call_on(bl, "save_svg", svg, ", \"normal_100_5.svg\""));
    json_free(svg);
    json_free(n01);
    json_free(n100);
    printf("saved normal_0_1.svg normal_100_5.svg\n");
    return 0;
}
