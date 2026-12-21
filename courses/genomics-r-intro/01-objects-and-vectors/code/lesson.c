/*
 * Objects, types and vectors: the first steps of the course, in C with BioLang.
 * No data file: every value is typed in, as the course does.
 *
 * sample.h and json.h are small helpers of ours: see Setup.
 */
#include <math.h>
#include <stdio.h>
#include <string.h>

#include "sample.h"

/* Prints strings joined by spaces; a missing value (NULL) is NA. */
static void print_words(const char *const *xs, size_t n) {
    for (size_t i = 0; i < n; i++) printf("%s%s", i ? " " : "", xs[i] ? xs[i] : "NA");
}

/* Prints whole numbers joined by spaces. */
static void print_numbers(const long *xs, size_t n) {
    for (size_t i = 0; i < n; i++) printf("%s%ld", i ? " " : "", xs[i]);
}

/* Prints true and false joined by spaces. */
static void print_tests(const int *xs, size_t n) {
    for (size_t i = 0; i < n; i++) printf("%s%s", i ? " " : "", xs[i] ? "true" : "false");
}

/* The name of a value's type, from BioLang's typeof(); `value` is the value as wire JSON. */
static const char *type_of(uint64_t bl, const char *value, char name[32]) {
    Text args = {0};
    text_printf(&args, "[%s]", value);
    Json *type = call(bl, "typeof", args.data);
    snprintf(name, 32, "%s", jstr(type));
    json_free(type);
    text_clear(&args);
    return name;
}

int main(void) {
    uint64_t bl = open_session();

    /* Create objects. */
    /* A declaration gives a value a name. The course writes `first_value <- 1`. */
    int first_value = 1;
    int human_chr_number = 23;
    const char *gene_name = "pten";
    const char *ensemble_url = "ftp://ftp.ensemblgenomes.org/pub/bacteria/release-39/fasta/bacteria_5_collection/escherichia_coli_b_str_rel606/";
    (void)first_value, (void)ensemble_url;
    int human_diploid_chr_num = 2 * human_chr_number;
    printf("human_diploid_chr_num %d\n", human_diploid_chr_num);
    /* A name can be given a new value; the old one is gone. */
    gene_name = "tp53";
    printf("gene_name %s\n", gene_name);

    /* Find the type of an object. */
    /* BioLang's typeof() names the type each value has once it is in BioLang. */
    const char *chromosome_name = "chr02";
    double od_600_value = 0.47;
    const char *chr_position = "1001701";
    int spock = 1;
    char a[32], b[32], c[32], d[32];
    Text name = {0}, number = {0}, position = {0};
    text_string(&name, chromosome_name);
    text_float(&number, od_600_value);
    text_string(&position, chr_position);
    printf("types %s %s %s %s\n", type_of(bl, name.data, a), type_of(bl, number.data, b), type_of(bl, position.data, c),
           type_of(bl, spock ? "true" : "false", d));
    text_clear(&name);
    text_clear(&number);
    text_clear(&position);

    /* Do arithmetic. */
    double golden = (1 + pow(5, 0.5)) / 2;
    printf("golden ratio %.6f\n", golden);
    printf("human_chr_number times 2 %d\n", human_chr_number * 2);
    printf("rounded %g\n", round((1 + sqrt(5)) / 2 * 1000) / 1000);

    /* Make vectors. */
    /* R's vector is a C array: { ... } instead of c( ... ). */
    const char *snp_genes[16] = {"OXTR", "ACTN3", "AR", "OPRM1"};
    size_t n_genes = 4;
    printf("snp_genes %zu: ", n_genes);
    print_words(snp_genes, n_genes);
    printf("\n");
    const char *snps[8] = {"rs53576", "rs1815739", "rs6152", "rs1799971"};
    const char *snp_chromosomes[8] = {"3", "11", "X", "6"};
    long snp_positions[8] = {8762685, 66560624, 67545785, 154039662};
    size_t n_snps = 4;

    /* Pick values by their position. */
    /* C counts from 0, R from 1: R's snps[3] is snps[2] here. */
    printf("third %s\n", snps[2]);
    printf("first to third ");
    print_words(snps, 3);
    printf("\n");
    const int picks[3] = {0, 2, 3};
    const char *picked[3];
    for (int i = 0; i < 3; i++) picked[i] = snps[picks[i]];
    printf("first, third and fourth ");
    print_words(picked, 3);
    printf("\n");

    /* Add and remove values. */
    snp_genes[n_genes++] = "CYP1A1";
    snp_genes[n_genes++] = "APOA5";
    printf("added ");
    print_words(snp_genes, n_genes);
    printf("\n");
    /* R's snp_genes[-6] leaves out the sixth value. */
    n_genes = 5;
    printf("removed ");
    print_words(snp_genes, n_genes);
    printf("\n");
    /* R fills the gap with NA when it puts a value at position 7: C's missing value here is NULL. */
    snp_genes[n_genes++] = NULL;
    snp_genes[n_genes++] = "APOA5";
    printf("with a gap ");
    print_words(snp_genes, n_genes);
    printf("\n");

    /* Pick values by a test. */
    long big[8], above[8];
    int tests[8];
    size_t n_big = 0;
    for (size_t i = 0; i < n_snps; i++) {
        tests[i] = snp_positions[i] > 100000000;
        if (tests[i]) big[n_big] = snp_positions[i], above[n_big++] = (long)i + 1;
    }
    printf("above 100 Mb ");
    print_numbers(big, n_big);
    printf("\ntests ");
    print_tests(tests, n_snps);
    printf("\nposition of those ");
    print_numbers(above, n_big);
    printf(" (counted from 1, as R does)\n");
    long snp_marker_cutoff = 100000000;
    size_t n_cut = 0;
    for (size_t i = 0; i < n_snps; i++)
        if (snp_positions[i] > snp_marker_cutoff) big[n_cut++] = snp_positions[i];
    printf("above the cutoff ");
    print_numbers(big, n_cut);
    printf("\n");

    /* Find missing values and members. */
    int missing[16], member[3];
    for (size_t i = 0; i < n_genes; i++) missing[i] = snp_genes[i] == NULL;
    const char *asked[3] = {"ACTN3", "APOA5", "actn3"};
    for (int k = 0; k < 3; k++) {
        member[k] = 0;
        for (size_t i = 0; i < n_genes; i++)
            if (snp_genes[i] && strcmp(snp_genes[i], asked[k]) == 0) member[k] = 1;
    }
    printf("missing ");
    print_tests(missing, n_genes);
    printf("\nin snp_genes ");
    print_tests(member, 3);
    printf("\n");

    /* Grow the vectors together. */
    snps[n_snps] = "rs662799";
    snp_chromosomes[n_snps] = "11";
    snp_positions[n_snps] = 116792991;
    n_snps++;
    printf("snps ");
    print_words(snps, n_snps);
    printf("\nsnp_chromosomes ");
    print_words(snp_chromosomes, n_snps);
    printf("\nsnp_positions ");
    print_numbers(snp_positions, n_snps);
    printf("\n");
    for (size_t i = 4; i + 1 < n_genes; i++) snp_genes[i] = snp_genes[i + 1];
    n_genes--;
    snp_genes[n_genes++] = NULL;
    snp_genes[n_genes++] = NULL;
    printf("snp_genes ");
    print_words(snp_genes, n_genes);
    printf("\n");
    /* R turns a mix of text and numbers into text; in C each value keeps its own type. */
    printf("combined %s %s %s %ld\n", snp_genes[0], snps[0], snp_chromosomes[0], snp_positions[0]);

    /* Keep related vectors together. */
    /* R's named list is a C struct: each field is reached by its name. */
    struct {
        const char **genes, **refference_snp, **chromosome;
        long *position;
        size_t n;
    } snp_data = {snp_genes, snps, snp_chromosomes, snp_positions, n_snps};
    printf("position ");
    print_numbers(snp_data.position, snp_data.n);
    printf("\nfirst position %ld\n", snp_data.position[0]);
    return 0;
}
