/*
 * Background and metadata: what the course's table says about the clones of the Ara-3
 * population of the E. coli long-term evolution experiment, one row a clone, and which three
 * of them the course goes on to work with.
 *
 * sample.h and json.h are small helpers of ours: see Setup.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "sample.h"

#define MAX_CLONES 100

static const char *RUNS[3] = {"SRR2589044", "SRR2584863", "SRR2584866"};

static int ascending(const void *a, const void *b) {
    int x = *(const int *)a, y = *(const int *)b;
    return (x > y) - (x < y);
}

/* Whether a cell holds this text; an empty cell holds none. */
static int is(Json *cell, const char *text) {
    const char *s = jstr(cell);
    return s && strcmp(s, text) == 0;
}

int main(void) {
    uint64_t bl = open_session();

    /* Read the metadata. */
    Json *meta = call(bl, "read_csv", "[\"data/Ecoli_metadata_composite.csv\"]");
    Json *columns = jget(jget(meta, "$table"), "columns");
    size_t n = jlen(meta);

    printf("rows %zu columns %zu\ncolumns", n, jlen(columns));
    for (size_t j = 0; j < jlen(columns); j++) printf(" %s", jstr(jat(columns, j)));
    printf("\n");

    /* How many generations are there? */
    int generation[MAX_CLONES], sorted[MAX_CLONES], generations = 0;
    if (n > MAX_CLONES) return 1;
    for (size_t i = 0; i < n; i++) sorted[i] = generation[i] = (int)jnum(jcell(meta, i, "generation"));
    qsort(sorted, n, sizeof *sorted, ascending);
    for (size_t i = 0; i < n; i++) generations += i == 0 || sorted[i] != sorted[i - 1];

    printf("generations %d, from %d to %d\n", generations, sorted[0], sorted[n - 1]);

    /* How many clones use citrate, and how many are mutators? */
    int cit = 0, mutators = 0;
    for (size_t i = 0; i < n; i++) {
        cit += is(jcell(meta, i, "cit"), "plus");
        mutators += is(jcell(meta, i, "mutator"), "plus");
    }

    printf("citrate+ %d\n", cit);
    printf("mutators %d\n", mutators);

    /* Which three clones does the course work with? */
    size_t three[3], found = 0;
    for (size_t i = 0; i < n; i++)
        for (int r = 0; r < 3; r++)
            if (found < 3 && is(jcell(meta, i, "run"), RUNS[r])) {
                size_t at = found++;
                while (at > 0 && generation[three[at - 1]] > generation[i]) three[at] = three[at - 1], at--;
                three[at] = i;
            }

    for (size_t k = 0; k < found; k++)
        printf("%s %s generation %d mutator %s %s %g bp depth %g\n", jstr(jcell(meta, three[k], "run")),
               jstr(jcell(meta, three[k], "strain")), generation[three[k]], jstr(jcell(meta, three[k], "mutator")),
               jstr(jcell(meta, three[k], "read_type")), jnum(jcell(meta, three[k], "read_length")),
               jnum(jcell(meta, three[k], "sequencing_depth")));

    /* Save the results. */
    Text counted = {0}, samples = {0};
    text_printf(&counted, "[{\"$table\": {\"columns\": [\"generation\", \"clones\"], \"rows\": [");
    for (size_t i = 0, start = 0; i < n; i++)
        if (i + 1 == n || sorted[i + 1] != sorted[i]) {
            text_printf(&counted, "%s[%d, %zu]", start ? ", " : "", sorted[i], i + 1 - start);
            start = i + 1;
        }
    text_printf(&counted, "]}}, \"generations.csv\"]");
    call(bl, "write_csv", counted.data);
    text_clear(&counted);

    text_printf(&samples, "[{\"$table\": {\"columns\": [\"run\", \"strain\", \"generation\", \"mutator\", \"cit\", \"read_type\", \"read_length\", \"sequencing_depth\"], \"rows\": [");
    for (size_t k = 0; k < found; k++)
        text_printf(&samples, "%s[\"%s\", \"%s\", %d, \"%s\", \"%s\", \"%s\", %g, %g]", k ? ", " : "",
                    jstr(jcell(meta, three[k], "run")), jstr(jcell(meta, three[k], "strain")), generation[three[k]],
                    jstr(jcell(meta, three[k], "mutator")), jstr(jcell(meta, three[k], "cit")),
                    jstr(jcell(meta, three[k], "read_type")), jnum(jcell(meta, three[k], "read_length")),
                    jnum(jcell(meta, three[k], "sequencing_depth")));
    text_printf(&samples, "]}}, \"samples.csv\"]");
    call(bl, "write_csv", samples.data);
    text_clear(&samples);
    return 0;
}
