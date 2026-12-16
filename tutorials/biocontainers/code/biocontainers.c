/*
 * BioContainers: run seqkit and samtools from your program, each in its own container, and check what they say
 * against BioLang reading the same files, from C. Needs Docker (or Podman, Singularity or Apptainer).
 *
 * Values cross as JSON text. Each call takes its arguments as a JSON array
 * and gives a new value.
 */
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "biolang.h"

static uint64_t bl; /* the session */

/*
 * Calls a builtin and gives its answer, {"ok":true,"value":...}, as JSON text.
 * The arguments are written as printf does. Free it with bl_string_free().
 */
static char *call(const char *name, const char *format, ...) {
    va_list list;
    va_start(list, format);
    int size = vsnprintf(NULL, 0, format, list) + 1;
    va_end(list);
    char *arguments = malloc(size);
    va_start(list, format);
    vsnprintf(arguments, size, format, list);
    va_end(list);
    char *answer = bl_call(bl, name, arguments);
    free(arguments);
    if (!answer || strncmp(answer, "{\"ok\":true", 10) != 0) {
        fprintf(stderr, "%s failed: %s\n", name, answer ? answer : "no result");
        exit(1);
    }
    return answer;
}

/*
 * Copies the text of the first "name":"..." in JSON to out, and gives the
 * place behind it, or NULL when there is none. \n and \t become a line end and a tab.
 */
static const char *text_of(const char *json, const char *name, char *out, size_t size) {
    char key[64];
    snprintf(key, sizeof key, "\"%s\":\"", name);
    const char *from = strstr(json, key);
    size_t n = 0;
    if (from) {
        for (from += strlen(key); *from && *from != '"'; from++) {
            char c = *from;
            if (c == '\\') {
                c = *++from;
                c = c == 'n' ? '\n' : c == 't' ? '\t' : c;
            }
            if (n + 1 < size) out[n++] = c;
        }
    }
    out[n] = '\0';
    return from;
}

/* The number of the first "name": in JSON, as it is written there. */
static const char *number_of(const char *json, const char *name, char *out, size_t size) {
    char key[64];
    snprintf(key, sizeof key, "\"%s\":", name);
    const char *from = strstr(json, key);
    size_t n = 0;
    if (from)
        for (from += strlen(key); strchr("0123456789.eE+-", *from) && *from; from++)
            if (n + 1 < size) out[n++] = *from;
    out[n] = '\0';
    return out;
}

/* The whole value of an answer, as JSON text; free it with free(). */
static char *value_of(const char *answer) {
    const char *value = strstr(answer, "\"value\":") + strlen("\"value\":");
    size_t n = 0; /* to where the value ends */
    for (int depth = 0, quoted = 0; quoted || depth || (value[n] != ',' && value[n] != '}'); n++) {
        char c = value[n];
        if (quoted && c == '\\') n++;
        else if (c == '"') quoted = !quoted;
        else if (!quoted && (c == '{' || c == '[')) depth++;
        else if (!quoted && (c == '}' || c == ']')) depth--;
    }
    char *copy = malloc(n + 1);
    memcpy(copy, value, n);
    copy[n] = '\0';
    return copy;
}

/* Lines of tab-separated seqkit output: the column named name in the second line. */
static const char *field(const char *stdout_text, const char *name, char *out, size_t size) {
    char head[1024], row[1024];
    sscanf(stdout_text, "%1023[^\n]\n%1023[^\n]", head, row);
    char *h = head, *r = row;
    for (;;) {
        size_t hn = strcspn(h, "\t"), rn = strcspn(r, "\t");
        if (hn == strlen(name) && strncmp(h, name, hn) == 0) {
            snprintf(out, size, "%.*s", (int)rn, r);
            return out;
        }
        if (!h[hn] || !r[rn]) break;
        h += hn + 1;
        r += rn + 1;
    }
    out[0] = '\0';
    return out;
}

/* The number at the start of the first samtools flagstat line that has what in it. */
static long long count(const char *flags, const char *what) {
    const char *at = strstr(flags, what);
    if (!at) return -1;
    while (at > flags && at[-1] != '\n') at--;
    return atoll(at);
}

int main(void) {
    bl = bl_session_open();
    char a[1024], b[1024];

    /* Step 1: find a container runtime */
    char *runtime = call("container_available", "[]");
    if (strstr(runtime, "\"runtime\":null")) {
        fprintf(stderr, "No container runtime found: install Docker, Podman, Singularity or Apptainer, and start it.\n");
        return 1;
    }
    printf("runtime: %s\n", (text_of(runtime, "runtime", a, sizeof a), a));
    bl_string_free(runtime);

    /* Step 2: find the tools, and the versions this tutorial uses */
    const char *names[] = {"seqkit", "samtools"}, *pinned[] = {"2.14.0--hb192632_0", "1.25--h9dcdb79_0"};
    for (int i = 0; i < 2; i++) {
        char *info = call("biocontainers_info", "[\"%s\"]", names[i]);
        char *versions = call("biocontainers_versions", "[\"%s\"]", names[i]);
        char wanted[128];
        snprintf(wanted, sizeof wanted, "\"version\":\"%s\"", pinned[i]);
        /* The description is Markdown; its line starting "> " says what the tool does. */
        char description[8192];
        text_of(info, "description", description, sizeof description);
        const char *what = strstr(description, "\n> ");
        what = what ? what + 3 : (strncmp(description, "> ", 2) == 0 ? description + 2 : "");
        printf("%s: %.*s\n", (text_of(info, "name", a, sizeof a), a), (int)strcspn(what, "\n"), what);
        printf("  version %s: %s\n", pinned[i], strstr(versions, wanted) ? "listed" : "missing");
        bl_string_free(info);
        bl_string_free(versions);
    }

    /* Step 3: pull the images */
    fflush(stdout); /* the runtime writes its progress straight to the console */
    char seqkit[256], samtools[256];
    char *pulled = call("tool_pull", "[\"seqkit\", \"%s\"]", pinned[0]);
    text_of(pulled, "image", seqkit, sizeof seqkit);
    bl_string_free(pulled);
    pulled = call("tool_pull", "[\"samtools\", \"%s\"]", pinned[1]);
    text_of(pulled, "image", samtools, sizeof samtools);
    bl_string_free(pulled);
    printf("%s\n%s\n", seqkit, samtools);

    /* Step 4: run seqkit on the reads */
    char stats_text[4096];
    char *run = call("container_run", "[\"%s\", \"seqkit stats -T -a data/test_1.fastq.gz\"]", seqkit);
    text_of(run, "stdout", stats_text, sizeof stats_text);
    bl_string_free(run);
    char reads[32], bases[32], shortest[32], longest[32], gc_text[32];
    field(stats_text, "num_seqs", reads, sizeof reads);
    field(stats_text, "sum_len", bases, sizeof bases);
    field(stats_text, "min_len", shortest, sizeof shortest);
    field(stats_text, "max_len", longest, sizeof longest);
    field(stats_text, "GC(%)", gc_text, sizeof gc_text);
    printf("seqkit: %s reads, %s bases, lengths %s to %s, GC %s%%\n", reads, bases, shortest, longest, gc_text);

    /* Step 5: check it against BioLang */
    char total_reads[32], total_bases[32], min[32], max[32], fraction[64], gc[64];
    char *stats = call("read_stats", "[\"data/test_1.fastq.gz\"]");
    number_of(stats, "total_reads", total_reads, sizeof total_reads);
    number_of(stats, "total_bases", total_bases, sizeof total_bases);
    const char *length = strstr(stats, "\"length\":");
    number_of(length, "min", min, sizeof min);
    number_of(length, "max", max, sizeof max);
    number_of(stats, "gc_content", fraction, sizeof fraction);
    bl_string_free(stats);
    char *rounded = call("round", "[%.17g, 2]", atof(fraction) * 100);
    number_of(rounded, "value", gc, sizeof gc);
    bl_string_free(rounded);
    printf("read directly: %s reads, %s bases, lengths %s to %s, GC %s%%\n", total_reads, total_bases, min, max, gc);
    int same = atoll(reads) == atoll(total_reads) && atoll(bases) == atoll(total_bases) &&
               atoll(shortest) == atoll(min) && atoll(longest) == atoll(max) && atof(gc_text) == atof(gc);
    printf("the same: %s\n", same ? "true" : "false");

    /* Step 6: run samtools on the alignments, and check it too */
    char flags[4096], total[32], mapped[32], proper[32];
    run = call("container_run", "[\"%s\", \"samtools flagstat data/test.paired_end.sorted.bam\"]", samtools);
    text_of(run, "stdout", flags, sizeof flags);
    bl_string_free(run);
    char *bam = call("read_bam", "[\"data/test.paired_end.sorted.bam\"]");
    char *alignments = value_of(bam);
    bl_string_free(bam);
    char *ours = call("flagstat", "[%s]", alignments);
    free(alignments);
    number_of(ours, "total", total, sizeof total);
    number_of(ours, "mapped", mapped, sizeof mapped);
    number_of(ours, "proper_pair", proper, sizeof proper);
    bl_string_free(ours);
    long long in_total = count(flags, " in total"), in_mapped = count(flags, " mapped ("),
              in_pairs = count(flags, " properly paired");
    printf("samtools: %lld reads, %lld mapped, %lld properly paired\n", in_total, in_mapped, in_pairs);
    printf("read directly: %s reads, %s mapped, %s properly paired\n", total, mapped, proper);
    same = in_total == atoll(total) && in_mapped == atoll(mapped) && in_pairs == atoll(proper);
    printf("the same: %s\n", same ? "true" : "false");

    /* Step 7: save what the tools found */
    char *made = call("to_table",
                      "[[{\"tool\":\"seqkit\",\"measure\":\"reads\",\"value\":%s},"
                      "{\"tool\":\"seqkit\",\"measure\":\"bases\",\"value\":%s},"
                      "{\"tool\":\"samtools\",\"measure\":\"reads\",\"value\":%lld},"
                      "{\"tool\":\"samtools\",\"measure\":\"mapped\",\"value\":%lld},"
                      "{\"tool\":\"samtools\",\"measure\":\"properly paired\",\"value\":%lld}]]",
                      reads, bases, in_total, in_mapped, in_pairs);
    char *table = value_of(made);
    bl_string_free(made);
    bl_string_free(call("write_csv", "[%s, \"out/c-tools.csv\"]", table));
    free(table);
    char *saved = call("read_csv", "[\"out/c-tools.csv\"]");
    char *rows = value_of(saved);
    bl_string_free(saved);
    char *n = call("nrow", "[%s]", rows);
    printf("saved %s rows\n", number_of(n, "value", b, sizeof b));
    free(rows);
    bl_string_free(n);

    bl_session_close(bl);
    return 0;
}
