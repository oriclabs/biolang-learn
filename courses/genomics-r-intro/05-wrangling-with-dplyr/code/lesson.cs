// Data wrangling: the course's table of variant calls, cut down to the columns and rows a
// question needs, given new columns, counted and summed up by sample, and reshaped.
// Three E. coli samples from a long-term evolution experiment, each called against the
// ancestor's genome. One row per variant of a sample.
using System.Globalization;
using System.Text.Json;
using BioLang;

CultureInfo.CurrentCulture = CultureInfo.InvariantCulture;
using var bl = new Session();

static string Words<T>(IEnumerable<T> xs, string sep = " ") => string.Join(sep, xs);
static double Median(IEnumerable<double> xs)
{
    var s = xs.Order().ToArray();
    var half = s.Length / 2;
    return s.Length % 2 == 1 ? s[half] : (s[half - 1] + s[half]) / 2;
}
// Writes rows as CSV: a header, then one line per row.
static void Csv(string file, string[] columns, IEnumerable<object?[]> rows) =>
    File.WriteAllText(file, string.Concat(new[] { string.Join(",", columns) }
        .Concat(rows.Select(r => string.Join(",", r))).Select(line => line + "\n")));

// Read the table.
// BioLang reads the CSV file; C# does the wrangling.
var variants = bl.Read("data/combined_tidy_vcf.csv");
var names = variants.Columns;
Console.WriteLine($"rows {variants.RowCount} columns {names.Count}");
Console.WriteLine($"columns {Words(names)}");
var rows = Enumerable.Range(0, variants.RowCount).ToArray();
var ids = variants.Column<string>("sample_id");
var chrom = variants.Column<string>("CHROM");
var pos = variants.Column<long>("POS");
var refs = variants.Column<string>("REF");
var qual = variants.Column<double>("QUAL");
var indel = variants.Column<bool>("INDEL");
var idv = variants.Column<double?>("IDV");
var dp = variants.Column<long>("DP");
var mq = variants.Column<double>("MQ");

// Pick columns.
string[] four = ["sample_id", "REF", "ALT", "DP"];
Console.WriteLine($"four columns {Words(four)}");
Console.WriteLine($"without CHROM {names.Count(n => n != "CHROM")}");
// dplyr's ends_with() and contains() ignore case: so does this test.
var ends_b = names.Where(n => n.ToUpperInvariant().EndsWith('B'));
Console.WriteLine($"ending in B {Words(ends_b)}");
var with_i = new[] { "POS" }.Concat(names.Where(n => n.ToLowerInvariant().Contains('i') && n != "Indiv" && n != "FILTER"));
Console.WriteLine($"POS and the columns with an i {Words(with_i)}");

// Pick rows.
var first = rows.Where(i => ids[i] == "SRR2584863").ToArray();
Console.WriteLine($"SRR2584863 {first.Length}");
Console.WriteLine($"REF T or G {rows.Count(i => refs[i] is "T" or "G")}");
Console.WriteLine($"indels {rows.Count(i => indel[i])}");
Console.WriteLine($"IDV given {rows.Count(i => idv[i] != null)}");
Console.WriteLine($"QUAL >= 100 {rows.Count(i => qual[i] >= 100)}");
Console.WriteLine($"SRR2584863 with QUAL >= 100 {first.Count(i => qual[i] >= 100)}");
Console.WriteLine($"SRR2584863 with MQ >= 50 or QUAL >= 100 {first.Count(i => mq[i] >= 50 || qual[i] >= 100)}");
Console.WriteLine($"SNPs from 1 to 2 Mb with QUAL > 200 {rows.Count(i => pos[i] >= 1e6 && pos[i] <= 2e6 && qual[i] > 200 && !indel[i])}");

// Chain the steps with pipes.
// C# chains LINQ methods with dots where dplyr uses %>%.
var SRR2584863_variants = rows.Where(i => ids[i] == "SRR2584863").ToArray();
string[] chained = ["REF", "ALT", "DP"];
Console.WriteLine($"SRR2584863 rows {SRR2584863_variants.Length} columns {Words(chained)}");
// dplyr's slice(1:6) is rows 0 to 5 here; slice(10:25) is rows 9 to 24.
Console.WriteLine($"first six DP {Words(SRR2584863_variants[0..6].Select(i => dp[i]))}");
Console.WriteLine($"rows 10 to 25 DP {Words(SRR2584863_variants[9..25].Select(i => dp[i]))}");
var deep = rows.Where(i => ids[i] == "SRR2584863" && dp[i] >= 10).Skip(4).Take(7);
Console.WriteLine($"deep rows 5 to 11 positions {Words(deep.Select(i => pos[i]))}");

// Add a column.
// QUAL is PHRED-scaled: the chance that the site does not vary is 10^(-QUAL/10).
var polprob = rows.Select(i => 1 - Math.Pow(10, 0 - qual[i] / 10)).ToArray();
string[] sure = ["sample_id", "POS", "QUAL", "POLPROB"];
var least = rows.MinBy(i => polprob[i]);
Console.WriteLine($"columns {Words(sure)}; least sure QUAL {qual[least]} POLPROB {polprob[least]:F4}");

// Count and sum up groups.
var per_sample = rows.GroupBy(i => ids[i]).OrderBy(g => g.Key, StringComparer.Ordinal).ToArray();
Console.WriteLine($"per sample {Words(per_sample.Select(g => $"{g.Key} {g.Count()}"), ", ")}");
var indel_counts = rows.GroupBy(i => indel[i] ? "true" : "false").OrderBy(g => g.Key, StringComparer.Ordinal);
Console.WriteLine($"INDEL {Words(indel_counts.Select(g => $"{g.Key} {g.Count()}"), ", ")}");
var depth = per_sample.Select(g =>
{
    var d = g.Select(i => (double)dp[i]).ToArray();
    return (Id: g.Key, Mean: d.Average(), Median: Median(d), Min: (long)d.Min(), Max: (long)d.Max());
}).ToArray();
foreach (var s in depth) Console.WriteLine($"{s.Id} mean {s.Mean:F2} median {s.Median:F1} min {s.Min} max {s.Max}");
Csv("depth.csv", ["sample_id", "mean_DP", "median_DP", "min_DP", "max_DP"],
    depth.Select(s => new object?[] { s.Id, s.Mean.ToString("R"), s.Median.ToString("R"), s.Min, s.Max }));

// Reshape the table between long and wide.
// A group for each sample and chromosome: the key joins the two, and each group's rows give them back.
var longer = rows.GroupBy(i => $"{ids[i]} {chrom[i]}").OrderBy(g => g.Key, StringComparer.Ordinal)
    .Select(g => (Sample: ids[g.First()], Chrom: chrom[g.First()], Mean: g.Select(i => (double)dp[i]).Average())).ToArray();
string[] samples = ["SRR2584863", "SRR2584866", "SRR2589044"];
var variants_wide = longer.Select(r => r.Chrom).Distinct()
    .Select(c => (Chrom: c, Means: samples.Select(s => longer.Where(r => r.Chrom == c && r.Sample == s).Select(r => (double?)r.Mean).FirstOrDefault()).ToArray()))
    .ToArray();
Console.WriteLine($"wide {Words(new[] { "CHROM" }.Concat(samples))}");
Csv("variants_wide.csv", ["CHROM", .. samples],
    variants_wide.Select(w => new object?[] { w.Chrom }.Concat(w.Means.Select(m => (object?)m?.ToString("R"))).ToArray()));
var back = variants_wide.SelectMany(w => samples.Select((s, k) => (Chrom: w.Chrom, Sample: s, Mean: w.Means[k]))).ToArray();
Console.WriteLine($"long again {back.Length} rows: {Words(back.Select(r => $"{r.Sample} {r.Mean:F2}"), ", ")}");
Console.WriteLine("saved depth.csv variants_wide.csv");

// The tables that ReadCsv() gives, with their columns as C# values.
static class Tables
{
    public static Table Read(this Session bl, string path)
    {
        var table = bl.ReadCsv(path)!["$table"]!;
        return new Table(table["columns"]!.AsArray().Select(c => c!.GetValue<string>()).ToArray(),
            table["rows"]!.AsArray().Select(r => r!.AsArray().Select(v => v?.DeepClone()).ToArray()));
    }

    // A missing value is null, which only a type like string? or double? can hold.
    public static T[] Column<T>(this Table table, string name) => table.Column(name)
        .Select(v => v is null && default(T) is not null ? throw new InvalidDataException($"{name} has missing values") : v.Deserialize<T>()!).ToArray();
}
