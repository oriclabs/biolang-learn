// Factors and data frames: the course's table of variant calls, read, summed up, cut into
// pieces and sorted, and the spreadsheet that describes the samples.
// Three E. coli samples from a long-term evolution experiment, each called against the
// ancestor's genome. One row per variant of a sample.
using System.Globalization;
using System.Text.Json;
using System.Text.Json.Nodes;
using BioLang;

CultureInfo.CurrentCulture = CultureInfo.InvariantCulture;
using var bl = new Session();

static string Words<T>(IEnumerable<T> xs) => string.Join(" ", xs);
static double Median(IEnumerable<double> xs)
{
    var s = xs.Order().ToArray();
    var half = s.Length / 2;
    return s.Length % 2 == 1 ? s[half] : (s[half - 1] + s[half]) / 2;
}
// Writes rows as CSV: a header, then one line per row.
static void Csv(string file, string[] columns, IEnumerable<object[]> rows) =>
    File.WriteAllText(file, string.Join("", new[] { string.Join(",", columns) }
        .Concat(rows.Select(r => string.Join(",", r))).Select(line => line + "\n")));

// Read the table of variant calls.
var variants = bl.Read("data/combined_tidy_vcf.csv");
var names = variants.Columns;
Console.WriteLine($"dim {variants.RowCount} {names.Count}");
// R's summary() gives each column's smallest, middle, mean and largest value.
foreach (var col in new[] { "POS", "QUAL", "DP" })
{
    var s = variants.Column<double>(col);
    Console.WriteLine($"{col} min {s.Min():F3} median {Median(s):F3} mean {s.Average():F3} max {s.Max():F3}");
}
var rows = Enumerable.Range(0, variants.RowCount).ToArray();
var ids = variants.Column<string>("sample_id");
var refs = variants.Column<string>("REF");
var pos = variants.Column<long>("POS");
var dp = variants.Column<long>("DP");

// Keep four columns.
// R's variants[, c(1:3, 6)] keeps the 1st to 3rd and the 6th column.
var kept = new[] { 0, 1, 2, 5 }.Select(i => names[i]).ToArray();
var subset = new Table(kept, variants.Rows.Select(r => new[] { 0, 1, 2, 5 }.Select(i => r[i]?.DeepClone()).ToArray()));
Console.WriteLine($"subset {Words(subset.Columns)}");
var alt_alleles = subset.Column<string?>("ALT");
Console.WriteLine($"first ALT {Words(alt_alleles.Take(6))}");

// Count the bases the SNPs change to.
// R makes the one-letter ALTs a factor: its levels are the bases, in alphabetical order.
var snps = new[] { "A", "T", "G", "C" }.SelectMany(b => alt_alleles.Where(a => a == b)).Select(a => a!).ToArray();
var levels = snps.Distinct().Order(StringComparer.Ordinal).ToArray();
var counts = levels.Select(b => snps.Count(s => s == b)).ToArray();
Console.WriteLine($"levels {Words(levels)} counts {Words(counts)}");
// plot() of a factor draws one bar for each level.
JsonNode? Bars(IEnumerable<string> order) => bl.Plot(
    new Table(["base", "count"], order.Select(b => new JsonNode?[] { b, counts[Array.IndexOf(levels, b)] })),
    new JsonObject
    {
        ["type"] = "bar", ["x"] = "base", ["y"] = "count", ["width"] = 504, ["height"] = 504,
    });
bl.SaveSvg(Bars(levels), "snps.svg");
// Levels in the order of their counts, from the rarest base to the commonest.
var ordered = Enumerable.Range(0, levels.Length).OrderBy(i => counts[i]).Select(i => levels[i]).ToArray();
bl.SaveSvg(Bars(ordered), "snps_ordered.svg");
Console.WriteLine($"ordered levels {Words(ordered)}");

// Pick values by row and column.
// R counts rows and columns from 1, C# from 0: R's variants[2, 4] is row 1, column 3.
string Cell(int r, int c) => variants.Rows[r][c]?.ToString() ?? "NA";
Console.WriteLine($"[1, 1] {Cell(0, 0)}");
Console.WriteLine($"[2, 4] {Cell(1, 3)}");
Console.WriteLine($"[801, 29] {Cell(800, 28)}");
Console.WriteLine($"first four sample_id {Words(ids.Take(4))}");
var ten = rows.Take(10).Select(i => (Ref: refs[i], Alt: variants.Column<string?>("ALT")[i]));
Console.WriteLine($"first ten REF>ALT {Words(ten.Select(t => $"{t.Ref}>{t.Alt}"))}");
var ref_a = rows.Where(i => refs[i] == "A").ToArray();
Console.WriteLine($"REF A rows {ref_a.Length}, first positions {Words(ref_a.Take(6).Select(i => pos[i]))}");
var SRR2584863_variants = rows.Where(i => ids[i] == "SRR2584863").ToArray();
Console.WriteLine($"SRR2584863 dim {SRR2584863_variants.Length} {names.Count}");

// Change a value's type.
// A list of text stays text until it is turned into numbers; "X" is not a number.
string[] snp_chromosomes_2 = ["3", "11", "X", "6"];
var as_numbers = snp_chromosomes_2.Select(c => double.TryParse(c, out var x) ? x : (double?)null);
Console.WriteLine($"as numbers {Words(as_numbers.Select(x => x is null ? "NA" : ((long)x).ToString()))}");
var snp_positions_2 = new[] { "8762685", "66560624", "67545785", "154039662" }.Select(long.Parse);
Console.WriteLine($"positions as numbers {Words(snp_positions_2)}");
// R's as.numeric() of a factor gives each value's level number, counted from 1.
var codes = snps.Select(s => Array.IndexOf(levels, s) + 1);
Console.WriteLine($"level numbers {Words(codes.Take(6))}");

// Sort the rows.
Console.WriteLine($"max DP {dp.Max()}");
var rising = rows.OrderBy(i => dp[i]);
Console.WriteLine($"lowest DP {Words(rising.Take(6).Select(i => dp[i]))}");
var falling = rows.OrderByDescending(i => dp[i]);
Console.WriteLine($"highest DP {Words(falling.Take(6).Select(i => dp[i]))}");

// Rename a column and save.
var renamed = names.Select(c => c == "sample_id" ? "strain" : c);
Console.WriteLine($"first columns {Words(renamed.Take(3))}");
var alt = variants.Column<string?>("ALT");
Csv("SRR2584863_variants.csv", ["POS", "sample_id", "REF", "ALT", "DP"],
    SRR2584863_variants.Select(i => new object[] { pos[i], ids[i], refs[i], alt[i]!, dp[i] }));

// Read the samples' spreadsheet.
// BioLang reads the workbook, so C# needs no Excel reader of its own.
var Ecoli_metadata = bl.ReadExcel("data/Ecoli_metadata.xlsx");
var meta_names = Ecoli_metadata.Columns;
Console.WriteLine($"metadata dim {Ecoli_metadata.RowCount} {meta_names.Count}");
var cits = Ecoli_metadata.Column<string>("cit");
var cit = cits.Distinct().Order(StringComparer.Ordinal).ToArray();
Console.WriteLine($"cit levels {Words(cit)} counts {Words(cit.Select(c => cits.Count(x => x == c)))}");
Console.WriteLine($"[7, 7] {Ecoli_metadata.Rows[6][6]}");
var genome_size = Ecoli_metadata.Column<double>("genome_size");
Console.WriteLine($"median genome_size {Median(genome_size)}");
var samples = Ecoli_metadata.Column<string>("sample");
var generation = Ecoli_metadata.Column<long>("generation");
Csv("exercise_solution.csv", ["sample_id", "generation", "cit", "genome_size_bp"],
    Enumerable.Range(0, Ecoli_metadata.RowCount).Select(i =>
        new object[] { samples[i], generation[i], cits[i], (long)Math.Round(genome_size[i] * 1000000, MidpointRounding.AwayFromZero) }));
Console.WriteLine("saved SRR2584863_variants.csv exercise_solution.csv snps.svg snps_ordered.svg");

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
