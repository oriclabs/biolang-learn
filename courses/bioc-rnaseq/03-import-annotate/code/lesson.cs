// Importing and annotating the data: read counts of mouse cerebellum, the samples and the
// genes read from three files, checked against each other and kept together, as the course
// builds its SummarizedExperiment; then genes kept by type and looked up by their Entrez ID.
// Study GSE96870 (Blackmore and others, 2017): 22 samples, female and male mice, before and
// 4 and 8 days after influenza infection.
using System.Globalization;
using System.Text.Json;
using System.Text.Json.Nodes;
using BioLang;
using Row = System.Collections.Generic.Dictionary<string, object?>;

CultureInfo.CurrentCulture = CultureInfo.InvariantCulture;
using var bl = new Session();

static string Words<T>(IEnumerable<T> xs, string sep = " ") => string.Join(sep, xs);
static string Lower(bool b) => b ? "true" : "false";
static double Num(object? x) => Convert.ToDouble(x);
static double Mean(IEnumerable<double> xs) { var a = xs.ToArray(); return a.Sum() / a.Length; }
static double Median(IEnumerable<double> xs)
{
    var s = xs.Order().ToArray();
    var half = s.Length / 2;
    return s.Length % 2 == 1 ? s[half] : (s[half - 1] + s[half]) / 2;
}
// R's quantile, type 7.
static double Quantile(IEnumerable<double> xs, double p)
{
    var s = xs.Order().ToArray();
    var h = (s.Length - 1) * p;
    var lo = (int)Math.Floor(h);
    return s[lo] + (h - lo) * (s[Math.Min(lo + 1, s.Length - 1)] - s[lo]);
}
// A table's rows as dictionaries of plain values: text, whole numbers (long), fractions (double), or null.
static List<Row> Rows(Table t) => t.Rows.Select(r => t.Columns.Select((c, i) => (c, v: Plain(r[i]))).ToDictionary(p => p.c, p => p.v)).ToList();
static object? Plain(JsonNode? v) => v?.GetValueKind() switch
{
    null => null,
    JsonValueKind.String => v.GetValue<string>(),
    JsonValueKind.True => true,
    JsonValueKind.False => false,
    JsonValueKind.Number when v.ToJsonString() is var n && n.IndexOfAny(['.', 'e', 'E']) < 0 => long.Parse(n),
    JsonValueKind.Number => double.Parse(v.ToJsonString()),
    _ => v.ToJsonString(),
};
static List<string> GeneNames(IEnumerable<Row> rows) => rows.Select(r => (string)r["gene"]!).ToList();
static List<string> SampleNames(IEnumerable<Row> rows) => rows.Select(r => (string)r["sample"]!).ToList();
static string CellText(object? v)
{
    var s = v switch { null => "", double d => d.ToString("R"), _ => v.ToString()! };
    return s.IndexOfAny([',', '"', '\n']) >= 0 ? $"\"{s.Replace("\"", "\"\"")}\"" : s;
}
// Writes rows as CSV: a header, then one line per row; a missing value is left empty.
static void Csv(string file, IEnumerable<string> columns, List<Row> rows)
{
    var cols = columns.ToArray();
    File.WriteAllText(file, string.Concat(new[] { string.Join(",", cols) }
        .Concat(rows.Select(r => string.Join(",", cols.Select(c => CellText(r[c]))))).Select(line => line + "\n")));
}
// Like SummarizedExperiment(), refuse parts that do not belong together.
static Se MakeSe(List<Row> assay, List<string> assayColumns, List<Row> rowData, List<Row> colData)
{
    var samples = assayColumns.Where(c => c != "gene").ToList();
    if (!samples.SequenceEqual(SampleNames(colData)))
    {
        throw new InvalidOperationException($"the samples of the counts ({samples.Count}) are not the samples of colData ({colData.Count})");
    }
    if (!GeneNames(assay).SequenceEqual(GeneNames(rowData)))
    {
        throw new InvalidOperationException("the genes of the counts are not the genes of rowRanges, in order");
    }
    return new Se(assay, assayColumns, rowData, colData);
}
static string Refused(Func<Se> make)
{
    try
    {
        make();
        return "made";
    }
    catch (InvalidOperationException e)
    {
        return $"refused: {e.Message}";
    }
}

// Read the counts.
// One row per gene, one column per sample. BioLang reads the files; C# holds them.
var countsTable = bl.ToTable(bl.ReadCsv("data/GSE96870_counts_cerebellum.csv"));
var counts = Rows(countsTable);
var count_samples = countsTable.Columns.Where(c => c != "gene").ToList();
Console.WriteLine($"counts {counts.Count} genes x {count_samples.Count} samples");

// Read the sample information.
var coldataTable = bl.ToTable(bl.ReadCsv("data/GSE96870_coldata_cerebellum.csv"));
var coldata = Rows(coldataTable);
Console.WriteLine($"coldata {coldata.Count} samples x {coldataTable.Columns.Count - 1} columns");

// Read the gene information.
// Where each gene lies, its Entrez ID, product and kind (gbkey).
var rowrangesTable = bl.ReadTsv("data/GSE96870_rowranges.tsv");
var rowranges = Rows(rowrangesTable);
Console.WriteLine($"rowranges {rowranges.Count} genes x {rowrangesTable.Columns.Count - 1} columns");
var kinds = rowranges.GroupBy(g => (string)g["gbkey"]!).OrderBy(k => k.Key, StringComparer.Ordinal)
    .Select(k => new Row { ["gbkey"] = k.Key, ["genes"] = (long)k.Count() }).ToList();
Console.WriteLine($"kinds of gene: {Words(kinds.Select(k => $"{k["gbkey"]} {k["genes"]}"), ", ")}");

// Check that the names match.
// The samples of the counts must be the samples of coldata, in the same order; the genes of
// the counts the genes of rowranges.
Console.WriteLine($"samples in the same order: {Lower(count_samples.SequenceEqual(SampleNames(coldata)))}");
Console.WriteLine($"genes in the same order: {Lower(GeneNames(counts).SequenceEqual(GeneNames(rowranges)))}");
// If they were not, this puts coldata in the counts' order.
coldata = count_samples.Select(s => coldata.First(r => (string)r["sample"]! == s)).ToList();
Console.WriteLine($"samples in the same order now: {Lower(count_samples.SequenceEqual(SampleNames(coldata)))}");

// Put them together.
var se = MakeSe(counts, countsTable.Columns.ToList(), rowranges, coldata);
Console.WriteLine($"se {se.Assay.Count} genes x {se.ColData.Count} samples");
// Too few samples, or the genes in another order, are refused.
Console.WriteLine(Refused(() => MakeSe(counts, countsTable.Columns.ToList(), rowranges, coldata.Take(3).ToList())));
var moved = rowranges.Skip(1).Append(rowranges[0]).ToList();
Console.WriteLine(Refused(() => MakeSe(counts, countsTable.Columns.ToList(), moved, coldata)));

// Look inside.
Console.WriteLine($"first gene {se.Assay[0]["gene"]}: {Words(count_samples.Take(6).Select(s => $"{se.Assay[0][s]}"))}");
// Better sample names, of sex, day and mouse, and groups in the course's order.
string[] groups = ["Female_Day0", "Male_Day0", "Female_Day4", "Male_Day4", "Female_Day8", "Male_Day8"];
// OrderBy is stable, so samples of one group keep their order.
var col_data = se.ColData
    .Select(s => new Row(s) { ["Label"] = $"{s["sex"]}_{s["time"]}_{s["mouse"]}", ["Group"] = $"{s["sex"]}_{s["time"]}" })
    .OrderBy(s => Array.IndexOf(groups, (string)s["Group"]!))
    .ToList();
List<string> assayColumns = ["gene", .. SampleNames(col_data)];
se = new Se(se.Assay.Select(g => assayColumns.ToDictionary(c => c, c => g[c])).ToList(), assayColumns, se.RowData, col_data);
Console.WriteLine($"labels in order: {Words(se.ColData.Select(s => s["Label"]))}");

// Answer the course's questions.
// How many samples are infected; the mean count of the first 500 genes in the infected and
// the other samples; how many female samples are infected and from day 8.
var infected = se.ColData.Where(s => (string?)s["infection"] == "InfluenzaA").ToList();
var others = se.ColData.Where(s => (string?)s["infection"] == "NonInfected").ToList();
Console.WriteLine($"InfluenzaA {infected.Count}, NonInfected {others.Count}");
var first500 = se.Assay.Take(500).ToList();
List<double> RowMeans(List<string> samples) => first500.Select(g => Mean(samples.Select(s => Num(g[s])))).ToList();
static string SummaryOf(List<double> v) =>
    $"min {v.Min():F2} q1 {Quantile(v, 0.25):F2} median {Median(v):F2} mean {Mean(v):F2} q3 {Quantile(v, 0.75):F2} max {v.Max():F2}";
var means_infected = RowMeans(SampleNames(infected));
var means_noninfected = RowMeans(SampleNames(others));
Console.WriteLine($"infected: {SummaryOf(means_infected)}");
Console.WriteLine($"not infected: {SummaryOf(means_noninfected)}");
Console.WriteLine($"female, infected, day 8: {se.ColData.Count(s => (string?)s["sex"] == "Female" && (string?)s["infection"] == "InfluenzaA" && (string?)s["time"] == "Day8")}");

// Keep the mRNA genes.
var keep = Enumerable.Range(0, se.RowData.Count).Where(i => (string?)se.RowData[i]["gbkey"] == "mRNA").ToList();
Console.WriteLine($"mRNA genes {keep.Count} x {se.ColData.Count} samples");

// Look up genes.
// org.Mm.eg.db's mapIds() gives a gene's symbol from its Entrez ID; the course's gene table
// has both, so it answers the same.
var symbol = rowranges.Where(g => $"{g["ENTREZID"]}" == "497097").Select(g => g["gene"]);
Console.WriteLine($"Entrez 497097 is {Words(symbol)}");
// The other names of the first six human genes of the hgu95av2 chip, from NCBI Gene: the first,
// the last and all of them, as mapIds() gives them with multiVals first, last and list.
string[] keys = ["10", "100", "1000", "10000", "100008586", "10001"];
// The annotation package lists a gene's other names in byte order, then its symbol.
var aliases = bl.NcbiSummary(new JsonArray(keys.Select(k => (JsonNode?)k).ToArray()), "gene")
    .Select(g => (
        Id: $"{Plain(g!["uid"])}",
        Names: g!["otheraliases"]!.GetValue<string>().Split(", ").Where(a => a != "").Order(StringComparer.Ordinal)
            .Append(g!["name"]!.GetValue<string>()).ToList()))
    .ToList();
foreach (var g in aliases)
{
    Console.WriteLine($"  {g.Id}: first {g.Names[0]}, last {g.Names[^1]}, all {Words(g.Names)}");
}

// Save the results.
Csv("samples.csv", ["sample", "Label", "Group", "sex", "time", "infection", "mouse"], se.ColData);
Csv("gene_types.csv", ["gbkey", "genes"], kinds);
Console.WriteLine("saved samples.csv gene_types.csv");

// The experiment: counts, genes and samples kept together.
record Se(List<Row> Assay, List<string> AssayColumns, List<Row> RowData, List<Row> ColData);
