// Manipulating and analysing data: the RNA-seq table of mouse genes, cut down to the columns
// and rows wanted, summarised by group, pivoted wide and long, and joined to gene descriptions,
// as the course's dplyr and tidyr episode does it.
// Expression of 1,474 genes in 22 samples of mouse cerebellum and spinal cord, after
// influenza infection (Blackmore and others, 2017). One row per gene and sample.
using System.Globalization;
using System.Text.Json;
using System.Text.Json.Nodes;
using BioLang;
using Row = System.Collections.Generic.Dictionary<string, object?>;

CultureInfo.CurrentCulture = CultureInfo.InvariantCulture;
using var bl = new Session();

static string Words<T>(IEnumerable<T> xs, string sep = " ") => string.Join(sep, xs);
static double Num(object? x) => Convert.ToDouble(x);
static double Mean(IEnumerable<double> xs) { var a = xs.ToArray(); return a.Sum() / a.Length; }
static double Median(IEnumerable<double> xs)
{
    var s = xs.Order().ToArray();
    var half = s.Length / 2;
    return s.Length % 2 == 1 ? s[half] : (s[half - 1] + s[half]) / 2;
}
static double[] Expression(IEnumerable<Row> rows) => rows.Select(r => Num(r["expression"])).ToArray();
static List<Row> Pick(IEnumerable<Row> rows, params string[] columns) =>
    rows.Select(r => columns.ToDictionary(c => c, c => r[c])).ToList();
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
// Groups sort as text, byte by byte, as dplyr's group_by() does.
static List<(string Key, List<Row> Rows)> Groups(IEnumerable<Row> rows, Func<Row, string> key) =>
    rows.GroupBy(key).OrderBy(g => g.Key, StringComparer.Ordinal).Select(g => (g.Key, g.ToList())).ToList();
// Largest first; OrderByDescending is stable, so ties keep their order.
static List<Row> LargestFirst(IEnumerable<Row> rows, string column) => rows.OrderByDescending(r => Num(r[column])).ToList();
// pivot_wider: one row per index value, one column per name, both in order of appearance.
static List<Row> Wider(List<Row> rows, string namesFrom, string valuesFrom, string index = "gene")
{
    var names = rows.Select(r => r[namesFrom]!.ToString()!).Distinct().ToList();
    var out_ = new Dictionary<object, Row>();
    var order = new List<Row>();
    foreach (var r in rows)
    {
        if (!out_.TryGetValue(r[index]!, out var w))
        {
            w = new Row { [index] = r[index] };
            foreach (var n in names) w[n] = null;
            out_[r[index]!] = w;
            order.Add(w);
        }
        w[r[namesFrom]!.ToString()!] = r[valuesFrom];
    }
    return order;
}
// pivot_longer: each row's columns in turn, row by row.
static List<Row> Longer(List<Row> rows, string[] columns, string namesTo, string valuesTo) =>
    rows.SelectMany(r => columns.Select(c =>
    {
        var o = r.Where(e => !columns.Contains(e.Key)).ToDictionary(e => e.Key, e => e.Value);
        o[namesTo] = c;
        o[valuesTo] = r[c];
        return o;
    })).ToList();
// An outer join keeps every row of both tables: first the left's, then the right's that found no partner.
static List<Row> OuterJoin(List<Row> left, List<Row> right, string by)
{
    var extra = right[0].Keys.Where(c => c != by).ToList();
    var rows = left.Select(l =>
    {
        var o = new Row(l);
        var match = right.FirstOrDefault(r => Equals(r[by], l[by]));
        foreach (var c in extra) o[c] = match?[c];
        return o;
    }).ToList();
    foreach (var r in right.Where(r => !left.Any(l => Equals(l[by], r[by]))))
    {
        var o = left[0].Keys.ToDictionary(c => c, c => (object?)null);
        foreach (var e in r) o[e.Key] = e.Value;
        rows.Add(o);
    }
    return rows;
}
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

// Read the table.
// BioLang reads the CSV file; C# does the rest.
var table = bl.Read("data/rnaseq.csv");
var names = table.Columns;
var rna = Rows(table);
Console.WriteLine($"rna {rna.Count} rows, {names.Count} columns");

// Pick columns.
Console.WriteLine($"gene, sample, tissue, expression: {new[] { "gene", "sample", "tissue", "expression" }.Length} columns");
Console.WriteLine($"without tissue and organism: {names.Count(n => n != "tissue" && n != "organism")} columns");

// Pick rows.
Console.WriteLine($"male rows {rna.Count(r => (string?)r["sex"] == "Male")}");
Console.WriteLine($"male and not infected {rna.Count(r => (string?)r["sex"] == "Male" && (string?)r["infection"] == "NonInfected")}");
var genes = Pick(rna, "gene", "hsapiens_homolog_associated_gene_name");
var no_human = genes.Where(r => r["hsapiens_homolog_associated_gene_name"] == null).ToList();
Console.WriteLine($"no human gene named {no_human.Count}, named {genes.Count - no_human.Count}");

// Join steps with pipes.
// C# chains LINQ methods with dots, as R's |> and %>% do.
var rna3 = Pick(rna.Where(r => (string?)r["sex"] == "Male"), "gene", "sample", "tissue", "expression");
Console.WriteLine($"rna3 {rna3.Count} rows, {rna3[0].Count} columns");
var high = Pick(rna.Where(r => Num(r["expression"]) > 50000 && (string?)r["sex"] == "Female" && Num(r["time"]) == 0),
    "gene", "sample", "time", "expression", "age");
Console.WriteLine($"above 50000 in females on day 0: {high.Count} rows; genes {Words(high.Select(r => r["gene"]).Distinct())}");

// Make new columns.
var hours = rna.Select(r => new Row { ["time"] = r["time"], ["time_hours"] = (long)r["time"]! * 24 })
    .Select(r => { r["time_mn"] = (long)r["time_hours"]! * 60; return r; }).ToList();
Console.WriteLine($"first row: day {hours[0]["time"]}, {hours[0]["time_hours"]} hours, {hours[0]["time_mn"]} minutes");
var sex_genes = Pick(rna.Select(r => new Row(r) { ["expression"] = Math.Log(Num(r["expression"])) }),
        "gene", "chromosome_name", "phenotype_description", "sample", "expression")
    .Where(r => (string?)r["chromosome_name"] is "X" or "Y")
    .Where(r => r["phenotype_description"] != null)
    .Where(r => Num(r["expression"]) > 5);
Console.WriteLine($"X or Y, described, log expression above 5: {sex_genes.Count()} rows");

// Summarise groups.
// A key made of several columns' values groups the rows by all of them.
var by_gene = Groups(rna, r => $"{r["gene"]}").Select(g => (Gene: g.Key, Mean: Mean(Expression(g.Rows)))).ToList();
Console.WriteLine($"by gene {by_gene.Count} rows; first {by_gene[0].Gene} {by_gene[0].Mean:F2}");
var by_sample = Groups(rna, r => $"{r["sample"]}").Select(g => (Sample: g.Key, Mean: Mean(Expression(g.Rows)))).ToList();
Console.WriteLine($"by sample {by_sample.Count} rows; first {by_sample[0].Sample} {by_sample[0].Mean:F2}");
var by_three = Groups(rna, r => $"{r["gene"]} {r["infection"]} {r["time"]}")
    .Select(g => (Group: g.Key, Mean: Mean(Expression(g.Rows)), Median: Median(Expression(g.Rows)))).ToList();
Console.WriteLine($"by gene, infection and day {by_three.Count} rows; first {by_three[0].Group} mean {by_three[0].Mean:F2} median {by_three[0].Median:F1}");
var dok3 = Groups(rna.Where(r => (string?)r["gene"] == "Dok3"), r => $"{r["time"]}")
    .Select(g => new Row { ["time"] = g.Rows[0]["time"], ["mean"] = Mean(Expression(g.Rows)) }).ToList();
Console.WriteLine($"Dok3 by day {Words(dok3.Select(d => $"{d["time"]}: {Num(d["mean"]):F1}"), ", ")}");
Csv("dok3.csv", ["time", "mean"], dok3);

// Count.
var infection = Groups(rna, r => $"{r["infection"]}");
Console.WriteLine($"by infection {Words(infection.Select(g => $"{g.Key} {g.Rows.Count}"), ", ")}");
var counts = LargestFirst(Groups(rna, r => $"{r["infection"]} {r["time"]}")
    .Select(g => new Row { ["time"] = g.Rows[0]["time"], ["infection"] = g.Rows[0]["infection"], ["n"] = (long)g.Rows.Count }), "n");
Console.WriteLine($"by infection and day {Words(counts.Select(c => $"{c["infection"]} {c["time"]} {c["n"]}"), ", ")}");
Csv("infection_counts.csv", ["time", "infection", "n"], counts);
var per_sample = Groups(rna, r => $"{r["sample"]}").Select(g => g.Rows.Count).Distinct();
Console.WriteLine($"rows per sample {Words(per_sample)}");
var seq_depth = LargestFirst(Groups(rna, r => $"{r["sample"]}")
    .Select(g => new Row { ["sample"] = g.Key, ["seq_depth"] = g.Rows.Sum(r => (long)r["expression"]!) }), "seq_depth");
Console.WriteLine($"deepest {seq_depth[0]["sample"]} {seq_depth[0]["seq_depth"]}, shallowest {seq_depth[21]["sample"]} {seq_depth[21]["seq_depth"]}");
Csv("seq_depth.csv", ["sample", "seq_depth"], seq_depth);
var biotypes = LargestFirst(Groups(rna.Where(r => (string?)r["sample"] == "GSM2545336"), r => $"{r["gene_biotype"]}")
    .Select(g => new Row { ["gene_biotype"] = g.Key, ["n"] = (long)g.Rows.Count }), "n");
Console.WriteLine($"biotypes in GSM2545336 {biotypes.Count}; most {biotypes[0]["gene_biotype"]} {biotypes[0]["n"]}");
Csv("biotypes.csv", ["gene_biotype", "n"], biotypes);
var methylation = Groups(rna.Where(r => (string?)r["phenotype_description"] == "abnormal DNA methylation"), r => $"{r["gene"]} {r["time"]}")
    .Select(g => (Group: g.Key, Mean: Mean(Expression(g.Rows).Select(e => Math.Log(e))))).ToList();
Console.WriteLine($"abnormal DNA methylation genes by day {methylation.Count} rows; first {methylation[0].Group} {methylation[0].Mean:F3}");

// Pivot wider.
// Wider() turns the samples into columns, one row per gene.
var rna_exp = Pick(rna, "gene", "sample", "expression");
var rna_wide = Wider(rna_exp, "sample", "expression");
Console.WriteLine($"rna_wide {rna_wide.Count} rows, {rna_wide[0].Count} columns");
string[] three_genes = ["Asl", "Apod", "Cyp2d22"];
string[] three_samples = ["GSM2545336", "GSM2545337", "GSM2545338"];
var rna_with_missing_values = rna_exp
    .Where(r => three_genes.Contains((string?)r["gene"]))
    .Where(r => three_samples.Contains((string?)r["sample"]))
    .OrderBy(r => (string?)r["sample"], StringComparer.Ordinal)
    .Where(r => !((string?)r["gene"] == "Cyp2d22" && (string?)r["sample"] != "GSM2545338"))
    .ToList();
Console.WriteLine($"with missing values {rna_with_missing_values.Count} rows");
var wide_with_nil = Wider(rna_with_missing_values, "sample", "expression");
var missing = three_samples.Sum(s => wide_with_nil.Count(r => r[s] == null));
Console.WriteLine($"wide {wide_with_nil.Count} rows, {missing} missing");
// values_fill = 0 in R: missing cells become 0.
var filled = wide_with_nil.Select(r => { var o = new Row(r); foreach (var s in three_samples) o[s] ??= 0L; return o; }).ToList();
Console.WriteLine($"Cyp2d22 filled {Words(three_samples.Select(s => filled[2][s]))}");
Csv("wide_filled.csv", ["gene", .. three_samples], filled);

// Pivot longer.
var samples = rna_wide[0].Keys.Where(c => c != "gene").ToArray();
var rna_long = Longer(rna_wide, samples, "sample", "expression");
Console.WriteLine($"rna_long {rna_long.Count} rows, {rna_long[0].Count} columns");
var back = Longer(wide_with_nil, three_samples, "sample", "expression");
Console.WriteLine($"missing values back to long {back.Count} rows, {back.Count(r => r["expression"] == null)} missing");
var rna1 = Wider(Pick(rna, "gene", "mouse", "expression"), "mouse", "expression");
var mice = rna1[0].Keys.Where(c => c != "gene").ToArray();
Console.WriteLine($"rna1 {rna1.Count} rows, {rna1[0].Count} columns; long again {Longer(rna1, mice, "mouse_id", "counts").Count} rows");
var sex_means = Groups(rna.Where(r => (string?)r["chromosome_name"] is "Y" or "X"), r => $"{r["sex"]} {r["chromosome_name"]}")
    .Select(g => new Row { ["sex"] = g.Rows[0]["sex"], ["chromosome_name"] = g.Rows[0]["chromosome_name"], ["mean"] = Mean(Expression(g.Rows)) }).ToList();
var sex_chromosomes = Pick(Wider(sex_means, "sex", "mean", "chromosome_name"), "chromosome_name", "Female", "Male");
Console.WriteLine($"mean on X: female {Num(sex_chromosomes[0]["Female"]):F2} male {Num(sex_chromosomes[0]["Male"]):F2}; " +
    $"on Y: female {Num(sex_chromosomes[1]["Female"]):F2} male {Num(sex_chromosomes[1]["Male"]):F2}");
Csv("sex_chromosomes.csv", ["chromosome_name", "Female", "Male"], sex_chromosomes);
Console.WriteLine($"long again {Longer(sex_chromosomes, ["Female", "Male"], "gender", "mean").Count} rows");

// Compare the times.
var time_means = Groups(rna, r => $"{r["gene"]} {r["time"]}")
    .Select(g => new Row { ["gene"] = g.Rows[0]["gene"], ["time"] = $"time{g.Rows[0]["time"]}", ["mean_exp"] = Mean(Expression(g.Rows)) }).ToList();
var rna_time = Wider(time_means, "time", "mean_exp");
Console.WriteLine($"rna_time {rna_time.Count} rows, columns {Words(rna_time[0].Keys)}");
var fold = rna_time.Select(r => new Row(r)
{
    ["time_8_vs_0"] = Num(r["time8"]) / Num(r["time0"]),
    ["time_8_vs_4"] = Num(r["time8"]) / Num(r["time4"]),
}).ToList();
Console.WriteLine($"{fold[0]["gene"]}: day 8 / day 0 {Num(fold[0]["time_8_vs_0"]):F3}, day 8 / day 4 {Num(fold[0]["time_8_vs_4"]):F3}");
var fold_long = Longer(fold, ["time_8_vs_0", "time_8_vs_4"], "comparisons", "Fold_changes");
Console.WriteLine($"fold changes long {fold_long.Count} rows");
Csv("rna_time.csv", ["gene", "time0", "time4", "time8", "time_8_vs_0", "time_8_vs_4"], fold);

// Join tables.
var rna_mini = rna_exp.Take(10).ToList();
var annot1 = Rows(bl.Read("data/annot1.csv"));
var joined = OuterJoin(rna_mini, annot1, "gene");
Console.WriteLine($"rna_mini joined to annot1 {joined.Count} rows, {joined[0].Count} columns");
Csv("joined.csv", joined[0].Keys, joined);
// annot2 names its gene column external_gene_name: rename it to join on gene.
var annot2 = Rows(bl.Read("data/annot2.csv"))
    .Select(r => r.ToDictionary(e => e.Key == "external_gene_name" ? "gene" : e.Key, e => e.Value)).ToList();
Console.WriteLine($"joined to annot2 {OuterJoin(rna_mini, annot2, "gene").Count} rows");
var annot3 = Rows(bl.Read("data/annot3.csv"));
var joined3 = OuterJoin(rna_mini, annot3, "gene");
var no_sample = joined3.Where(r => r["sample"] == null);
Console.WriteLine($"joined to annot3 {joined3.Count} rows; only in annot3: {Words(no_sample.Select(r => r["gene"]))}");

// Save the table.
Csv("rna_wide.csv", rna_wide[0].Keys, rna_wide);
Console.WriteLine("saved dok3.csv infection_counts.csv seq_depth.csv biotypes.csv wide_filled.csv sex_chromosomes.csv rna_time.csv joined.csv rna_wide.csv");

// The tables that ReadCsv() gives, with their columns as C# values.
static class Tables
{
    public static Table Read(this Session bl, string path)
    {
        var table = bl.ReadCsv(path)!["$table"]!;
        return new Table(table["columns"]!.AsArray().Select(c => c!.GetValue<string>()).ToArray(),
            table["rows"]!.AsArray().Select(r => r!.AsArray().Select(v => v?.DeepClone()).ToArray()));
    }
}
