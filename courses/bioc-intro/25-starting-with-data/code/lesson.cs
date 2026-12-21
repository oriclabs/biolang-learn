// Starting with data: an RNA-seq table of mouse genes, read and looked at, then factors,
// tables of mixed types, matrices, dates and lists, as the course's episode works through them.
// Expression of 1,474 genes in 22 samples of mouse cerebellum and spinal cord, after
// influenza infection (Blackmore and others, 2017). One row per gene and sample.
using System.Globalization;
using System.Text.Json.Nodes;
using BioLang;

CultureInfo.CurrentCulture = CultureInfo.InvariantCulture;
using var bl = new Session();

static string Words<T>(IEnumerable<T> xs) => string.Join(" ", xs);
static int[] Range(int from, int to) => Enumerable.Range(from, to - from).ToArray();
static double Median(IEnumerable<int> xs)
{
    var s = xs.Order().ToArray();
    var half = s.Length / 2;
    return s.Length % 2 == 1 ? s[half] : (s[half - 1] + s[half]) / 2.0;
}
// Writes rows as CSV: a header, then one line per row.
static void Csv(string file, string[] columns, IEnumerable<object?[]> rows) =>
    File.WriteAllText(file, string.Concat(new[] { string.Join(",", columns) }
        .Concat(rows.Select(r => string.Join(",", r))).Select(line => line + "\n")));

// Read the table.
// BioLang reads the CSV file; C# reads its rows and columns.
var rna = bl.ToTable(bl.ReadCsv("data/rnaseq.csv"));
var names = rna.Columns;
Console.WriteLine($"dim {rna.RowCount} {names.Count}");
var gene = rna.Column<string>("gene");
var sample = rna.Column<string>("sample");
Console.WriteLine($"first genes {Words(gene.Take(6))}");

// Look at its columns.
Console.WriteLine($"columns {Words(names)}");
Console.WriteLine($"{gene.Distinct().Count()} genes, {sample.Distinct().Count()} samples");

// Pick rows and columns.
// R counts rows and columns from 1, C# from 0: R's rna[1, 6] is row 0, column 5.
string? Cell(int r, int c) => rna.Rows[r][c]?.ToString();
Console.WriteLine($"[1, 1] {Cell(0, 0)}; [1, 6] {Cell(0, 5)}");
Console.WriteLine($"first three of column 7 {Words(Range(0, 3).Select(r => Cell(r, 6)))}");
var n_rows = rna.RowCount;
string Row_text(int r) => $"{Cell(r, 0)} {Cell(r, 1)} {Cell(r, 2)}";
Console.WriteLine($"row 200 {Row_text(199)}");
Console.WriteLine($"last row {Row_text(n_rows - 1)}");
// R's rna[n_rows / 2, ] takes row 16214: R drops the half of 16214.5.
Console.WriteLine($"middle row {Row_text(n_rows / 2 - 1)}");
var rna_head = Range(0, 6);
Console.WriteLine($"without the first column {names.Skip(1).Count()} columns; head {rna_head.Length} rows");
string[] head_columns = ["gene", "sample", "expression", "sex", "infection", "time"];
var head_index = head_columns.Select(c => names.ToList().IndexOf(c)).ToArray();
Csv("rna_head.csv", head_columns, rna_head.Select(r => head_index.Select(c => (object?)Cell(r, c)).ToArray()));

// Make factors.
// R's factor keeps categories with a fixed order of levels; here a list of levels does.
string[] sex = ["male", "female", "female", "male", "female"];
var levels = sex.Distinct().Order(StringComparer.Ordinal).ToArray();
Console.WriteLine($"levels {Words(levels)} ({levels.Length})");
levels = ["male", "female"];
Console.WriteLine($"counts {string.Join(", ", levels.Select(l => $"{l} {sex.Count(s => s == l)}"))}");
JsonNode? Bars(IEnumerable<string> values, IEnumerable<string> order) => bl.LayeredPlot(
    new Table(["sex"], values.Select(s => new JsonNode?[] { s })),
    new JsonObject
    {
        ["x"] = "sex", ["x_levels"] = new JsonArray(order.Select(l => (JsonNode)l).ToArray()), ["theme"] = "base",
        ["width"] = 504, ["height"] = 504, ["xlabel"] = "", ["ylabel"] = "", ["legend"] = false,
        ["layers"] = new JsonArray(new JsonObject { ["geom"] = "bar" }),
    });
bl.SaveSvg(Bars(sex, levels), "sex.svg");
// New names for the levels: male becomes M, female F.
var renamed = sex.Select(s => s == "male" ? "M" : "F").ToArray();
Console.WriteLine($"renamed {Words(renamed)}");
bl.SaveSvg(Bars(renamed, ["M", "F"]), "sex_mf.svg");

// Mix types in a table.
// BioLang's typeof() names each value's type once it is in BioLang.
var country_climate = new
{
    country = new[] { "Canada", "Panama", "South Africa", "Australia" },
    climate = new[] { "cold", "hot", "temperate", "hot/temperate" },
    temperature = new[] { "10", "30", "18", "15" },
    northern_hemisphere = new[] { "TRUE", "TRUE", "FALSE", "FALSE" },
    has_kangaroo = new[] { 0, 0, 0, 1 },
};
Console.WriteLine($"country_climate {country_climate.country.Length} rows; temperature is {bl.Typeof(country_climate.temperature[0])}, has_kangaroo is {bl.Typeof(country_climate.has_kangaroo[0])}");

// Make a matrix.
// R fills matrix(1:9, ncol = 3) column by column: 1, 2, 3 go down the first column.
var m = new int[3, 3];
foreach (var r in Range(0, 3)) foreach (var c in Range(0, 3)) m[r, c] = 1 + r + 3 * c;
Console.WriteLine($"matrix rows {string.Join(" / ", Range(0, 3).Select(r => Words(Range(0, 3).Select(c => m[r, c]))))}");
bl.SetSeed(123);
var draws = bl.Rnorm(3000).Select(v => v!.GetValue<double>()).ToArray();
var big = new double[1000, 3];
foreach (var r in Range(0, 1000)) foreach (var c in Range(0, 3)) big[r, c] = draws[r + 1000 * c];
Console.WriteLine($"random matrix {big.GetLength(0)} {big.GetLength(1)}");

// Work with dates.
// lubridate's ymd() reads year-month-day text; dmy() day-month-year. A date here is a DateOnly.
static DateOnly Ymd(string text) { var p = text.Split('-').Select(int.Parse).ToArray(); return new DateOnly(p[0], p[1], p[2]); }
static DateOnly Dmy(string text) { var p = text.Split('-').Select(int.Parse).ToArray(); return new DateOnly(p[2], p[1], p[0]); }
static string Iso(DateOnly d) => d.ToString("yyyy-MM-dd");
Console.WriteLine($"my_date {Iso(Ymd("2015-01-01"))}");
int[][] x = [
    [1996, 2, 24, 4], [1992, 3, 8, 5], [1987, 3, 1, 1], [1986, 10, 5, 9], [2000, 1, 8, 3],
    [1990, 8, 17, 8], [2002, 3, 13, 10], [1994, 4, 10, 2], [1997, 5, 11, 6], [1985, 5, 24, 7],
];
var pasted = x.Select(r => $"{r[0]}-{r[1]}-{r[2]}").ToArray();
Console.WriteLine($"pasted {Words(pasted)}");
var date = pasted.Select(p => Iso(Ymd(p))).ToArray();
Console.WriteLine($"dates {Words(date)}");
var sorted_dates = date.Order(StringComparer.Ordinal).ToArray();
// The median date lies halfway between the 5th and 6th: count the days from the earliest.
var earliest = Ymd(sorted_dates[0]);
var days = sorted_dates.Select(d => Ymd(d).DayNumber - earliest.DayNumber);
var middle = Iso(earliest.AddDays((int)Math.Floor(Median(days))));
Console.WriteLine($"earliest {sorted_dates[0]} median {middle} latest {sorted_dates[9]}");
var from_dmy = x.Select(r => Iso(Dmy($"{r[2]}-{r[1]}-{r[0]}")));
Console.WriteLine($"day first gives the same {(from_dmy.SequenceEqual(date) ? "true" : "false")}");
Csv("dates.csv", ["year", "month", "day", "value", "date"], x.Select((r, i) => new object?[] { r[0], r[1], r[2], r[3], date[i] }));

// Keep different things in a list.
// A list can hold values of any kind: numbers, letters, a table and another list.
var letters = Range(0, 26).Select(i => ((char)(97 + i)).ToString()).ToArray();
var l = new List<object> { Range(1, 11), letters, x, new[] { 1, 2, 3 } };
Console.WriteLine($"list of {l.Count}; first {Words((int[])l[0])}; letters {((string[])l[1]).Length}; table rows {((int[][])l[2]).Length}");

// Save the table.
string[] my_columns = ["gene", "sample", "expression"];
Csv("my_rna.csv", my_columns, Range(0, 6).Select(r => my_columns.Select(c => (object?)Cell(r, names.ToList().IndexOf(c))).ToArray()));
Console.WriteLine("saved rna_head.csv dates.csv my_rna.csv sex.svg sex_mf.svg");
