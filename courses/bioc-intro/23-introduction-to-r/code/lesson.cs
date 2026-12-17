// Introduction to R, in C# with BioLang: values, names, functions, vectors, missing
// values, sequences and random numbers, as the course's episode works through them.
// No data file: every value is typed in or drawn at random, as the course does.
using System.Globalization;
using System.Text.Json.Nodes;
using BioLang;

CultureInfo.CurrentCulture = CultureInfo.InvariantCulture;
using var bl = new Session();

// Words joined by spaces; true and false are written as BioLang writes them.
static string Words<T>(IEnumerable<T> xs) =>
    string.Join(" ", xs.Select(x => x switch { bool b => b ? "true" : "false", _ => x?.ToString() }));
static string Low(bool b) => b ? "true" : "false";
static double Sd(double[] xs)
{
    var m = xs.Average();
    return Math.Sqrt(xs.Sum(x => (x - m) * (x - m)) / (xs.Length - 1));
}
static double Median(IEnumerable<int> xs)
{
    var s = xs.Order().ToArray();
    var half = s.Length / 2;
    return s.Length % 2 == 1 ? s[half] : (s[half - 1] + s[half]) / 2.0;
}
static int[] Range(int from, int to, int by = 1) => Enumerable.Range(0, (to - from + by - 1) / by).Select(i => from + i * by).ToArray();
static T[] Repeat<T>(T[] xs, int times) => Enumerable.Repeat(xs, times).SelectMany(x => x).ToArray();

// Do arithmetic.
Console.WriteLine($"3 + 5 = {3 + 5}");
Console.WriteLine($"12 / 7 = {12.0 / 7:F6}");

// Create objects.
double weight_kg = 55;
Console.WriteLine($"weight_kg {weight_kg}, in pounds {2.2 * weight_kg:F1}");
weight_kg = 57.5;
var weight_lb = 2.2 * weight_kg;
Console.WriteLine($"weight_kg {weight_kg:F1}, weight_lb {weight_lb:F1}");
// The course's quiz: which values do mass and age end with?
var mass = 47.5;
var age = 122;
mass = mass * 2.0;
age = age - 20;
var mass_index = mass / age;
Console.WriteLine($"mass {mass:F1} age {age} mass_index {mass_index:F6}");

// Call functions.
Console.WriteLine($"round(3.14159) {(long)Math.Round(3.14159)}");
Console.WriteLine($"round(3.14159, 2) {Math.Round(3.14159, 2)}");

// Make vectors.
int[] weight_g = [50, 60, 65, 82];
string[] molecules = ["dna", "rna", "protein"];
Console.WriteLine($"weight_g {Words(weight_g)} ({weight_g.Length} values)");
Console.WriteLine($"molecules {Words(molecules)} ({molecules.Length} values)");
weight_g = [30, .. weight_g, 90];
Console.WriteLine($"weight_g {Words(weight_g)}");

// See how types mix.
// R turns a vector of mixed values into one type; a C# array of JsonNode keeps each value's own.
// BioLang's typeof() names each value's type once it is in BioLang.
JsonNode[] num_char = [1, 2, 3, "a"];
JsonNode[] num_logical = [1, 2, 3, true, false];
JsonNode[] char_logical = ["a", "b", "c", true];
JsonNode[] tricky = [1, 2, 3, "4"];
foreach (var (name, values) in new[] { ("num_char", num_char), ("num_logical", num_logical), ("char_logical", char_logical), ("tricky", tricky) })
    Console.WriteLine($"{name} types {Words(values.Select(v => bl.Typeof(v)))}");

// Pick values.
// C# counts from 0: R's molecules[2] is molecules[1] here.
molecules = ["dna", "rna", "peptide", "protein"];
Console.WriteLine($"second {molecules[1]}; third and second {Words(new[] { 2, 1 }.Select(i => molecules[i]))}");
Console.WriteLine($"more {Words(new[] { 0, 1, 2, 1, 0, 3 }.Select(i => molecules[i]))}");
IEnumerable<string> Without(int[] drop) => molecules.Where((m, i) => !drop.Contains(i));
Console.WriteLine($"all but the first {Words(Without([0]))}; all but the 1st and 3rd {Words(Without([0, 2]))}");
weight_g = [21, 34, 39, 54, 55];
bool[] keep = [true, false, true, true, false];
Console.WriteLine($"by a mask {Words(weight_g.Where((w, i) => keep[i]))}");
Console.WriteLine($"tests {Words(weight_g.Select(w => w > 50))}");
Console.WriteLine($"above 50 {Words(weight_g.Where(w => w > 50))}");
Console.WriteLine($"below 30 or above 50 {Words(weight_g.Where(w => w < 30 || w > 50))}");
Console.WriteLine($"at least 30 and 21 {weight_g.Count(w => w >= 30 && w == 21)} values");
molecules = ["dna", "rna", "protein", "peptide"];
string[] wanted = ["rna", "dna", "metabolite", "peptide", "glycerol"];
Console.WriteLine($"rna or dna {Words(molecules.Where(m => m == "rna" || m == "dna"))}");
Console.WriteLine($"in the list {Words(molecules.Select(m => wanted.Contains(m)))}");
Console.WriteLine($"those {Words(molecules.Where(m => wanted.Contains(m)))}");

// Compare text.
// Text is compared letter by letter: "four" comes after "five" as "o" comes after "i".
Console.WriteLine($"\"four\" > \"five\" {Low(string.CompareOrdinal("four", "five") > 0)}");

// Name the values.
// R's named vector is a C# dictionary: each value is reached by its name.
var x = new Dictionary<string, int> { ["A"] = 1, ["B"] = 5, ["C"] = 3, ["D"] = 5, ["E"] = 10 };
Console.WriteLine($"names {Words(x.Keys)}");
Console.WriteLine($"A and C {x["A"]} {x["C"]}");

// Handle missing values.
// null is C#'s missing value: leave it out before computing, as na.rm = TRUE does.
int?[] heights = [2, 4, 4, null, 6];
var present = heights.OfType<int>().ToArray();
Console.WriteLine($"mean {present.Average():F1} max {present.Max()} without the missing value");
heights = [63, 69, 60, 65, null, 68, 61, 70, 61, 59, 64, 69, 63, 63, null, 72, 65, 64, 70, 63, 65];
var heights_no_na = heights.OfType<int>().ToArray();
Console.WriteLine($"{heights_no_na.Length} heights, median {Median(heights_no_na):F1}, above 67: {heights_no_na.Count(h => h > 67)}");

// Make sequences.
Console.WriteLine($"three zeros {Words(Repeat([0], 3))}; two false {Words(Repeat([false], 2))}");
Console.WriteLine($"rep(-1, 5) {Words(Repeat([-1], 5))}");
Console.WriteLine($"rep(c(1, 2, 3), 5) {Words(Repeat([1, 2, 3], 5))}");
Console.WriteLine($"each 5 times {Words(new[] { 1, 2, 3 }.SelectMany(v => Repeat([v], 5)))}");
Console.WriteLine($"seq(1, 20, by = 2) {Words(Range(1, 21, 2))}");
Console.WriteLine($"1:5 {Words(Range(1, 6))}");
// R's seq(1, 20, length.out = 3): three numbers spaced evenly from 1 to 20.
Console.WriteLine($"three from 1 to 20 {Words(Range(0, 3).Select(i => (1 + i * (20 - 1) / 2.0).ToString("F1")))}");

// Draw random numbers.
// A seed makes the draws the same every run. BioLang's generator is not R's: the numbers
// differ from the course's, but every language here gets BioLang's.
static JsonArray Numbers(IEnumerable<int> xs) => new(xs.Select(v => (JsonNode)v).ToArray());
static long[] Longs(JsonNode? list) => list!.AsArray().Select(v => v!.GetValue<long>()).ToArray();
bl.SetSeed(123);
var first = Longs(bl.Sample(Numbers(Range(1, 11)), 10));
bl.SetSeed(123);
var again = Longs(bl.Sample(Numbers(Range(1, 11)), 10));
var all = first.Order().SequenceEqual(Range(1, 11).Select(v => (long)v));
Console.WriteLine($"the same seed, the same order: {Low(first.SequenceEqual(again))}; all of 1 to 10: {Low(all)}");
bl.SetSeed(1);
var with_replacement = Enumerable.Range(0, 10).Select(_ => bl.RandomInt(1, 5)).ToArray();
Console.WriteLine($"ten draws from 1 to 5, all in range: {Low(with_replacement.All(v => v >= 1 && v <= 5))}");
bl.SetSeed(1);
var n01 = bl.Rnorm(1000);
var n100 = bl.Rnorm(1000, 100, 5);
double[] Values(JsonArray xs) => xs.Select(v => v!.GetValue<double>()).ToArray();
var (a, b) = (Values(n01), Values(n100));
Console.WriteLine($"N(0, 1) mean {a.Average():F2} sd {Sd(a):F2}; N(100, 5) mean {b.Average():F1} sd {Sd(b):F1}");
bl.SaveSvg(bl.Density(n01.DeepClone(), new JsonObject { ["title"] = "", ["xlab"] = "N(0, 1)", ["theme"] = "base" }), "normal_0_1.svg");
bl.SaveSvg(bl.Density(n100.DeepClone(), new JsonObject { ["title"] = "", ["xlab"] = "N(100, 5)", ["theme"] = "base" }), "normal_100_5.svg");
Console.WriteLine("saved normal_0_1.svg normal_100_5.svg");
