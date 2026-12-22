// Background and metadata: what the course's table says about the clones of the Ara-3
// population of the E. coli long-term evolution experiment, one row a clone, and which three
// of them the course goes on to work with.
using System.Text.Json.Nodes;
using BioLang;

using var bl = new Session();

// Read the metadata.
var meta = bl.Read("data/Ecoli_metadata_composite.csv");

Console.WriteLine($"rows {meta.RowCount} columns {meta.Columns.Count}");
Console.WriteLine($"columns {string.Join(" ", meta.Columns)}");

// How many generations are there?
var generations = meta.Column("generation").GroupBy(g => (int)g!)
    .Select(g => (Generation: g.Key, Clones: g.Count())).OrderBy(g => g.Generation).ToArray();

Console.WriteLine($"generations {generations.Length}, from {generations[0].Generation} to {generations[^1].Generation}");

// How many clones use citrate, and how many are mutators?
var cit = meta.Column("cit").Count(v => v?.ToString() == "plus");
var mutators = meta.Column("mutator").Count(v => v?.ToString() == "plus");

Console.WriteLine($"citrate+ {cit}");
Console.WriteLine($"mutators {mutators}");

// Which three clones does the course work with?
string[] runs = ["SRR2589044", "SRR2584863", "SRR2584866"];
string[] keep = ["run", "strain", "generation", "mutator", "cit", "read_type", "read_length", "sequencing_depth"];
var picked = keep.Select(k => meta.Column(k)).ToArray();
var three = new Table(keep, Enumerable.Range(0, meta.RowCount)
    .Where(i => runs.Contains(picked[0][i]?.ToString()))
    .OrderBy(i => (int)picked[2][i]!)
    .Select(i => picked.Select(column => column[i]?.DeepClone()).ToArray()));

foreach (var m in three.Rows)
    Console.WriteLine($"{m[0]} {m[1]} generation {m[2]} mutator {m[3]} {m[5]} {m[6]} bp depth {m[7]}");

// Save the results.
bl.WriteCsv(new Table(["generation", "clones"], generations.Select(g => new JsonNode?[] { g.Generation, g.Clones })), "generations.csv");

bl.WriteCsv(three, "samples.csv");
// The table that ReadCsv() gives.
static class Tables
{
    public static Table Read(this Session bl, string path)
    {
        var table = bl.ReadCsv(path)!["$table"]!;
        return new Table(table["columns"]!.AsArray().Select(c => c!.GetValue<string>()).ToArray(),
            table["rows"]!.AsArray().Select(r => r!.AsArray().Select(v => v?.DeepClone()).ToArray()));
    }
}
