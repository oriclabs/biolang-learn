// BioContainers: run seqkit and samtools from your program, each in its own container, and check what they say
// against BioLang reading the same files, from C#. Needs Docker (or Podman, Singularity or Apptainer).
using System.Globalization;
using System.Text.Json.Nodes;
using BioLang;

using var bl = new Session();
string Text(double x) => x.ToString(CultureInfo.InvariantCulture);

// Step 1: find a container runtime
var runtime = bl.ContainerAvailable();
if (runtime["runtime"] is null)
{
    Console.Error.WriteLine("No container runtime found: install Docker, Podman, Singularity or Apptainer, and start it.");
    return 1;
}
Console.WriteLine($"runtime: {runtime["runtime"]}");

// Step 2: find the tools, and the versions this tutorial uses
var pinned = new Dictionary<string, string> { ["seqkit"] = "2.14.0--hb192632_0", ["samtools"] = "1.25--h9dcdb79_0" };
foreach (var (name, version) in pinned)
{
    var info = bl.BiocontainersInfo(name);
    var listed = bl.BiocontainersVersions(name).Select(v => (string)v!["version"]!).ToList();
    // The description is Markdown; its line starting "> " says what the tool does.
    var what = ((string)info["description"]!).Split('\n').First(line => line.StartsWith("> "));
    Console.WriteLine($"{info["name"]}: {what[2..]}");
    Console.WriteLine($"  version {version}: {(listed.Contains(version) ? "listed" : "missing")}");
}

// Step 3: pull the images
var seqkit = (string)bl.ToolPull("seqkit", pinned["seqkit"])["image"]!;
var samtools = (string)bl.ToolPull("samtools", pinned["samtools"])["image"]!;
Console.WriteLine(seqkit);
Console.WriteLine(samtools);

// Step 4: run seqkit on the reads
var run = bl.ContainerRun(seqkit, "seqkit stats -T -a data/test_1.fastq.gz");
var lines = ((string)run["stdout"]!).Trim().Split('\n');
var field = lines[0].Split('\t').Zip(lines[1].Split('\t')).ToDictionary(p => p.First, p => p.Second);
Console.WriteLine($"seqkit: {field["num_seqs"]} reads, {field["sum_len"]} bases, lengths {field["min_len"]} to {field["max_len"]}, GC {field["GC(%)"]}%");

// Step 5: check it against BioLang
var stats = bl.ReadStats("data/test_1.fastq.gz");
var length = stats["length"]!;
var gc = Math.Round((double)stats["gc_content"]! * 100, 2, MidpointRounding.AwayFromZero);
Console.WriteLine($"read directly: {stats["total_reads"]} reads, {stats["total_bases"]} bases, lengths {length["min"]} to {length["max"]}, GC {Text(gc)}%");
var same = long.Parse(field["num_seqs"]) == (long)stats["total_reads"]! && long.Parse(field["sum_len"]) == (long)stats["total_bases"]!
    && long.Parse(field["min_len"]) == (long)length["min"]! && long.Parse(field["max_len"]) == (long)length["max"]!
    && double.Parse(field["GC(%)"], CultureInfo.InvariantCulture) == gc;
Console.WriteLine($"the same: {same.ToString().ToLower()}");

// Step 6: run samtools on the alignments, and check it too
var flags = ((string)bl.ContainerRun(samtools, "samtools flagstat data/test.paired_end.sorted.bam")["stdout"]!).Split('\n');
long Count(string what) => long.Parse(flags.First(line => line.Contains(what)).Split(' ')[0]);
var ours = bl.Flagstat(bl.ReadBam("data/test.paired_end.sorted.bam"));
Console.WriteLine($"samtools: {Count(" in total")} reads, {Count(" mapped (")} mapped, {Count(" properly paired")} properly paired");
Console.WriteLine($"read directly: {ours["total"]} reads, {ours["mapped"]} mapped, {ours["proper_pair"]} properly paired");
same = Count(" in total") == (long)ours["total"]! && Count(" mapped (") == (long)ours["mapped"]!
    && Count(" properly paired") == (long)ours["proper_pair"]!;
Console.WriteLine($"the same: {same.ToString().ToLower()}");

// Step 7: save what the tools found
JsonObject Row(string tool, string measure, long value) => new() { ["tool"] = tool, ["measure"] = measure, ["value"] = value };
var table = bl.ToTable(new JsonArray(
    Row("seqkit", "reads", long.Parse(field["num_seqs"])),
    Row("seqkit", "bases", long.Parse(field["sum_len"])),
    Row("samtools", "reads", Count(" in total")),
    Row("samtools", "mapped", Count(" mapped (")),
    Row("samtools", "properly paired", Count(" properly paired"))));
bl.WriteCsv(table, "out/dotnet-tools.csv");
Console.WriteLine($"saved {bl.Nrow(bl.ReadCsv("out/dotnet-tools.csv"))} rows");
return 0;
