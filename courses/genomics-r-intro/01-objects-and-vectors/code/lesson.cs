// Objects, types and vectors: the first steps of the course, in C# with BioLang.
// No data file: every value is typed in, as the course does.
using System.Globalization;
using BioLang;

CultureInfo.CurrentCulture = CultureInfo.InvariantCulture;
using var bl = new Session();

// Words joined by spaces; a missing value is NA, and true and false are written as BioLang writes them.
static string Words<T>(IEnumerable<T> xs) =>
    string.Join(" ", xs.Select(x => x switch { null => "NA", bool b => b ? "true" : "false", _ => x.ToString() }));

// Create objects.
// `var` gives a value a name. The course writes `first_value <- 1`.
var first_value = 1;
var human_chr_number = 23;
var gene_name = "pten";
var ensemble_url = "ftp://ftp.ensemblgenomes.org/pub/bacteria/release-39/fasta/bacteria_5_collection/escherichia_coli_b_str_rel606/";
// C# warns of a name that is never used: these two are not used again.
_ = (first_value, ensemble_url);
var human_diploid_chr_num = 2 * human_chr_number;
Console.WriteLine($"human_diploid_chr_num {human_diploid_chr_num}");
// A name can be given a new value; the old one is gone.
gene_name = "tp53";
Console.WriteLine($"gene_name {gene_name}");

// Find the type of an object.
// BioLang's typeof() names the type each value has once it is in BioLang.
var chromosome_name = "chr02";
var od_600_value = 0.47;
var chr_position = "1001701";
var spock = true;
Console.WriteLine($"types {bl.Typeof(chromosome_name)} {bl.Typeof(od_600_value)} {bl.Typeof(chr_position)} {bl.Typeof(spock)}");

// Do arithmetic.
var golden = (1 + Math.Pow(5, 0.5)) / 2;
Console.WriteLine($"golden ratio {golden:F6}");
Console.WriteLine($"human_chr_number times 2 {human_chr_number * 2}");
Console.WriteLine($"rounded {Math.Round((1 + Math.Sqrt(5)) / 2, 3, MidpointRounding.AwayFromZero)}");

// Make vectors.
// R's vector is a C# list: [ ... ] instead of c( ... ).
List<string?> snp_genes = ["OXTR", "ACTN3", "AR", "OPRM1"];
Console.WriteLine($"snp_genes {snp_genes.Count}: {Words(snp_genes)}");
List<string> snps = ["rs53576", "rs1815739", "rs6152", "rs1799971"];
List<string> snp_chromosomes = ["3", "11", "X", "6"];
List<long> snp_positions = [8762685, 66560624, 67545785, 154039662];

// Pick values by their position.
// C# counts from 0, R from 1: R's snps[3] is snps[2] here.
Console.WriteLine($"third {snps[2]}");
Console.WriteLine($"first to third {Words(snps.GetRange(0, 3))}");
Console.WriteLine($"first, third and fourth {Words(new[] { 0, 2, 3 }.Select(i => snps[i]))}");

// Add and remove values.
snp_genes = [.. snp_genes, "CYP1A1", "APOA5"];
Console.WriteLine($"added {Words(snp_genes)}");
// R's snp_genes[-6] leaves out the sixth value.
snp_genes = snp_genes.GetRange(0, 5);
Console.WriteLine($"removed {Words(snp_genes)}");
// R fills the gap with NA when it puts a value at position 7: C#'s missing value is null.
snp_genes = [.. snp_genes, null, "APOA5"];
Console.WriteLine($"with a gap {Words(snp_genes)}");

// Pick values by a test.
Console.WriteLine($"above 100 Mb {Words(snp_positions.Where(p => p > 100000000))}");
Console.WriteLine($"tests {Words(snp_positions.Select(p => p > 100000000))}");
var above = Enumerable.Range(0, snp_positions.Count).Where(i => snp_positions[i] > 100000000);
Console.WriteLine($"position of those {Words(above.Select(i => i + 1))} (counted from 1, as R does)");
var snp_marker_cutoff = 100000000;
Console.WriteLine($"above the cutoff {Words(snp_positions.Where(p => p > snp_marker_cutoff))}");

// Find missing values and members.
Console.WriteLine($"missing {Words(snp_genes.Select(g => g == null))}");
Console.WriteLine($"in snp_genes {Words(new[] { "ACTN3", "APOA5", "actn3" }.Select(g => snp_genes.Contains(g)))}");

// Grow the vectors together.
snps = [.. snps, "rs662799"];
snp_chromosomes = [.. snp_chromosomes, "11"];
snp_positions = [.. snp_positions, 116792991];
Console.WriteLine($"snps {Words(snps)}");
Console.WriteLine($"snp_chromosomes {Words(snp_chromosomes)}");
Console.WriteLine($"snp_positions {Words(snp_positions)}");
snp_genes = [.. snp_genes.Where((g, i) => i != 4), null, null];
Console.WriteLine($"snp_genes {Words(snp_genes)}");
// R turns a mix of text and numbers into text; a C# list of objects keeps each value's type.
List<object?> combined = [snp_genes[0], snps[0], snp_chromosomes[0], snp_positions[0]];
Console.WriteLine($"combined {Words(combined)}");

// Keep related vectors together.
// R's named list is a C# anonymous object: each field is reached by its name.
var snp_data = new { genes = snp_genes, refference_snp = snps, chromosome = snp_chromosomes, position = snp_positions };
Console.WriteLine($"position {Words(snp_data.position)}");
Console.WriteLine($"first position {snp_data.position[0]}");
