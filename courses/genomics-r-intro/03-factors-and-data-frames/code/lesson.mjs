// Factors and data frames: the course's table of variant calls, read, summed up, cut into
// pieces and sorted, and the spreadsheet that describes the samples.
// Three E. coli samples from a long-term evolution experiment, each called against the
// ancestor's genome. One row per variant of a sample.
import { writeFileSync } from "node:fs";
import { BioLang } from "biolang";

const bl = await BioLang.create({ write: true });
const words = (xs) => xs.join(" ");
const median = (xs) => {
  const s = [...xs].sort((a, b) => a - b), half = s.length >> 1;
  return s.length % 2 ? s[half] : (s[half - 1] + s[half]) / 2;
};
const csv = (file, columns, rows) =>
  writeFileSync(file, [columns, ...rows.map((r) => columns.map((c) => r[c]))].map((r) => r.join(",")).join("\n") + "\n");

// Read the table of variant calls.
const table = bl.readCsv("data/combined_tidy_vcf.csv");
const names = [...table.columns];
const variants = table.toRows();
console.log(`dim ${variants.length} ${names.length}`);
// R's summary() gives each column's smallest, middle, mean and largest value.
for (const col of ["POS", "QUAL", "DP"]) {
  const s = variants.map((v) => v[col]);
  const mean = s.reduce((a, b) => a + b, 0) / s.length;
  console.log(`${col} min ${Math.min(...s).toFixed(3)} median ${median(s).toFixed(3)} mean ${mean.toFixed(3)} max ${Math.max(...s).toFixed(3)}`);
}

// Keep four columns.
// R's variants[, c(1:3, 6)] keeps the 1st to 3rd and the 6th column.
const kept = [0, 1, 2, 5].map((i) => names[i]);
const subset = variants.map((v) => Object.fromEntries(kept.map((c) => [c, v[c]])));
console.log(`subset ${words(kept)}`);
const alt_alleles = subset.map((v) => v.ALT);
console.log(`first ALT ${words(alt_alleles.slice(0, 6))}`);

// Count the bases the SNPs change to.
// R makes the one-letter ALTs a factor: its levels are the bases, in alphabetical order.
const snps = ["A", "T", "G", "C"].flatMap((b) => alt_alleles.filter((a) => a === b));
const levels = [...new Set(snps)].sort();
const counts = levels.map((b) => snps.filter((s) => s === b).length);
console.log(`levels ${words(levels)} counts ${words(counts)}`);
// plot() of a factor draws one bar for each level.
const bars = (order) => bl.layeredPlot(bl.table(snps.map((s) => ({ ALT: s }))), {
  x: "ALT", x_levels: order, theme: "base", width: 504, height: 504,
  xlabel: "", ylabel: "", legend: false, layers: [{ geom: "bar" }],
});
bl.saveSvg(bars(levels), "snps.svg");
// Levels in the order of their counts, from the rarest base to the commonest.
const ordered = levels.map((b, i) => i).sort((a, b) => counts[a] - counts[b]).map((i) => levels[i]);
bl.saveSvg(bars(ordered), "snps_ordered.svg");
console.log(`ordered levels ${words(ordered)}`);

// Pick values by row and column.
// R counts rows and columns from 1, JavaScript from 0: R's variants[2, 4] is row 1, column 3.
const cell = (r, c) => variants[r][names[c]];
console.log(`[1, 1] ${cell(0, 0)}`);
console.log(`[2, 4] ${cell(1, 3) ?? "NA"}`);
console.log(`[801, 29] ${cell(800, 28)}`);
console.log(`first four sample_id ${words(variants.slice(0, 4).map((v) => v.sample_id))}`);
const ten = variants.slice(0, 10).map((v) => ({ REF: v.REF, ALT: v.ALT }));
console.log(`first ten REF>ALT ${words(ten.map((v) => `${v.REF}>${v.ALT}`))}`);
const ref_a = variants.filter((v) => v.REF === "A");
console.log(`REF A rows ${ref_a.length}, first positions ${words(ref_a.slice(0, 6).map((v) => v.POS))}`);
const SRR2584863_variants = variants.filter((v) => v.sample_id === "SRR2584863");
console.log(`SRR2584863 dim ${SRR2584863_variants.length} ${names.length}`);

// Change a value's type.
// A list of text stays text until it is turned into numbers; "X" is not a number.
const snp_chromosomes_2 = ["3", "11", "X", "6"];
const as_numbers = snp_chromosomes_2.map((c) => (Number.isNaN(Number(c)) ? null : Number(c)));
console.log(`as numbers ${words(as_numbers.map((x) => x ?? "NA"))}`);
const snp_positions_2 = ["8762685", "66560624", "67545785", "154039662"].map((p) => parseInt(p, 10));
console.log(`positions as numbers ${words(snp_positions_2)}`);
// R's as.numeric() of a factor gives each value's level number, counted from 1.
const codes = snps.map((s) => levels.indexOf(s) + 1);
console.log(`level numbers ${words(codes.slice(0, 6))}`);

// Sort the rows.
console.log(`max DP ${Math.max(...variants.map((v) => v.DP))}`);
const rising = [...variants].sort((a, b) => a.DP - b.DP);
console.log(`lowest DP ${words(rising.slice(0, 6).map((v) => v.DP))}`);
const falling = [...variants].sort((a, b) => b.DP - a.DP);
console.log(`highest DP ${words(falling.slice(0, 6).map((v) => v.DP))}`);

// Rename a column and save.
const renamed = names.map((c) => (c === "sample_id" ? "strain" : c));
console.log(`first columns ${words(renamed.slice(0, 3))}`);
csv("SRR2584863_variants.csv", ["POS", "sample_id", "REF", "ALT", "DP"], SRR2584863_variants);

// Read the samples' spreadsheet.
// BioLang reads the workbook, so JavaScript needs no Excel reader of its own.
const workbook = bl.readExcel("data/Ecoli_metadata.xlsx");
const meta_names = [...workbook.columns];
const Ecoli_metadata = workbook.toRows();
console.log(`metadata dim ${Ecoli_metadata.length} ${meta_names.length}`);
const cit = [...new Set(Ecoli_metadata.map((m) => m.cit))].sort();
console.log(`cit levels ${words(cit)} counts ${words(cit.map((c) => Ecoli_metadata.filter((m) => m.cit === c).length))}`);
console.log(`[7, 7] ${Ecoli_metadata[6][meta_names[6]]}`);
console.log(`median genome_size ${median(Ecoli_metadata.map((m) => m.genome_size))}`);
const solution = Ecoli_metadata.map((m) => ({
  sample_id: m.sample, generation: m.generation, cit: m.cit, genome_size_bp: Math.round(m.genome_size * 1000000),
}));
csv("exercise_solution.csv", ["sample_id", "generation", "cit", "genome_size_bp"], solution);
console.log("saved SRR2584863_variants.csv exercise_solution.csv snps.svg snps_ordered.svg");
