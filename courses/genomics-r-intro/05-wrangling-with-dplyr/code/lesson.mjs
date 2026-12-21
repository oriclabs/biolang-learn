// Data wrangling: the course's table of variant calls, cut down to the columns and rows a
// question needs, given new columns, counted and summed up by sample, and reshaped.
// Three E. coli samples from a long-term evolution experiment, each called against the
// ancestor's genome. One row per variant of a sample.
import { writeFileSync } from "node:fs";
import { BioLang } from "biolang";

const bl = await BioLang.create();
const words = (xs, sep = " ") => xs.join(sep);
const pick = (rows, columns) => rows.map((r) => Object.fromEntries(columns.map((c) => [c, r[c]])));
const mean = (xs) => xs.reduce((a, b) => a + b, 0) / xs.length;
const median = (xs) => {
  const s = [...xs].sort((a, b) => a - b), half = s.length >> 1;
  return s.length % 2 ? s[half] : (s[half - 1] + s[half]) / 2;
};
const csv = (file, columns, rows) =>
  writeFileSync(file, [columns, ...rows.map((r) => columns.map((c) => r[c]))].map((r) => r.join(",")).join("\n") + "\n");

// Read the table.
// BioLang reads the CSV file; JavaScript does the wrangling.
const table = bl.readCsv("data/combined_tidy_vcf.csv");
const names = [...table.columns];
const variants = table.toRows();
console.log(`rows ${variants.length} columns ${names.length}`);
console.log(`columns ${words(names)}`);

// Pick columns.
const four = ["sample_id", "REF", "ALT", "DP"];
console.log(`four columns ${words(four)}`);
console.log(`without CHROM ${names.filter((n) => n !== "CHROM").length}`);
// dplyr's ends_with() and contains() ignore case: so does this test.
const ends_b = names.filter((n) => n.toUpperCase().endsWith("B"));
console.log(`ending in B ${words(ends_b)}`);
const with_i = ["POS", ...names.filter((n) => n.toLowerCase().includes("i") && n !== "Indiv" && n !== "FILTER")];
console.log(`POS and the columns with an i ${words(with_i)}`);

// Pick rows.
const first = variants.filter((v) => v.sample_id === "SRR2584863");
const count = (rows, test) => rows.filter(test).length;
console.log(`SRR2584863 ${first.length}`);
console.log(`REF T or G ${count(variants, (v) => ["T", "G"].includes(v.REF))}`);
console.log(`indels ${count(variants, (v) => v.INDEL)}`);
console.log(`IDV given ${count(variants, (v) => v.IDV !== null)}`);
console.log(`QUAL >= 100 ${count(variants, (v) => v.QUAL >= 100)}`);
console.log(`SRR2584863 with QUAL >= 100 ${count(first, (v) => v.QUAL >= 100)}`);
console.log(`SRR2584863 with MQ >= 50 or QUAL >= 100 ${count(first, (v) => v.MQ >= 50 || v.QUAL >= 100)}`);
console.log(`SNPs from 1 to 2 Mb with QUAL > 200 ${count(variants, (v) => v.POS >= 1e6 && v.POS <= 2e6 && v.QUAL > 200 && !v.INDEL)}`);

// Chain the steps with pipes.
// JavaScript chains array methods with dots where dplyr uses %>%.
const SRR2584863_variants = pick(variants.filter((v) => v.sample_id === "SRR2584863"), ["REF", "ALT", "DP"]);
console.log(`SRR2584863 rows ${SRR2584863_variants.length} columns ${words(Object.keys(SRR2584863_variants[0]))}`);
// dplyr's slice(1:6) is rows 0 to 5 here; slice(10:25) is rows 9 to 24.
console.log(`first six DP ${words(SRR2584863_variants.slice(0, 6).map((v) => v.DP))}`);
console.log(`rows 10 to 25 DP ${words(SRR2584863_variants.slice(9, 25).map((v) => v.DP))}`);
const deep = pick(variants.filter((v) => v.sample_id === "SRR2584863" && v.DP >= 10).slice(4, 11), ["sample_id", "DP", "REF", "ALT", "POS"]);
console.log(`deep rows 5 to 11 positions ${words(deep.map((v) => v.POS))}`);

// Add a column.
// QUAL is PHRED-scaled: the chance that the site does not vary is 10^(-QUAL/10).
const sure = pick(variants.map((v) => ({ ...v, POLPROB: 1 - 10 ** (0 - v.QUAL / 10) })), ["sample_id", "POS", "QUAL", "POLPROB"]);
const least = [...sure].sort((a, b) => a.POLPROB - b.POLPROB)[0];
console.log(`columns ${words(Object.keys(sure[0]))}; least sure QUAL ${least.QUAL} POLPROB ${least.POLPROB.toFixed(4)}`);

// Count and sum up groups.
const groups = (rows, key) => {
  const found = new Map();
  for (const r of rows) {
    const k = key(r);
    if (!found.has(k)) found.set(k, []);
    found.get(k).push(r);
  }
  return [...found].sort(([a], [b]) => (String(a) < String(b) ? -1 : String(a) > String(b) ? 1 : 0));
};
const per_sample = groups(variants, (v) => v.sample_id);
console.log(`per sample ${words(per_sample.map(([k, rows]) => `${k} ${rows.length}`), ", ")}`);
const indel_counts = groups(variants, (v) => v.INDEL);
console.log(`INDEL ${words(indel_counts.map(([k, rows]) => `${k} ${rows.length}`), ", ")}`);
const depth = per_sample.map(([id, rows]) => {
  const dp = rows.map((v) => v.DP);
  return { sample_id: id, mean_DP: mean(dp), median_DP: median(dp), min_DP: Math.min(...dp), max_DP: Math.max(...dp) };
});
for (const s of depth) console.log(`${s.sample_id} mean ${s.mean_DP.toFixed(2)} median ${s.median_DP.toFixed(1)} min ${s.min_DP} max ${s.max_DP}`);
csv("depth.csv", ["sample_id", "mean_DP", "median_DP", "min_DP", "max_DP"], depth);

// Reshape the table between long and wide.
// A group for each sample and chromosome: the key joins the two, and each group's rows give them back.
const long = groups(variants, (v) => `${v.sample_id} ${v.CHROM}`).map(([, rows]) => ({
  sample_id: rows[0].sample_id, CHROM: rows[0].CHROM, mean_DP: mean(rows.map((v) => v.DP)),
}));
const samples = ["SRR2584863", "SRR2584866", "SRR2589044"];
const variants_wide = [...new Set(long.map((r) => r.CHROM))].map((CHROM) => ({
  CHROM, ...Object.fromEntries(samples.map((s) => [s, long.find((r) => r.CHROM === CHROM && r.sample_id === s)?.mean_DP ?? null])),
}));
console.log(`wide ${words(Object.keys(variants_wide[0]))}`);
csv("variants_wide.csv", ["CHROM", ...samples], variants_wide);
const back = variants_wide.flatMap((w) => samples.map((s) => ({ CHROM: w.CHROM, sample_id: s, mean_DP: w[s] })));
console.log(`long again ${back.length} rows: ${words(back.map((r) => `${r.sample_id} ${r.mean_DP.toFixed(2)}`), ", ")}`);
console.log("saved depth.csv variants_wide.csv");
