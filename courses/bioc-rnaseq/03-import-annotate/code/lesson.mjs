// Importing and annotating the data: read counts of mouse cerebellum, the samples and the
// genes read from three files, checked against each other and kept together, as the course
// builds its SummarizedExperiment; then genes kept by type and looked up by their Entrez ID.
// Study GSE96870 (Blackmore and others, 2017): 22 samples, female and male mice, before and
// 4 and 8 days after influenza infection.
import { writeFileSync } from "node:fs";
import { BioLang } from "biolang";

const bl = await BioLang.create({ write: true, network: true });
const words = (xs, sep = " ") => xs.join(sep);
const sum = (xs) => xs.reduce((a, b) => a + b, 0);
const mean = (xs) => sum(xs) / xs.length;
const median = (xs) => {
  const s = [...xs].sort((a, b) => a - b), half = s.length >> 1;
  return s.length % 2 ? s[half] : (s[half - 1] + s[half]) / 2;
};
// R's quantile, type 7.
const quantile = (xs, p) => {
  const s = [...xs].sort((a, b) => a - b), h = (s.length - 1) * p, lo = Math.floor(h);
  return s[lo] + (h - lo) * (s[Math.min(lo + 1, s.length - 1)] - s[lo]);
};
const bytes = (a, b) => (a < b ? -1 : a > b ? 1 : 0);
const sameList = (a, b) => a.length === b.length && a.every((x, i) => x === b[i]);
const cellText = (v) => {
  const s = v === null || v === undefined ? "" : String(v);
  return /[",\n]/.test(s) ? `"${s.replaceAll('"', '""')}"` : s;
};
const csv = (file, columns, rows) =>
  writeFileSync(file, [columns, ...rows.map((r) => columns.map((c) => r[c]))].map((r) => r.map(cellText).join(",")).join("\n") + "\n");

// Read the counts.
// One row per gene, one column per sample. BioLang reads the files; JavaScript holds them. A
// table this large stays in BioLang as a handle; toRows() copies its rows over.
const counts = bl.readCsv("data/GSE96870_counts_cerebellum.csv").toRows();
const count_samples = Object.keys(counts[0]).filter((c) => c !== "gene");
console.log(`counts ${counts.length} genes x ${count_samples.length} samples`);

// Read the sample information.
let coldata = bl.readCsv("data/GSE96870_coldata_cerebellum.csv").toRows();
console.log(`coldata ${coldata.length} samples x ${Object.keys(coldata[0]).length - 1} columns`);

// Read the gene information.
// Where each gene lies, its Entrez ID, product and kind (gbkey).
const rowranges = bl.readTsv("data/GSE96870_rowranges.tsv").toRows();
console.log(`rowranges ${rowranges.length} genes x ${Object.keys(rowranges[0]).length - 1} columns`);
const tally = new Map();
for (const g of rowranges) tally.set(g.gbkey, (tally.get(g.gbkey) ?? 0) + 1);
const kinds = [...tally].sort(([a], [b]) => bytes(a, b)).map(([gbkey, genes]) => ({ gbkey, genes }));
console.log(`kinds of gene: ${words(kinds.map((k) => `${k.gbkey} ${k.genes}`), ", ")}`);

// Check that the names match.
// The samples of the counts must be the samples of coldata, in the same order; the genes of
// the counts the genes of rowranges.
const geneNames = (rows) => rows.map((r) => r.gene);
console.log(`samples in the same order: ${sameList(count_samples, coldata.map((s) => s.sample))}`);
console.log(`genes in the same order: ${sameList(geneNames(counts), geneNames(rowranges))}`);
// If they were not, this puts coldata in the counts' order.
coldata = count_samples.map((s) => coldata.find((r) => r.sample === s));
console.log(`samples in the same order now: ${sameList(count_samples, coldata.map((s) => s.sample))}`);

// Put them together.
// Like SummarizedExperiment(), refuse parts that do not belong together.
const make_se = (assay, row_data, col_data) => {
  const samples = Object.keys(assay[0]).filter((c) => c !== "gene");
  if (!sameList(samples, col_data.map((s) => s.sample))) {
    throw new Error(`the samples of the counts (${samples.length}) are not the samples of colData (${col_data.length})`);
  }
  if (!sameList(geneNames(assay), geneNames(row_data))) {
    throw new Error("the genes of the counts are not the genes of rowRanges, in order");
  }
  return { assay, row_data, col_data };
};
let se = make_se(counts, rowranges, coldata);
console.log(`se ${se.assay.length} genes x ${se.col_data.length} samples`);
// Too few samples, or the genes in another order, are refused.
const refused = (parts) => {
  try {
    return make_se(...parts);
  } catch (e) {
    return `refused: ${e.message}`;
  }
};
console.log(refused([counts, rowranges, coldata.slice(0, 3)]));
const moved = [...rowranges.slice(1), rowranges[0]];
console.log(refused([counts, moved, coldata]));

// Look inside.
console.log(`first gene ${se.assay[0].gene}: ${words(count_samples.slice(0, 6).map((s) => String(se.assay[0][s])))}`);
// Better sample names, of sex, day and mouse, and groups in the course's order.
const groups = ["Female_Day0", "Male_Day0", "Female_Day4", "Male_Day4", "Female_Day8", "Male_Day8"];
// Array.prototype.sort is stable, so samples of one group keep their order.
const col_data = se.col_data
  .map((s) => ({ ...s, Label: `${s.sex}_${s.time}_${s.mouse}`, Group: `${s.sex}_${s.time}` }))
  .sort((a, b) => groups.indexOf(a.Group) - groups.indexOf(b.Group));
se = { ...se, col_data, assay: se.assay.map((g) => Object.fromEntries(["gene", ...col_data.map((s) => s.sample)].map((c) => [c, g[c]]))) };
console.log(`labels in order: ${words(se.col_data.map((s) => s.Label))}`);

// Answer the course's questions.
// How many samples are infected; the mean count of the first 500 genes in the infected and
// the other samples; how many female samples are infected and from day 8.
const infected = se.col_data.filter((s) => s.infection === "InfluenzaA");
const others = se.col_data.filter((s) => s.infection === "NonInfected");
console.log(`InfluenzaA ${infected.length}, NonInfected ${others.length}`);
const first500 = se.assay.slice(0, 500);
const row_means = (samples) => first500.map((g) => mean(samples.map((s) => g[s])));
const f2 = (x) => x.toFixed(2);
const summary_of = (v) =>
  `min ${f2(Math.min(...v))} q1 ${f2(quantile(v, 0.25))} median ${f2(median(v))} mean ${f2(mean(v))} q3 ${f2(quantile(v, 0.75))} max ${f2(Math.max(...v))}`;
const means_infected = row_means(infected.map((s) => s.sample));
const means_noninfected = row_means(others.map((s) => s.sample));
console.log(`infected: ${summary_of(means_infected)}`);
console.log(`not infected: ${summary_of(means_noninfected)}`);
console.log(`female, infected, day 8: ${se.col_data.filter((s) => s.sex === "Female" && s.infection === "InfluenzaA" && s.time === "Day8").length}`);

// Keep the mRNA genes.
const keep = se.row_data.flatMap((g, i) => (g.gbkey === "mRNA" ? [i] : []));
console.log(`mRNA genes ${keep.length} x ${se.col_data.length} samples`);

// Look up genes.
// org.Mm.eg.db's mapIds() gives a gene's symbol from its Entrez ID; the course's gene table
// has both, so it answers the same.
const symbol = rowranges.filter((g) => String(g.ENTREZID) === "497097").map((g) => g.gene);
console.log(`Entrez 497097 is ${words(symbol)}`);
// The other names of the first six human genes of the hgu95av2 chip, from NCBI Gene: the first,
// the last and all of them, as mapIds() gives them with multiVals first, last and list.
const keys = ["10", "100", "1000", "10000", "100008586", "10001"];
// The annotation package lists a gene's other names in byte order, then its symbol.
const aliases = bl.ncbiSummary(keys, "gene").map((g) => ({
  id: g.uid,
  names: [...g.otheraliases.split(", ").filter((a) => a !== "").sort(bytes), g.name],
}));
for (const g of aliases) console.log(`  ${g.id}: first ${g.names[0]}, last ${g.names[g.names.length - 1]}, all ${words(g.names)}`);

// Save the results.
csv("samples.csv", ["sample", "Label", "Group", "sex", "time", "infection", "mouse"], se.col_data);
csv("gene_types.csv", ["gbkey", "genes"], kinds);
console.log("saved samples.csv gene_types.csv");
