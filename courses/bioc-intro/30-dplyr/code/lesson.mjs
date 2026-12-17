// Manipulating and analysing data: the RNA-seq table of mouse genes, cut down to the columns
// and rows wanted, summarised by group, pivoted wide and long, and joined to gene descriptions,
// as the course's dplyr and tidyr episode does it.
// Expression of 1,474 genes in 22 samples of mouse cerebellum and spinal cord, after
// influenza infection (Blackmore and others, 2017). One row per gene and sample.
import { writeFileSync } from "node:fs";
import { BioLang } from "biolang";

const bl = await BioLang.create({ write: true });
const words = (xs, sep = " ") => xs.join(sep);
const sum = (xs) => xs.reduce((a, b) => a + b, 0);
const mean = (xs) => sum(xs) / xs.length;
const median = (xs) => {
  const s = [...xs].sort((a, b) => a - b), half = s.length >> 1;
  return s.length % 2 ? s[half] : (s[half - 1] + s[half]) / 2;
};
const unique = (xs) => [...new Set(xs)];
const pick = (rows, columns) => rows.map((r) => Object.fromEntries(columns.map((c) => [c, r[c]])));
const bytes = (a, b) => (a < b ? -1 : a > b ? 1 : 0);
// Groups sort as text, byte by byte, as dplyr's group_by() does: [key, rows] pairs.
const groups = (rows, key) => {
  const found = new Map();
  for (const r of rows) {
    const k = String(key(r));
    if (!found.has(k)) found.set(k, []);
    found.get(k).push(r);
  }
  return [...found].sort(([a], [b]) => bytes(a, b));
};
// Largest first; Array.prototype.sort is stable, so ties keep their order.
const largestFirst = (rows, column) => [...rows].sort((a, b) => b[column] - a[column]);
// pivot_wider: one row per index value, one column per name, both in order of appearance.
const wider = (rows, names_from, values_from, index = "gene") => {
  const out = new Map(), names = unique(rows.map((r) => r[names_from]));
  for (const r of rows) {
    if (!out.has(r[index])) out.set(r[index], { [index]: r[index], ...Object.fromEntries(names.map((n) => [n, null])) });
    out.get(r[index])[r[names_from]] = r[values_from];
  }
  return [...out.values()];
};
// pivot_longer: each row's columns in turn, row by row.
const longer = (rows, columns, names_to, values_to) => rows.flatMap((r) => {
  const keep = Object.fromEntries(Object.entries(r).filter(([c]) => !columns.includes(c)));
  return columns.map((c) => ({ ...keep, [names_to]: c, [values_to]: r[c] }));
});
const cellText = (v) => {
  const s = v === null || v === undefined ? "" : String(v);
  return /[",\n]/.test(s) ? `"${s.replaceAll('"', '""')}"` : s;
};
const csv = (file, columns, rows) =>
  writeFileSync(file, [columns, ...rows.map((r) => columns.map((c) => r[c]))].map((r) => r.map(cellText).join(",")).join("\n") + "\n");

// Read the table.
// BioLang reads the CSV file; JavaScript does the rest. A table this large stays in BioLang as a
// handle; toRows() copies its rows over.
const rna = bl.readCsv("data/rnaseq.csv").toRows();
const names = Object.keys(rna[0]);
console.log(`rna ${rna.length} rows, ${names.length} columns`);

// Pick columns.
console.log(`gene, sample, tissue, expression: ${["gene", "sample", "tissue", "expression"].length} columns`);
console.log(`without tissue and organism: ${names.filter((n) => n !== "tissue" && n !== "organism").length} columns`);

// Pick rows.
console.log(`male rows ${rna.filter((r) => r.sex === "Male").length}`);
console.log(`male and not infected ${rna.filter((r) => r.sex === "Male" && r.infection === "NonInfected").length}`);
const genes = pick(rna, ["gene", "hsapiens_homolog_associated_gene_name"]);
const no_human = genes.filter((r) => r.hsapiens_homolog_associated_gene_name === null);
console.log(`no human gene named ${no_human.length}, named ${genes.length - no_human.length}`);

// Join steps with pipes.
// JavaScript chains array methods with dots, as R's |> and %>% do.
const rna3 = pick(rna.filter((r) => r.sex === "Male"), ["gene", "sample", "tissue", "expression"]);
console.log(`rna3 ${rna3.length} rows, ${Object.keys(rna3[0]).length} columns`);
const high = pick(rna.filter((r) => r.expression > 50000 && r.sex === "Female" && r.time === 0), ["gene", "sample", "time", "expression", "age"]);
console.log(`above 50000 in females on day 0: ${high.length} rows; genes ${words(unique(high.map((r) => r.gene)))}`);

// Make new columns.
const hours = rna.map((r) => ({ time: r.time, time_hours: r.time * 24 })).map((r) => ({ ...r, time_mn: r.time_hours * 60 }));
console.log(`first row: day ${hours[0].time}, ${hours[0].time_hours} hours, ${hours[0].time_mn} minutes`);
const sex_genes = pick(rna.map((r) => ({ ...r, expression: Math.log(r.expression) })), ["gene", "chromosome_name", "phenotype_description", "sample", "expression"])
  .filter((r) => r.chromosome_name === "X" || r.chromosome_name === "Y")
  .filter((r) => r.phenotype_description !== null)
  .filter((r) => r.expression > 5);
console.log(`X or Y, described, log expression above 5: ${sex_genes.length} rows`);

// Summarise groups.
// A key made of several columns' values groups the rows by all of them.
const expression = (rows) => rows.map((r) => r.expression);
const by_gene = groups(rna, (r) => r.gene).map(([gene, rows]) => ({ gene, mean_expression: mean(expression(rows)) }));
console.log(`by gene ${by_gene.length} rows; first ${by_gene[0].gene} ${by_gene[0].mean_expression.toFixed(2)}`);
const by_sample = groups(rna, (r) => r.sample).map(([sample, rows]) => ({ sample, mean_expression: mean(expression(rows)) }));
console.log(`by sample ${by_sample.length} rows; first ${by_sample[0].sample} ${by_sample[0].mean_expression.toFixed(2)}`);
const by_three = groups(rna, (r) => `${r.gene} ${r.infection} ${r.time}`)
  .map(([group, rows]) => ({ group, mean_expression: mean(expression(rows)), median_expression: median(expression(rows)) }));
console.log(`by gene, infection and day ${by_three.length} rows; first ${by_three[0].group} mean ${by_three[0].mean_expression.toFixed(2)} median ${by_three[0].median_expression.toFixed(1)}`);
const dok3 = groups(rna.filter((r) => r.gene === "Dok3"), (r) => r.time).map(([, rows]) => ({ time: rows[0].time, mean: mean(expression(rows)) }));
console.log(`Dok3 by day ${words(dok3.map((d) => `${d.time}: ${d.mean.toFixed(1)}`), ", ")}`);
csv("dok3.csv", ["time", "mean"], dok3);

// Count.
const infection = groups(rna, (r) => r.infection);
console.log(`by infection ${words(infection.map(([key, rows]) => `${key} ${rows.length}`), ", ")}`);
const counts = largestFirst(groups(rna, (r) => `${r.infection} ${r.time}`)
  .map(([, rows]) => ({ time: rows[0].time, infection: rows[0].infection, n: rows.length })), "n");
console.log(`by infection and day ${words(counts.map((c) => `${c.infection} ${c.time} ${c.n}`), ", ")}`);
csv("infection_counts.csv", ["time", "infection", "n"], counts);
const per_sample = unique(groups(rna, (r) => r.sample).map(([, rows]) => rows.length));
console.log(`rows per sample ${words(per_sample)}`);
const seq_depth = largestFirst(groups(rna, (r) => r.sample).map(([sample, rows]) => ({ sample, seq_depth: sum(expression(rows)) })), "seq_depth");
console.log(`deepest ${seq_depth[0].sample} ${seq_depth[0].seq_depth}, shallowest ${seq_depth[21].sample} ${seq_depth[21].seq_depth}`);
csv("seq_depth.csv", ["sample", "seq_depth"], seq_depth);
const biotypes = largestFirst(groups(rna.filter((r) => r.sample === "GSM2545336"), (r) => r.gene_biotype)
  .map(([gene_biotype, rows]) => ({ gene_biotype, n: rows.length })), "n");
console.log(`biotypes in GSM2545336 ${biotypes.length}; most ${biotypes[0].gene_biotype} ${biotypes[0].n}`);
csv("biotypes.csv", ["gene_biotype", "n"], biotypes);
const methylation = groups(rna.filter((r) => r.phenotype_description === "abnormal DNA methylation"), (r) => `${r.gene} ${r.time}`)
  .map(([group, rows]) => ({ group, mean_expression: mean(rows.map((r) => Math.log(r.expression))) }));
console.log(`abnormal DNA methylation genes by day ${methylation.length} rows; first ${methylation[0].group} ${methylation[0].mean_expression.toFixed(3)}`);

// Pivot wider.
// wider() turns the samples into columns, one row per gene.
const rna_exp = pick(rna, ["gene", "sample", "expression"]);
const rna_wide = wider(rna_exp, "sample", "expression");
console.log(`rna_wide ${rna_wide.length} rows, ${Object.keys(rna_wide[0]).length} columns`);
const three_genes = ["Asl", "Apod", "Cyp2d22"];
const three_samples = ["GSM2545336", "GSM2545337", "GSM2545338"];
const rna_with_missing_values = rna_exp
  .filter((r) => three_genes.includes(r.gene))
  .filter((r) => three_samples.includes(r.sample))
  .sort((a, b) => bytes(a.sample, b.sample))
  .filter((r) => !(r.gene === "Cyp2d22" && r.sample !== "GSM2545338"));
console.log(`with missing values ${rna_with_missing_values.length} rows`);
const wide_with_nil = wider(rna_with_missing_values, "sample", "expression");
const missing = sum(three_samples.map((s) => wide_with_nil.filter((r) => r[s] === null).length));
console.log(`wide ${wide_with_nil.length} rows, ${missing} missing`);
// values_fill = 0 in R: missing cells become 0.
const filled = wide_with_nil.map((r) => ({ ...r, ...Object.fromEntries(three_samples.map((s) => [s, r[s] ?? 0])) }));
console.log(`Cyp2d22 filled ${words(three_samples.map((s) => filled[2][s]))}`);
csv("wide_filled.csv", ["gene", ...three_samples], filled);

// Pivot longer.
const samples = Object.keys(rna_wide[0]).filter((c) => c !== "gene");
const rna_long = longer(rna_wide, samples, "sample", "expression");
console.log(`rna_long ${rna_long.length} rows, ${Object.keys(rna_long[0]).length} columns`);
const back = longer(wide_with_nil, three_samples, "sample", "expression");
console.log(`missing values back to long ${back.length} rows, ${back.filter((r) => r.expression === null).length} missing`);
const rna1 = wider(rna, "mouse", "expression");
const mice = Object.keys(rna1[0]).filter((c) => c !== "gene");
console.log(`rna1 ${rna1.length} rows, ${Object.keys(rna1[0]).length} columns; long again ${longer(rna1, mice, "mouse_id", "counts").length} rows`);
const sex_means = groups(rna.filter((r) => r.chromosome_name === "Y" || r.chromosome_name === "X"), (r) => `${r.sex} ${r.chromosome_name}`)
  .map(([, rows]) => ({ sex: rows[0].sex, chromosome_name: rows[0].chromosome_name, mean: mean(expression(rows)) }));
const sex_chromosomes = pick(wider(sex_means, "sex", "mean", "chromosome_name"), ["chromosome_name", "Female", "Male"]);
const [on_x, on_y] = sex_chromosomes;
console.log(`mean on X: female ${on_x.Female.toFixed(2)} male ${on_x.Male.toFixed(2)}; on Y: female ${on_y.Female.toFixed(2)} male ${on_y.Male.toFixed(2)}`);
csv("sex_chromosomes.csv", ["chromosome_name", "Female", "Male"], sex_chromosomes);
console.log(`long again ${longer(sex_chromosomes, ["Female", "Male"], "gender", "mean").length} rows`);

// Compare the times.
const time_means = groups(rna, (r) => `${r.gene} ${r.time}`)
  .map(([, rows]) => ({ gene: rows[0].gene, time: `time${rows[0].time}`, mean_exp: mean(expression(rows)) }));
const rna_time = wider(time_means, "time", "mean_exp");
console.log(`rna_time ${rna_time.length} rows, columns ${words(Object.keys(rna_time[0]))}`);
const fold = rna_time.map((r) => ({ ...r, time_8_vs_0: r.time8 / r.time0, time_8_vs_4: r.time8 / r.time4 }));
console.log(`${fold[0].gene}: day 8 / day 0 ${fold[0].time_8_vs_0.toFixed(3)}, day 8 / day 4 ${fold[0].time_8_vs_4.toFixed(3)}`);
const fold_long = longer(fold, ["time_8_vs_0", "time_8_vs_4"], "comparisons", "Fold_changes");
console.log(`fold changes long ${fold_long.length} rows`);
csv("rna_time.csv", ["gene", "time0", "time4", "time8", "time_8_vs_0", "time_8_vs_4"], fold);

// Join tables.
// An outer join keeps every row of both tables: first the left's, then the right's that found no partner.
const outerJoin = (left, right, by) => {
  const extra = Object.keys(right[0]).filter((c) => c !== by), blank = Object.fromEntries(extra.map((c) => [c, null]));
  const rows = left.map((l) => ({ ...l, ...blank, ...(right.find((r) => r[by] === l[by]) ?? {}) }));
  const leftBlank = Object.fromEntries(Object.keys(left[0]).map((c) => [c, null]));
  return [...rows, ...right.filter((r) => !left.some((l) => l[by] === r[by])).map((r) => ({ ...leftBlank, ...r }))];
};
const rna_mini = rna_exp.slice(0, 10);
const annot1 = bl.readCsv("data/annot1.csv").toRows();
const joined = outerJoin(rna_mini, annot1, "gene");
console.log(`rna_mini joined to annot1 ${joined.length} rows, ${Object.keys(joined[0]).length} columns`);
csv("joined.csv", Object.keys(joined[0]), joined);
// annot2 names its gene column external_gene_name: rename it to join on gene.
const annot2 = bl.readCsv("data/annot2.csv").toRows().map(({ external_gene_name, ...rest }) => ({ gene: external_gene_name, ...rest }));
console.log(`joined to annot2 ${outerJoin(rna_mini, annot2, "gene").length} rows`);
const annot3 = bl.readCsv("data/annot3.csv").toRows();
const joined3 = outerJoin(rna_mini, annot3, "gene");
const no_sample = joined3.filter((r) => r.sample === null);
console.log(`joined to annot3 ${joined3.length} rows; only in annot3: ${words(no_sample.map((r) => r.gene))}`);

// Save the table.
csv("rna_wide.csv", Object.keys(rna_wide[0]), rna_wide);
console.log("saved dok3.csv infection_counts.csv seq_depth.csv biotypes.csv wide_filled.csv sex_chromosomes.csv rna_time.csv joined.csv rna_wide.csv");
