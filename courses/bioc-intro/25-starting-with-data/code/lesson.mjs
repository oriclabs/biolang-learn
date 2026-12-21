// Starting with data: an RNA-seq table of mouse genes, read and looked at, then factors,
// tables of mixed types, matrices, dates and lists, as the course's episode works through them.
// Expression of 1,474 genes in 22 samples of mouse cerebellum and spinal cord, after
// influenza infection (Blackmore and others, 2017). One row per gene and sample.
import { writeFileSync } from "node:fs";
import { BioLang } from "biolang";

const bl = await BioLang.create({ write: true });
const words = (xs) => xs.join(" ");
const range = (from, to) => Array.from({ length: to - from }, (_, i) => from + i);
const median = (xs) => {
  const s = [...xs].sort((a, b) => a - b), half = s.length >> 1;
  return s.length % 2 ? s[half] : (s[half - 1] + s[half]) / 2;
};
const csv = (file, columns, rows) =>
  writeFileSync(file, [columns, ...rows.map((r) => columns.map((c) => r[c]))].map((r) => r.join(",")).join("\n") + "\n");

// Read the table.
// BioLang reads the CSV file; JavaScript holds it as an array of row objects.
// A table this large stays in BioLang as a handle; toRows() copies its rows over.
const rna = bl.readCsv("data/rnaseq.csv").toRows();
const names = Object.keys(rna[0]);
console.log(`dim ${rna.length} ${names.length}`);
console.log(`first genes ${words(rna.slice(0, 6).map((r) => r.gene))}`);

// Look at its columns.
console.log(`columns ${words(names)}`);
console.log(`${new Set(rna.map((r) => r.gene)).size} genes, ${new Set(rna.map((r) => r.sample)).size} samples`);

// Pick rows and columns.
// R counts rows and columns from 1, JavaScript from 0: R's rna[1, 6] is row 0, column 5.
const cell = (r, c) => rna[r][names[c]];
console.log(`[1, 1] ${cell(0, 0)}; [1, 6] ${cell(0, 5)}`);
console.log(`first three of column 7 ${words(range(0, 3).map((r) => cell(r, 6)))}`);
const n_rows = rna.length;
const row_text = (r) => `${cell(r, 0)} ${cell(r, 1)} ${cell(r, 2)}`;
console.log(`row 200 ${row_text(199)}`);
console.log(`last row ${row_text(n_rows - 1)}`);
// R's rna[n_rows / 2, ] takes row 16214: R drops the half of 16214.5.
console.log(`middle row ${row_text(Math.floor(n_rows / 2) - 1)}`);
const rna_head = rna.slice(0, 6);
console.log(`without the first column ${names.slice(1).length} columns; head ${rna_head.length} rows`);
csv("rna_head.csv", ["gene", "sample", "expression", "sex", "infection", "time"], rna_head);

// Make factors.
// R's factor keeps categories with a fixed order of levels; here a list of levels does.
const sex = ["male", "female", "female", "male", "female"];
let levels = [...new Set(sex)].sort();
console.log(`levels ${words(levels)} (${levels.length})`);
levels = ["male", "female"];
console.log(`counts ${levels.map((l) => `${l} ${sex.filter((s) => s === l).length}`).join(", ")}`);
const bars = (values, order) => bl.layeredPlot(bl.table(values.map((s) => ({ sex: s }))), {
  x: "sex", x_levels: order, theme: "base", width: 504, height: 504,
  xlabel: "", ylabel: "", legend: false, layers: [{ geom: "bar" }],
});
bl.saveSvg(bars(sex, levels), "sex.svg");
// New names for the levels: male becomes M, female F.
const renamed = sex.map((s) => (s === "male" ? "M" : "F"));
console.log(`renamed ${words(renamed)}`);
bl.saveSvg(bars(renamed, ["M", "F"]), "sex_mf.svg");

// Mix types in a table.
// BioLang's typeof() names each value's type once it is in BioLang.
const country_climate = {
  country: ["Canada", "Panama", "South Africa", "Australia"],
  climate: ["cold", "hot", "temperate", "hot/temperate"],
  temperature: ["10", "30", "18", "15"],
  northern_hemisphere: ["TRUE", "TRUE", "FALSE", "FALSE"],
  has_kangaroo: [0, 0, 0, 1],
};
console.log(`country_climate ${country_climate.country.length} rows; temperature is ${bl.typeof(country_climate.temperature[0])}, has_kangaroo is ${bl.typeof(country_climate.has_kangaroo[0])}`);

// Make a matrix.
// R fills matrix(1:9, ncol = 3) column by column: 1, 2, 3 go down the first column.
const m = range(0, 3).map((r) => range(0, 3).map((c) => 1 + r + 3 * c));
console.log(`matrix rows ${m.map((row) => words(row)).join(" / ")}`);
bl.setSeed(123);
const draws = bl.rnorm(3000);
const big = range(0, 1000).map((r) => range(0, 3).map((c) => draws[r + 1000 * c]));
console.log(`random matrix ${big.length} ${big[0].length}`);

// Work with dates.
// lubridate's ymd() reads year-month-day text; dmy() day-month-year. A date here is a UTC Date.
const ymd = (text) => { const [y, mo, d] = text.split("-").map(Number); return new Date(Date.UTC(y, mo - 1, d)); };
const dmy = (text) => { const [d, mo, y] = text.split("-").map(Number); return new Date(Date.UTC(y, mo - 1, d)); };
const iso = (date) => date.toISOString().slice(0, 10);
const DAY = 24 * 60 * 60 * 1000;
console.log(`my_date ${iso(ymd("2015-01-01"))}`);
const x = [
  [1996, 2, 24, 4], [1992, 3, 8, 5], [1987, 3, 1, 1], [1986, 10, 5, 9], [2000, 1, 8, 3],
  [1990, 8, 17, 8], [2002, 3, 13, 10], [1994, 4, 10, 2], [1997, 5, 11, 6], [1985, 5, 24, 7],
].map(([year, month, day, value]) => ({ year, month, day, value }));
const pasted = x.map((r) => `${r.year}-${r.month}-${r.day}`);
console.log(`pasted ${words(pasted)}`);
for (const r of x) r.date = iso(ymd(`${r.year}-${r.month}-${r.day}`));
console.log(`dates ${words(x.map((r) => r.date))}`);
const sorted_dates = x.map((r) => r.date).sort();
// The median date lies halfway between the 5th and 6th: count the days from the earliest.
const days = sorted_dates.map((d) => (ymd(d) - ymd(sorted_dates[0])) / DAY);
const middle = iso(new Date(ymd(sorted_dates[0]).getTime() + Math.floor(median(days)) * DAY));
console.log(`earliest ${sorted_dates[0]} median ${middle} latest ${sorted_dates[9]}`);
const from_dmy = x.map((r) => iso(dmy(`${r.day}-${r.month}-${r.year}`)));
console.log(`day first gives the same ${from_dmy.every((d, i) => d === x[i].date)}`);
csv("dates.csv", ["year", "month", "day", "value", "date"], x);

// Keep different things in a list.
// A list can hold values of any kind: numbers, letters, a table and another list.
const letters = range(0, 26).map((i) => String.fromCharCode(97 + i));
const l = [range(1, 11), letters, x, [1, 2, 3]];
console.log(`list of ${l.length}; first ${words(l[0])}; letters ${l[1].length}; table rows ${l[2].length}`);

// Save the table.
csv("my_rna.csv", ["gene", "sample", "expression"], rna.slice(0, 6));
console.log("saved rna_head.csv dates.csv my_rna.csv sex.svg sex_mf.svg");
