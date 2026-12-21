// Introduction to R, in JavaScript with BioLang: values, names, functions, vectors, missing
// values, sequences and random numbers, as the course's episode works through them.
// No data file: every value is typed in or drawn at random, as the course does.
import { BioLang } from "biolang";

const bl = await BioLang.create({ write: true });
const words = (xs) => xs.join(" ");
const mean = (xs) => xs.reduce((a, b) => a + b, 0) / xs.length;
const sd = (xs) => {
  const m = mean(xs);
  return Math.sqrt(xs.reduce((a, x) => a + (x - m) ** 2, 0) / (xs.length - 1));
};
const median = (xs) => {
  const s = [...xs].sort((a, b) => a - b), half = s.length >> 1;
  return s.length % 2 ? s[half] : (s[half - 1] + s[half]) / 2;
};
const range = (from, to, by = 1) => Array.from({ length: Math.ceil((to - from) / by) }, (_, i) => from + i * by);
const repeat = (xs, times) => Array.from({ length: times }, () => xs).flat();

// Do arithmetic.
console.log(`3 + 5 = ${3 + 5}`);
console.log(`12 / 7 = ${(12 / 7).toFixed(6)}`);

// Create objects.
let weight_kg = 55;
console.log(`weight_kg ${weight_kg}, in pounds ${(2.2 * weight_kg).toFixed(1)}`);
weight_kg = 57.5;
const weight_lb = 2.2 * weight_kg;
console.log(`weight_kg ${weight_kg.toFixed(1)}, weight_lb ${weight_lb.toFixed(1)}`);
// The course's quiz: which values do mass and age end with?
let mass = 47.5;
let age = 122;
mass = mass * 2.0;
age = age - 20;
const mass_index = mass / age;
console.log(`mass ${mass.toFixed(1)} age ${age} mass_index ${mass_index.toFixed(6)}`);

// Call functions.
console.log(`round(3.14159) ${Math.round(3.14159)}`);
console.log(`round(3.14159, 2) ${Math.round(3.14159 * 100) / 100}`);

// Make vectors.
let weight_g = [50, 60, 65, 82];
let molecules = ["dna", "rna", "protein"];
console.log(`weight_g ${words(weight_g)} (${weight_g.length} values)`);
console.log(`molecules ${words(molecules)} (${molecules.length} values)`);
weight_g = [30, ...weight_g, 90];
console.log(`weight_g ${words(weight_g)}`);

// See how types mix.
// R turns a vector of mixed values into one type; a JavaScript array keeps each value's own.
// BioLang's typeof() names each value's type once it is in BioLang.
const num_char = [1, 2, 3, "a"];
const num_logical = [1, 2, 3, true, false];
const char_logical = ["a", "b", "c", true];
const tricky = [1, 2, 3, "4"];
for (const [name, values] of [["num_char", num_char], ["num_logical", num_logical], ["char_logical", char_logical], ["tricky", tricky]]) {
  console.log(`${name} types ${words(values.map((v) => bl.typeof(v)))}`);
}

// Pick values.
// JavaScript counts from 0: R's molecules[2] is molecules[1] here.
molecules = ["dna", "rna", "peptide", "protein"];
console.log(`second ${molecules[1]}; third and second ${words([2, 1].map((i) => molecules[i]))}`);
console.log(`more ${words([0, 1, 2, 1, 0, 3].map((i) => molecules[i]))}`);
const without = (drop) => molecules.filter((m, i) => !drop.includes(i));
console.log(`all but the first ${words(without([0]))}; all but the 1st and 3rd ${words(without([0, 2]))}`);
weight_g = [21, 34, 39, 54, 55];
const keep = [true, false, true, true, false];
console.log(`by a mask ${words(weight_g.filter((w, i) => keep[i]))}`);
console.log(`tests ${words(weight_g.map((w) => w > 50))}`);
console.log(`above 50 ${words(weight_g.filter((w) => w > 50))}`);
console.log(`below 30 or above 50 ${words(weight_g.filter((w) => w < 30 || w > 50))}`);
console.log(`at least 30 and 21 ${weight_g.filter((w) => w >= 30 && w === 21).length} values`);
molecules = ["dna", "rna", "protein", "peptide"];
const wanted = ["rna", "dna", "metabolite", "peptide", "glycerol"];
console.log(`rna or dna ${words(molecules.filter((m) => m === "rna" || m === "dna"))}`);
console.log(`in the list ${words(molecules.map((m) => wanted.includes(m)))}`);
console.log(`those ${words(molecules.filter((m) => wanted.includes(m)))}`);

// Compare text.
// Text is compared letter by letter: "four" comes after "five" as "o" comes after "i".
console.log(`"four" > "five" ${"four" > "five"}`);

// Name the values.
// R's named vector is a JavaScript object: each value is reached by its name.
const x = { A: 1, B: 5, C: 3, D: 5, E: 10 };
console.log(`names ${words(Object.keys(x))}`);
console.log(`A and C ${x.A} ${x.C}`);

// Handle missing values.
// null is JavaScript's missing value: leave it out before computing, as na.rm = TRUE does.
let heights = [2, 4, 4, null, 6];
const present = heights.filter((h) => h !== null);
console.log(`mean ${mean(present).toFixed(1)} max ${Math.max(...present)} without the missing value`);
heights = [63, 69, 60, 65, null, 68, 61, 70, 61, 59, 64, 69, 63, 63, null, 72, 65, 64, 70, 63, 65];
const heights_no_na = heights.filter((h) => h !== null);
console.log(`${heights_no_na.length} heights, median ${median(heights_no_na).toFixed(1)}, above 67: ${heights_no_na.filter((h) => h > 67).length}`);

// Make sequences.
console.log(`three zeros ${words(repeat([0], 3))}; two false ${words(repeat([false], 2))}`);
console.log(`rep(-1, 5) ${words(repeat([-1], 5))}`);
console.log(`rep(c(1, 2, 3), 5) ${words(repeat([1, 2, 3], 5))}`);
console.log(`each 5 times ${words([1, 2, 3].flatMap((v) => repeat([v], 5)))}`);
console.log(`seq(1, 20, by = 2) ${words(range(1, 21, 2))}`);
console.log(`1:5 ${words(range(1, 6))}`);
// R's seq(1, 20, length.out = 3): three numbers spaced evenly from 1 to 20.
console.log(`three from 1 to 20 ${words(range(0, 3).map((i) => (1 + (i * (20 - 1)) / 2).toFixed(1)))}`);

// Draw random numbers.
// A seed makes the draws the same every run. BioLang's generator is not R's: the numbers
// differ from the course's, but every language here gets BioLang's.
bl.setSeed(123);
const first = bl.sample(range(1, 11), 10);
bl.setSeed(123);
const again = bl.sample(range(1, 11), 10);
const same = (a, b) => a.length === b.length && a.every((v, i) => v === b[i]);
console.log(`the same seed, the same order: ${same(first, again)}; all of 1 to 10: ${same([...first].sort((a, b) => a - b), range(1, 11))}`);
bl.setSeed(1);
const with_replacement = range(0, 10).map(() => bl.randomInt(1, 5));
console.log(`ten draws from 1 to 5, all in range: ${with_replacement.every((v) => v >= 1 && v <= 5)}`);
bl.setSeed(1);
const n01 = bl.rnorm(1000);
const n100 = bl.rnorm(1000, 100, 5);
console.log(`N(0, 1) mean ${mean(n01).toFixed(2)} sd ${sd(n01).toFixed(2)}; N(100, 5) mean ${mean(n100).toFixed(1)} sd ${sd(n100).toFixed(1)}`);
bl.saveSvg(bl.density(n01, { title: "", xlab: "N(0, 1)", theme: "base" }), "normal_0_1.svg");
bl.saveSvg(bl.density(n100, { title: "", xlab: "N(100, 5)", theme: "base" }), "normal_100_5.svg");
console.log("saved normal_0_1.svg normal_100_5.svg");
