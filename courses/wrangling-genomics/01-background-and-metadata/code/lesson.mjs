// Background and metadata: what the course's table says about the clones of the Ara-3
// population of the E. coli long-term evolution experiment, one row a clone, and which three
// of them the course goes on to work with.
import { writeFileSync } from "node:fs";
import { BioLang } from "biolang";

const bl = await BioLang.create();
const csv = (file, rows) =>
  writeFileSync(file, [Object.keys(rows[0]), ...rows.map(Object.values)].map((r) => r.join(",") + "\n").join(""));

// Read the metadata.
const table = bl.readCsv("data/Ecoli_metadata_composite.csv");
const meta = table.toRows();

console.log(`rows ${bl.nrow(table)} columns ${bl.ncol(table)}`);
console.log(`columns ${bl.columns(table).join(" ")}`);

// How many generations are there?
const counts = new Map();
for (const m of meta) counts.set(m.generation, (counts.get(m.generation) ?? 0) + 1);
const generations = [...counts].map(([generation, clones]) => ({ generation, clones }))
  .sort((a, b) => a.generation - b.generation);

console.log(`generations ${generations.length}, from ${generations[0].generation} to ${generations.at(-1).generation}`);

// How many clones use citrate, and how many are mutators?
const cit = meta.filter((m) => m.cit === "plus").length;
const mutators = meta.filter((m) => m.mutator === "plus").length;

console.log(`citrate+ ${cit}`);
console.log(`mutators ${mutators}`);

// Which three clones does the course work with?
const runs = ["SRR2589044", "SRR2584863", "SRR2584866"];
const three = meta.filter((m) => runs.includes(m.run))
  .sort((a, b) => a.generation - b.generation)
  .map(({ run, strain, generation, mutator, cit, read_type, read_length, sequencing_depth }) =>
    ({ run, strain, generation, mutator, cit, read_type, read_length, sequencing_depth }));

for (const m of three) {
  console.log(`${m.run} ${m.strain} generation ${m.generation} mutator ${m.mutator} ${m.read_type} ${m.read_length} bp depth ${m.sequencing_depth}`);
}

// Save the results.
csv("generations.csv", generations);

csv("samples.csv", three);
