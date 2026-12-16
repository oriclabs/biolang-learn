// BioContainers: run seqkit and samtools from your program, each in its own container, and check what they say
// against BioLang reading the same files, from JavaScript. Needs Docker (or Podman) and the internet.
import { execFileSync } from "node:child_process";
import { writeFileSync } from "node:fs";
import { BioLang } from "biolang";

const bl = await BioLang.create();

// The npm package runs in WebAssembly, so it cannot start containers or ask the registry: Node runs
// docker itself, and fetch asks Quay, where the BioContainers images are. BioLang reads the files.
const docker = (...args) => execFileSync(runtime, args, { encoding: "utf8" });
const containerRun = (image, command) =>
  docker("run", "--rm", "-v", `${process.cwd()}:/data`, "-w", "/data", image, "sh", "-c", command);

// Step 1: find a container runtime
const works = (name) => { try { execFileSync(name, ["version"], { stdio: "ignore" }); return true; } catch { return false; } };
const runtime = ["docker", "podman"].find(works);
if (!runtime) {
  console.error("No container runtime found: install Docker or Podman, and start it.");
  process.exit(1);
}
console.log(`runtime: ${runtime}`);

// Step 2: find the tools, and the versions this tutorial uses
const pinned = { seqkit: "2.14.0--hb192632_0", samtools: "1.25--h9dcdb79_0" };
for (const [name, version] of Object.entries(pinned)) {
  const answer = await fetch(`https://quay.io/api/v1/repository/biocontainers/${name}?includeTags=true`);
  if (!answer.ok) throw new Error(`${answer.status} from Quay for ${name}`);
  const info = await answer.json();
  // The description is Markdown; its line starting "> " says what the tool does.
  const what = info.description.split("\n").find((line) => line.startsWith("> "));
  console.log(`${info.name}: ${what.slice(2)}`);
  console.log(`  version ${version}: ${version in info.tags ? "listed" : "missing"}`);
}

// Step 3: pull the images
const pull = (name) => {
  const image = `quay.io/biocontainers/${name}:${pinned[name]}`;
  execFileSync(runtime, ["pull", image], { stdio: ["ignore", "inherit", "inherit"] });
  return image;
};
const seqkit = pull("seqkit");
const samtools = pull("samtools");
console.log(seqkit);
console.log(samtools);

// Step 4: run seqkit on the reads
const [head, row] = containerRun(seqkit, "seqkit stats -T -a data/test_1.fastq.gz").trim().split("\n").map((line) => line.split("\t"));
const field = Object.fromEntries(head.map((name, i) => [name, row[i]]));
console.log(`seqkit: ${field.num_seqs} reads, ${field.sum_len} bases, lengths ${field.min_len} to ${field.max_len}, GC ${field["GC(%)"]}%`);

// Step 5: check it against BioLang
// The package has no read_stats, so the numbers come from the reads themselves.
const reads = bl.readFastq("data/test_1.fastq.gz");
const lengths = bl.col(reads, "length");
const stats = { reads: bl.nrow(reads), bases: bl.sum(lengths), min: bl.min(lengths), max: bl.max(lengths) };
const gc = bl.round(bl.gcContent(bl.dna(bl.col(reads, "seq").join(""))) * 100, 2);
console.log(`read directly: ${stats.reads} reads, ${stats.bases} bases, lengths ${stats.min} to ${stats.max}, GC ${gc}%`);
const same = Number(field.num_seqs) === stats.reads && Number(field.sum_len) === stats.bases
  && Number(field.min_len) === stats.min && Number(field.max_len) === stats.max && Number(field["GC(%)"]) === gc;
console.log(`the same: ${same}`);

// Step 6: run samtools on the alignments, and check it too
const flags = containerRun(samtools, "samtools flagstat data/test.paired_end.sorted.bam").split("\n");
const count = (what) => Number(flags.find((line) => line.includes(what)).split(" ")[0]);
const ours = bl.flagstat(bl.readBam("data/test.paired_end.sorted.bam"));
console.log(`samtools: ${count(" in total")} reads, ${count(" mapped (")} mapped, ${count(" properly paired")} properly paired`);
console.log(`read directly: ${ours.total} reads, ${ours.mapped} mapped, ${ours.proper_pair} properly paired`);
console.log(`the same: ${count(" in total") === ours.total && count(" mapped (") === ours.mapped && count(" properly paired") === ours.proper_pair}`);

// Step 7: save what the tools found
const rows = [
  ["seqkit", "reads", Number(field.num_seqs)],
  ["seqkit", "bases", Number(field.sum_len)],
  ["samtools", "reads", count(" in total")],
  ["samtools", "mapped", count(" mapped (")],
  ["samtools", "properly paired", count(" properly paired")],
];
writeFileSync("out/javascript-tools.csv", ["tool,measure,value", ...rows.map((r) => r.join(","))].join("\n") + "\n");
console.log(`saved ${bl.nrow(bl.readCsv("out/javascript-tools.csv"))} rows`);
bl.dispose();
