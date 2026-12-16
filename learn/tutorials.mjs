// What the tutorial runner, the check and the builder share. A tutorial is one program in eight languages (BioLang and
// its seven packages) and the same steps in the usual tools, all printing the same thing. Its folder, tutorials/<id>/:
//   tutorial.json   what it is, where its data and its programs come from, how each program runs
//   tutorial.md     the text: an introduction, "## Data", and "## Step N: title" for each step
//   code/, reference/  the programs, cut into steps by their "Step N:" comments
//   results.json, figures/  written by learn/run-tutorial.mjs, never by hand
import { createHash } from "node:crypto";
import { existsSync, readdirSync } from "node:fs";
import { join } from "node:path";
import { base, dataHow, here, projectFiles, read, setup } from "./lib.mjs";

export const tutorialsFolder = join(here, "..", "tutorials");

/** The tutorials in their order. */
export function tutorials() {
  if (!existsSync(tutorialsFolder)) return [];
  return readdirSync(tutorialsFolder).filter((n) => existsSync(join(tutorialsFolder, n, "tutorial.json")))
    .map((name) => ({ name, folder: join(tutorialsFolder, name), facts: JSON.parse(read(tutorialsFolder, name, "tutorial.json")) }))
    .sort((a, b) => a.facts.order - b.facts.order);
}

export const tutorialPrograms = (facts) => [...facts.implementations, ...facts.references];

/** The word a program's figures start with: out/bl-volcano.svg, out/python-volcano.svg, out/bioconductor-volcano.png. */
export const token = (id) => (id === "biolang" ? "bl" : id);

/** The project files a language needs beside the program. C's builds the program by its own name. */
export function tutorialProjectFiles(program, version) {
  const files = projectFiles(program.id, version);
  if (program.id !== "c") return files;
  const name = base(program.file).replace(/\.c$/, "");
  return {
    "CMakeLists.txt": files["CMakeLists.txt"]
      .replace("# Builds lesson.c: see README.txt.", `# Builds ${name}.c: see README.txt.`)
      .replace("project(lesson C)", `project(${name} C)`)
      .replace("# the page and README.txt run it there, as ./lesson.", `# the page and README.txt run it there, as ./${name}.`)
      .replace("add_executable(lesson lesson.c sample.c json.c)", `add_executable(${name} ${name}.c)`)
      .replaceAll(/\b(target_include_directories|target_link_libraries|target_compile_definitions)\(lesson /g, `$1(${name} `)
      .replace("add_custom_command(TARGET lesson POST_BUILD", `add_custom_command(TARGET ${name} POST_BUILD`),
  };
}

/** How a reference tool is installed: its own `install`, or its language's. */
export const referenceSetup = (r) => ({ needs: r.needs, install: r.install, check: r.check });
const how = (facts, p) => (facts.implementations.includes(p) ? setup[p.id] : referenceSetup(p));

/** The files of the tutorial's download: every program, its project files, and how to get the data. */
/** Whether the programs save files in a folder out/, which the download then has. */
export const writesOut = (programs) => programs.some((p) => /["'`]out\//.test(p.code ?? ""));

export function tutorialBundle(folder, facts, version = facts.biolang) {
  const files = {};
  const put = (name, content) => {
    if (files[name] !== undefined && files[name] !== content) throw new Error(`two files of the download are called ${name}`);
    files[name] = content;
  };
  const out = writesOut(tutorialPrograms(facts).map((p) => ({ code: read(folder, p.file) })));
  for (const p of tutorialPrograms(facts)) {
    put(base(p.file), read(folder, p.file));
    if (facts.implementations.includes(p)) for (const [name, text] of Object.entries(tutorialProjectFiles(p, version))) put(name, text);
  }
  const plain = (s) => s.replace(/<[^>]+>/g, "").replaceAll("{version}", version);
  put("README.txt", `${facts.title}\n${facts.summary}\n\n${facts.datasets.length ? `First get the data into a folder data/ here:\n${
    facts.datasets.map((d) => `  ${d.path}: ${dataHow(d)}`).join("\n")}\n\n` : ""}Open a terminal in this folder.${out ? " The programs save their files in the folder out/ here." : ""}\n\n${
    tutorialPrograms(facts).map((p) => {
      const s = how(facts, p);
      return [`${p.tool ? `${p.tool} (${p.name})` : p.name}: ${base(p.file)}`, `  Needs: ${s.needs}.`, ...(s.text ? [`  First: ${plain(s.text)}`] : []),
        ...(s.install ? [`  Install:`, ...plain(s.install).split("\n").map((l) => `    ${l}`)] : []), `  Run: ${p.run}`].join("\n");
    }).join("\n\n")}\n\n${facts.source.text}\n`);
  put("ATTRIBUTION.md", read(folder, "ATTRIBUTION.md"));
  // The programs write into out/ without making it: the download has it.
  if (out) put("out/README.txt", "The programs save their files here.\n");
  return files;
}

/** A checksum of all that decides a program's result: if it changes, the stored result is out of date. */
export function tutorialInputs(folder, facts, program) {
  const hash = createHash("sha256");
  const add = (x) => hash.update(typeof x === "string" ? x : JSON.stringify(x ?? null));
  for (const d of facts.datasets) add(d.sha256);
  add(read(folder, program.file));
  if (facts.implementations.includes(program)) for (const [name, text] of Object.entries(tutorialProjectFiles(program, facts.biolang))) add(name + text);
  add({ biolang: facts.biolang, setup: how(facts, program) ?? null, run: program.run, package: program.package ?? null });
  return hash.digest("hex").slice(0, 16);
}

/** A program cut at its "Step N:" comments: "0" is what comes before step 1. */
export function codeSteps(code) {
  const parts = { 0: [] };
  let now = "0";
  for (const line of code.replace(/\r\n/g, "\n").trimEnd().split("\n")) {
    const step = line.match(/^\s*(?:#|\/\/|\/\*|\*)\s*Step (\d+):/);
    if (step) parts[now = step[1]] = [];
    parts[now].push(line);
  }
  return Object.fromEntries(Object.entries(parts).map(([k, v]) => [k, v.join("\n").replace(/^\n+|\s+$/g, "")]));
}

/** The text of tutorial.md: the introduction, and each section under its heading. */
export function tutorialText(folder) {
  const text = read(folder, "tutorial.md");
  const [first, ...rest] = `\n${text}`.split(/\n## /);
  const sections = rest.map((s) => ({ title: s.split("\n")[0].trim(), text: s.slice(s.indexOf("\n") + 1) }));
  const steps = sections.map((s) => s.title.match(/^Step (\d+): (.+)$/)).filter(Boolean).map((m) => ({ n: m[1], title: m[2] }));
  return { title: first.trim().match(/^# (.+)/)?.[1], intro: first.trim().replace(/^# .*\n?/, ""), sections, steps };
}

const NUMBER = /[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?/g;
const halfUnit = (token) => {
  const [mantissa, exp] = token.toLowerCase().split("e");
  const decimals = mantissa.includes(".") ? mantissa.split(".")[1].length : 0;
  return 0.5 * 10 ** (Number(exp ?? 0) - decimals);
};

/**
 * Compares what two programs print, as biolang-samples does: the text must be the same (trailing spaces aside), and
 * numbers may differ by the rounding of the less precise of the two, or by one part in a million; 3, 3.0 and 3.000
 * are the same, and two whole numbers must be equal. Gives SAME (the same text), CLOSE (with the largest difference)
 * or DIFFERENT (with the first line that is not the same).
 */
export function compareText(want, got) {
  const a = want.replace(/\r\n/g, "\n").replace(/\n+$/, "").split("\n").map((l) => l.trimEnd());
  const b = got.replace(/\r\n/g, "\n").replace(/\n+$/, "").split("\n").map((l) => l.trimEnd());
  if (a.join("\n") === b.join("\n")) return { state: "SAME" };
  if (a.length !== b.length) return { state: "DIFFERENT", line: a.findIndex((x, i) => x !== b[i]) + 1, why: `${b.length} lines, not ${a.length}` };
  let worst = 0, where = "same numbers, written differently";
  for (let i = 0; i < a.length; i++) {
    const x = a[i], y = b[i];
    if (x === y) continue;
    const differ = { state: "DIFFERENT", line: i + 1, ours: x, theirs: y };
    if (x.replace(NUMBER, "#") !== y.replace(NUMBER, "#")) return differ;
    const p = x.match(NUMBER), q = y.match(NUMBER);
    for (let j = 0; j < p.length; j++) {
      const fp = Number(p[j]), fq = Number(q[j]);
      if (fp === fq) continue;
      const places = [p[j], q[j]].filter((t) => /[.eE]/.test(t)).map(halfUnit);
      if (!places.length) return differ;
      const allowed = Math.max(...places, 1e-6 * Math.max(Math.abs(fp), Math.abs(fq)), 1e-12) * (1 + 1e-9);
      if (Math.abs(fp - fq) > allowed) return differ;
      if (Math.abs(fp - fq) >= worst) { worst = Math.abs(fp - fq); where = `${p[j]} and ${q[j]}`; }
    }
  }
  return { state: "CLOSE", worst, where };
}
