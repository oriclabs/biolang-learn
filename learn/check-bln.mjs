// Runs each lesson's and tutorial's notebook and its BioLang program, and checks they give the same:
//   node learn/check-bln.mjs [courses/<course>/<lesson> | tutorials/<name> ...]   (all of them when none is named)
// Each runs in a new folder with the data the lesson names (fetched and checked as learn/run.mjs does). Every line the
// program prints must come out of the notebook, in the same order: a notebook may print more, as a cell shows its last
// value. Every file the program writes (tables, figures) must be written by the notebook too, byte for byte.
// The folders in a lesson's "tool_files" are filled by an outside tool, whose files hold times and change from run
// to run: there a file only has to exist. What the lesson takes from them is in its output and tables.
// --write <folder> keeps each notebook there, as <course>/<lesson>.bln. bl is BIOLANG_CLI, or bl from the PATH.
// A tutorial that needs something this computer lacks (its "requires", such as Docker) is checked as far as its own
// program goes when that stops too: the same printed lines, then the same error. It is listed as checked in part. Exit code 1 when a notebook cannot be made, fails, or gives
// something else.
import { execFileSync } from "node:child_process";
import { copyFileSync, existsSync, mkdirSync, mkdtempSync, readdirSync, readFileSync, rmSync, statSync, writeFileSync } from "node:fs";
import { tmpdir } from "node:os";
import { dirname, join, relative, resolve } from "node:path";
import { lessonNotebook, tutorialNotebook } from "./bln.mjs";
import { base, courses, datasetFile, lessons, read } from "./lib.mjs";
import { tutorials, tutorialsFolder } from "./tutorials.mjs";

const args = process.argv.slice(2);
const keep = args.includes("--write") ? resolve(args[args.indexOf("--write") + 1]) : null;
const named = args.filter((a, i) => !a.startsWith("--") && args[i - 1] !== "--write").map((a) => a.replace(/\\/g, "/").replace(/\/$/, ""));
const bl = process.env.BIOLANG_CLI ?? "bl";
const env = { ...process.env, DO_NOT_TRACK: "1", BIOLANG_NO_UPDATE_CHECK: "1", BIOLANG_PLOT: "none", NO_COLOR: "1" };

/** Every lesson and tutorial: where it is, its notebook, its program and its data. */
function all() {
  const found = [];
  for (const [course, name] of lessons()) {
    const folder = join(courses, course, name), facts = JSON.parse(read(folder, "lesson.json"));
    found.push({ id: `courses/${course}/${name}`, folder, facts, program: facts.implementations[0].file, make: () => lessonNotebook(folder, course, name), keep: `${course}/${name}.bln` });
  }
  for (const t of tutorials()) {
    found.push({ id: `tutorials/${t.name}`, folder: t.folder, facts: t.facts, program: t.facts.implementations[0].file, make: () => tutorialNotebook(t.folder, t.name), keep: `tutorials/${t.name}.bln` });
  }
  return found;
}

/** The paths of the files under a folder. */
function files(folder, prefix = "") {
  const out = [];
  for (const entry of readdirSync(join(folder, prefix))) {
    const path = prefix ? `${prefix}/${entry}` : entry;
    if (statSync(join(folder, path)).isDirectory()) out.push(...files(folder, path));
    else out.push(path);
  }
  return out;
}

/** Runs bl in a new folder holding the data and one file; gives what it printed and the files it wrote. */
function attempt(data, file, text, command, folders = []) {
  const work = mkdtempSync(join(tmpdir(), "bln-"));
  try {
    for (const f of folders) mkdirSync(join(work, f), { recursive: true });
    for (const [path, kept] of Object.entries(data)) {
      mkdirSync(dirname(join(work, path)), { recursive: true });
      copyFileSync(kept, join(work, path));
    }
    writeFileSync(join(work, file), text);
    const before = new Set(files(work));
    let output, failed = null, stderr = "";
    try {
      output = execFileSync(bl, [...command, file], { cwd: work, env, encoding: "utf8", maxBuffer: 1 << 28, stdio: ["ignore", "pipe", "pipe"] });
    } catch (error) {
      output = error.stdout ?? "";
      stderr = String(error.stderr || error.message || "").replace(/\r\n/g, "\n");
      failed = stderr.trim().split("\n").slice(-6).join("\n");
    }
    const written = Object.fromEntries(files(work).filter((p) => !before.has(p) && !p.startsWith(".biolang/")).map((p) => [p, readFileSync(join(work, p))]));
    return { output: output.replace(/\r\n/g, "\n"), written, failed, stderr };
  } finally {
    rmSync(work, { recursive: true, force: true, maxRetries: 5, retryDelay: 200 });
  }
}

/** A file's text without the run's date that tools such as bcftools add to its header lines ("##...; Date=..."). */
const undated = (bytes) => bytes.toString("utf8").replace(/^(##[^\n]*?); Date=[^\n]*$/gm, "$1");

/** What the cells printed, in order, from the notebook's Markdown: each output block after a code block. */
function cellOutput(markdown) {
  const lines = markdown.split("\n"), out = [];
  let inCode = false, inOutput = false, afterCode = false;
  for (const line of lines) {
    if (inCode) { if (line.startsWith("```")) { inCode = false; afterCode = true; } continue; }
    if (inOutput) { if (line === "```") inOutput = false; else out.push(line); continue; }
    if (/^```(biolang|bl)\b/.test(line)) { inCode = true; continue; }
    if (line === "```" && afterCode) { inOutput = true; continue; }
    if (line.trim()) afterCode = false;
  }
  return out;
}

/** The lines of `want` that are not found, in order, in `got`; spaces at a line's end do not count, as a notebook trims a cell's output at its end. */
function missingLines(want, got) {
  const missing = [];
  const trimmed = got.map((line) => line.trimEnd());
  let at = 0;
  for (const line of want) {
    const found = trimmed.indexOf(line.trimEnd(), at);
    if (found < 0) missing.push(line);
    else at = found + 1;
  }
  return missing;
}

const chosen = all().filter((x) => !named.length || named.includes(x.id));
for (const n of named) if (!chosen.some((x) => x.id === n)) throw new Error(`no lesson or tutorial ${n}`);
const problems = [], unchecked = [];
for (const x of chosen) {
  let text;
  try {
    text = x.make();
  } catch (error) {
    problems.push(`${x.id}: the notebook cannot be made: ${error.message}`);
    console.log(`${x.id}: cannot be made: ${error.message}`);
    continue;
  }
  if (keep) {
    mkdirSync(dirname(join(keep, x.keep)), { recursive: true });
    writeFileSync(join(keep, x.keep), text);
  }
  const data = {};
  try {
    for (const d of x.facts.datasets ?? []) data[d.path] = await datasetFile(d);
  } catch (error) {
    problems.push(`${x.id}: its data cannot be fetched: ${error.message}`);
    console.log(`FAIL ${x.id}: its data cannot be fetched: ${error.message}`);
    continue;
  }
  const began = performance.now();
  // The program's download has a folder out when it saves there; the notebook makes its own.
  const code = read(x.folder, x.program);
  const program = attempt(data, base(x.program), code, ["run"], /["'`]out\//.test(code) ? ["out"] : []);
  const notebook = attempt(data, "lesson.bln", text, ["notebook", "--export", "md"]);
  const seconds = Math.round((performance.now() - began) / 1000);
  if (program.failed && x.facts.requires) {
    // Its own program stops here too: the notebook is checked as far as the program goes. What the program
    // printed must come out of the notebook, and the notebook must stop with the program's error.
    const stop = program.stderr.split("\n").find((l) => /^Error[: ]/.test(l)) ?? program.failed.split("\n")[0];
    const shownHere = cellOutput(notebook.output);
    const want = program.output.trimEnd().split("\n").filter((l) => l.trim());
    const missing = missingLines(want, shownHere);
    const wrong = [];
    if (missing.length) wrong.push(`${missing.length} of ${want.length} printed lines are not in the notebook's output, first: ${JSON.stringify(missing[0])}`);
    if (!shownHere.some((l) => l.includes(stop.replace(/^Error:\s*/, ""))) && !notebook.stderr.includes(stop)) wrong.push(`the notebook does not stop with the program's error: ${JSON.stringify(stop)}`);
    console.log(`${wrong.length ? "FAIL" : "part"} ${x.id} (${seconds} s; needs ${x.facts.requires}: checked as far as its program goes here, ${want.length} lines, then the same stop: ${JSON.stringify(stop)})${wrong.length ? `\n     ${wrong.join("\n     ")}` : ""}`);
    problems.push(...wrong.map((w) => `${x.id}: ${w}`));
    unchecked.push(x.id);
    continue;
  }
  const wrong = [];
  if (program.failed) wrong.push(`the program fails: ${program.failed}`);
  if (notebook.failed) wrong.push(`the notebook fails: ${notebook.failed}`);
  if (/^(Error|error)[: ]/m.test(cellOutput(notebook.output).join("\n"))) wrong.push("a cell reports an error");
  const want = program.output.trimEnd().split("\n").filter((l) => l.trim());
  const missing = missingLines(want, cellOutput(notebook.output));
  if (missing.length) wrong.push(`${missing.length} of ${want.length} printed lines are not in the notebook's output, first: ${JSON.stringify(missing[0])}`);
  for (const [path, bytes] of Object.entries(program.written)) {
    const theirs = notebook.written[path];
    if (!theirs) wrong.push(`the notebook does not write ${path}`);
    else if ((x.facts.tool_files ?? []).some((f) => path.startsWith(f))) continue;
    else if (!bytes.equals(theirs) && undated(bytes) !== undated(theirs)) wrong.push(`the notebook writes another ${path}`);
  }
  const shown = Object.keys(program.written).length;
  console.log(`${wrong.length ? "FAIL" : "ok  "} ${x.id} (${seconds} s; ${want.length} lines, ${shown} files the same)${wrong.length ? `\n     ${wrong.join("\n     ")}` : ""}`);
  problems.push(...wrong.map((w) => `${x.id}: ${w}`));
}
const checked = chosen.length - unchecked.length;
console.log(problems.length ? `\n${problems.length} problems` : `\nAll ${checked} notebooks checked give what their programs give.${unchecked.length ? ` Checked only as far as their programs go here (they need something this computer lacks): ${unchecked.join(", ")}.` : ""}`);
process.exit(problems.length ? 1 : 0);
