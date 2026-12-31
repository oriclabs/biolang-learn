// Runs a lesson in every language, compares every table it saves, and writes results.json:
//   node learn/run.mjs courses/<course>/<lesson> [--all | language ...]
// Each program runs in a new folder with the files of the lesson's download, so the download is what is tested.
// A run that fails or cannot start never keeps an older result. Exit code 1: something failed, differs without a
// reason, or was asked for and did not run.
//
// The programs come from the PATH, or from BIOLANG_CLI, PYTHON, RSCRIPT, DART, DESEQ2_RSCRIPT and PYDESEQ2_PYTHON.
// To test packages that are not published: BIOLANG_PACKAGE_VERSION (their version), BIOLANG_BUILD (a name for them),
// BIOLANG_NPM (a .tgz), BIOLANG_NUGET (a folder), BIOLANG_DART (the sdk/dart folder), BIOLANG_GO (the
// sdk/go folder), BIOLANG_LIBRARY (for Go and Dart) and BIOLANG_C_DIR (for C).
import { createHash } from "node:crypto";
import { copyFileSync, existsSync, mkdirSync, mkdtempSync, readFileSync, rmSync, writeFileSync } from "node:fs";
import { arch, platform, tmpdir } from "node:os";
import { dirname, join, resolve } from "node:path";
import { base, bundle, compareTables, datasetFile, exerciseInputs, inputs, judge, parseCsv, programs, proofInputs, read } from "./lib.mjs";
import { Missing, tools } from "./tools.mjs";

const folder = resolve(process.argv[2] ?? ""), args = process.argv.slice(3), all = args.includes("--all"), only = args.filter((a) => a !== "--all");
const facts = JSON.parse(read(folder, "lesson.json"));
for (const id of only) if (!programs(facts).some((p) => p.id === id)) throw new Error(`the lesson has no program "${id}"`);
const env = { ...process.env, DO_NOT_TRACK: "1", BIOLANG_NO_UPDATE_CHECK: "1", PYTHONIOENCODING: "utf8", DOTNET_CLI_TELEMETRY_OPTOUT: "1", DOTNET_NOLOGO: "1" };
const version = env.BIOLANG_PACKAGE_VERSION ?? facts.biolang;
// The data, from its sources as the lesson's Setup gives them (each is checked by its checksum).
const data = {};
for (const d of facts.datasets) data[d.path] = await datasetFile(d);

const { command, how, shown, tool, win } = tools(env, version);

const today = new Date().toISOString().slice(0, 10), system = `${platform()} ${arch()}`;
const names = (p) => p.columnNames ?? {};
/** Runs one program in a new folder; gives its result and its tables. */
function attempt(p, extra = {}) {
  const work = mkdtempSync(join(tmpdir(), "lesson-"));
  try {
    for (const [name, content] of Object.entries({ ...bundle(folder, facts, version), ...extra })) {
      mkdirSync(dirname(join(work, name)), { recursive: true });
      writeFileSync(join(work, name), content);
    }
    for (const [name, kept] of Object.entries(data)) {
      mkdirSync(dirname(join(work, name)), { recursive: true });
      copyFileSync(kept, join(work, name));
    }
    how[p.id].prepare?.(work);
    // The exercises and the proof are BioLang programs with no page command of their own.
    const [program, ...rest] = shown(p.run ? p : { ...p, run: `bl run ${base(p.file)}` }, work);
    const began = performance.now();
    // `dart run` writes this to the program's output each time it builds the native library.
    const output = command(work, program, ...rest).replace(/^(Running build hooks\.\.\.)+/, "");
    const seconds = Math.round((performance.now() - began) / 100) / 10;
    const tables = {}, sums = createHash("sha256");
    for (const t of facts.tables) {
      if (p.without?.includes(t.file)) continue;
      if (!existsSync(join(work, t.file))) throw new Error(`it did not write ${t.file}`);
      const text = read(work, t.file);
      sums.update(text);
      tables[t.file] = parseCsv(text, names(p));
    }
    const kept = Object.fromEntries((p.gives ?? []).map((f) => [f, read(work, f)]));
    const figures = programs(facts).includes(p) ? drawn(p, work) : {};
    const files = {};
    if (facts.sameFiles?.between.includes(p.id)) for (const f of facts.sameFiles.files) {
      if (!existsSync(join(work, f.file))) throw new Error(`it did not write ${f.file}`);
      const bytes = readFileSync(join(work, f.file));
      files[f.file] = { sha256: createHash("sha256").update(bytes).digest("hex"), bytes: bytes.length, lines: bytes.reduce((n, b) => n + (b === 10), 0) };
    }
    return { figures, files, run: { state: "RAN", date: today, version: how[p.id].version(work).trim().split(/\s+/).at(-1), ...(env.BIOLANG_BUILD && facts.implementations.includes(p) && { build: env.BIOLANG_BUILD }), system, inputs: inputs(folder, facts, p), seconds, output, tables: sums.digest("hex").slice(0, 16) }, tables, kept };
  } catch (error) {
    const missing = error instanceof Missing;
    return { run: { state: missing ? "NOT_RUN" : "ERROR", date: today, why: missing ? error.message : (error.message.length > 2000 ? `${error.message.slice(0, 300)}\n...\n${error.message.slice(-1700)}` : error.message) } };
  } finally {
    rmSync(work, { recursive: true, force: true, maxRetries: 5, retryDelay: 200 });
  }
}

/**
 * The figures a program saved. A reference saves its own, named in the lesson; an SDK saves BioLang's,
 * as PNG or, where it has no PNG writer, as SVG.
 */
function drawn(p, work) {
  const found = {};
  for (const f of facts.figures ?? []) {
    const reference = facts.references.includes(p);
    const names = reference ? [f.references?.[p.id]].filter(Boolean) : [f.file, f.file.replace(/\.(png|svg)$/, (x) => (x === ".png" ? ".svg" : ".png"))];
    const name = names.find((n) => existsSync(join(work, n)));
    if (name) found[f.file] = { name, bytes: readFileSync(join(work, name)) };
    else if (!reference) throw new Error(`it did not save ${f.file}`);
  }
  return found;
}

/** An SVG drawn as PNG by bl, as save_png draws a plot. */
function rasterised(bytes) {
  const work = mkdtempSync(join(tmpdir(), "figure-"));
  try {
    writeFileSync(join(work, "in.svg"), bytes);
    writeFileSync(join(work, "draw.bl"), 'save_png(read_text("in.svg"), "out.png")\n');
    command(work, tool("BIOLANG_CLI", "bl"), "run", "draw.bl");
    return readFileSync(join(work, "out.png"));
  } finally {
    rmSync(work, { recursive: true, force: true, maxRetries: 5, retryDelay: 200 });
  }
}

/**
 * An SDK's figure must be BioLang's: the same bytes, or the same picture once drawn. A package built
 * with another compiler (R's is built with GNU's on Windows) can round log and exp differently in the
 * last bit, which moves an SVG's coordinates in their 13th digit and no pixel.
 */
function sameFigure(ours, theirs) {
  if (ours.name === theirs.name && ours.bytes.equals(theirs.bytes)) return true;
  const png = (f) => (f.name.endsWith(".svg") ? rasterised(f.bytes) : f.bytes);
  return png(ours).equals(png(theirs));
}

/** Keeps a figure for the page, in the lesson's figures folder. */
function keep(name, bytes) {
  mkdirSync(join(folder, "figures"), { recursive: true });
  writeFileSync(join(folder, "figures", name), bytes);
  return `figures/${name}`;
}

/** The numbers a program prints must be those in its tables, and the rest must be what the others print. */
function printed(run, tables) {
  const wrong = [];
  for (const c of facts.checks) {
    // Without a table, what a reference prints is shown beside BioLang's, and an SDK must print BioLang's output.
    if (!c.table || !tables[c.table]) continue;
    const said = run.output.match(new RegExp(c.pattern))?.[1];
    const want = c.table ? String([...tables[c.table].rows.values()].filter((v) => v.padj !== null && v.padj < 0.05).length) : ours.run.output.match(new RegExp(c.pattern))?.[1];
    if (said !== want) wrong.push(`${c.what}: it prints ${said}, but ${c.table ? `${c.table} has` : "BioLang prints"} ${want}`);
  }
  return wrong;
}

const file = join(folder, "results.json");
const before = existsSync(file) ? JSON.parse(read(file)) : {};
const problems = [];
const say = (id, text) => console.log(`${id.padEnd(13)} ${text}`);

/** Writes what this run found, its problems too, so that no check can pass what the run did not. */
const save = (results) => {
  writeFileSync(file, JSON.stringify({ ...results, problems }, null, 2) + "\n");
  if (problems.length) console.log(`\n${problems.length} problems:\n- ${problems.join("\n- ")}`);
  process.exit(problems.length ? 1 : 0);
};

const ours = attempt(facts.implementations[0]);
if (ours.run.state !== "RAN") {
  // Without BioLang's own result there is nothing to compare with: no earlier result of any program stays.
  say("biolang", `${ours.run.state} ${ours.run.why}`);
  problems.push(`biolang: ${ours.run.state}: ${ours.run.why}`);
  const runs = { biolang: ours.run };
  for (const p of programs(facts).slice(1)) runs[p.id] = { state: "NOT_RUN", why: "BioLang's own run failed, so nothing was compared with it" };
  save({ schema: 2, runs, comparisons: {}, figures: {}, proof: null, exercises: null });
}
problems.push(...printed(ours.run, ours.tables).map((w) => `biolang: ${w}`));
say("biolang", `ran in ${ours.run.seconds} s`);
const results = { schema: 2, runs: { biolang: ours.run }, comparisons: {}, figures: {}, ...(facts.sameFiles && { files: {} }), proof: null, exercises: null };
// BioLang's figures are shown for every SDK that draws the same.
for (const f of facts.figures ?? []) results.figures[f.file] = { biolang: { state: "SAVED", file: keep(f.file, ours.figures[f.file].bytes) } };

for (const p of programs(facts).slice(1)) {
  const asked = all || only.includes(p.id);
  if (only.length && !asked) {
    // Not asked for now: an earlier result stays, with its own date, while nothing it depends on has changed.
    const old = before.schema === 2 ? before.runs[p.id] : undefined;
    // A result kept from before brings the problems its run found.
    const earlier = (before.problems ?? []).filter((w) => w.startsWith(`${p.id}: `) || (p.gives && w.startsWith("proof: ")));
    const good = old?.state === "RAN" && old.inputs === inputs(folder, facts, p) && before.runs.biolang?.tables === ours.run.tables
      && before.runs.biolang?.output === ours.run.output;
    results.runs[p.id] = good ? old : { state: "NOT_RUN", why: old ? "The program or BioLang's results changed since" : "Not run yet" };
    if (good) {
      problems.push(...earlier);
      results.comparisons[p.id] = before.comparisons[p.id];
      if (p.gives) results.proof = before.proof;
      if (before.files?.[p.id]) results.files[p.id] = before.files[p.id];
      for (const f of facts.figures ?? []) if (before.figures?.[f.file]?.[p.id]) results.figures[f.file][p.id] = before.figures[f.file][p.id];
    }
    continue;
  }
  const theirs = attempt(p);
  results.runs[p.id] = theirs.run;
  if (theirs.run.state === "RAN" && facts.sameFiles?.between.includes(p.id)) results.files[p.id] = theirs.files;
  if (theirs.run.state !== "RAN") {
    say(p.id, `${theirs.run.state} ${theirs.run.why}`);
    if (theirs.run.state === "ERROR" || asked) problems.push(`${p.id}: ${theirs.run.state}`);
    continue;
  }
  const sdk = facts.implementations.includes(p);
  for (const f of facts.figures ?? []) {
    const mine = theirs.figures[f.file];
    if (!mine) continue;
    // A figure the reference writes in a folder, such as FastQC's Images/per_base_quality.svg of each file, is kept
    // under the lesson's name for it, since several may share one file name.
    const kept = mine.name.includes("/") ? f.file.replace(/\.[^.]+$/, mine.name.match(/\.[^.]+$/)?.[0] ?? "") : mine.name;
    if (!sdk) { results.figures[f.file][p.id] = { state: "SAVED", file: keep(`${p.id}-${kept}`, mine.bytes) }; continue; }
    const same = sameFigure(ours.figures[f.file], mine);
    results.figures[f.file][p.id] = same ? { state: "SAME", as: mine.name } : { state: "DIFFERENT", as: mine.name, file: keep(`${p.id}-${mine.name}`, mine.bytes) };
    if (!same) problems.push(`${p.id}: ${mine.name} is not BioLang's figure`);
  }
  try {
    const { rows, errors } = judge(compareTables(facts, ours.tables, theirs.tables, { exact: sdk, without: p.without }), sdk ? [] : p.differences);
    if (sdk && theirs.run.output !== ours.run.output) errors.push("it prints something else than BioLang");
    errors.push(...printed(theirs.run, theirs.tables));
    results.comparisons[p.id] = rows;
    const n = rows.filter((x) => x.state === "MATCH").length;
    say(p.id, `ran in ${theirs.run.seconds} s; ${n} of ${rows.length} comparisons match${n < rows.length ? ", the others differ" : ""}`);
    for (const x of rows) if (x.state !== "MATCH") console.log(`   ${x.table} ${x.column}: ${x.reason}, ${x.same} of ${x.rows} the same${x.worst ? `; most different ${x.worst.row}: ${x.worst.ours} and ${x.worst.theirs}` : ""}`);
    problems.push(...errors.map((e) => `${p.id}: ${e}`));
  } catch (error) {
    results.runs[p.id] = { state: "ERROR", date: today, why: error.message };
    problems.push(`${p.id}: ${error.message}`);
  }
  if (facts.proof?.with === p.id) {
    // The reason is true if BioLang gives the reference's results once the cause is taken away.
    const proof = attempt({ id: "biolang", file: facts.proof.file }, { [base(facts.proof.file)]: read(folder, facts.proof.file), ...theirs.kept });
    if (proof.run.state !== "RAN") { problems.push(`proof: ${proof.run.why}`); results.proof = { state: "ERROR" }; } else {
      const same = judge(compareTables(facts, proof.tables, theirs.tables, { without: p.without }), facts.proof.differences ?? []);
      results.proof = { state: same.errors.length ? "ERROR" : "PROVED", date: today, inputs: proofInputs(folder, facts), rows: same.rows };
      say("proof", `${same.rows.filter((x) => x.state === "MATCH").length} of ${same.rows.length} comparisons match`);
      problems.push(...same.errors.map((e) => `proof: ${e}`));
    }
  }
}

// Files that two programs must write alike.
if (facts.sameFiles) {
  const [a, b] = facts.sameFiles.between.map((id) => results.files[id]);
  const same = facts.sameFiles.files.filter((f) => a?.[f.file] && a[f.file].sha256 === b?.[f.file]?.sha256).length;
  if (a && b) {
    say("same files", `${same} of ${facts.sameFiles.files.length} the same in every byte`);
    for (const f of facts.sameFiles.files) if (a[f.file].sha256 !== b[f.file].sha256) problems.push(`${facts.sameFiles.between[1]}: ${f.file} is not the file of ${facts.sameFiles.between[0]}`);
  }
}

{
  const e = facts.exercises, run = attempt({ id: "biolang", file: e.file, without: facts.tables.map((t) => t.file) }, { [base(e.file)]: read(folder, e.file) }).run;
  const want = e.answers.map((a, i) => `${i + 1}. ${a}`).join("\n");
  const got = run.output ?? run.why;
  results.exercises = { state: got === want ? "MATCH" : "ERROR", date: today, inputs: exerciseInputs(folder, facts) };
  say("exercises", got === want ? "the answers are right" : `wrong answers:\n${got}\n--- lesson.json\n${want}`);
  if (got !== want) problems.push("exercises: the answers in lesson.json are not what the program gives");
}

save(results);
