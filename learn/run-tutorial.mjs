// Runs a tutorial in every language and in the usual tools, compares what each prints with BioLang, and writes
// results.json and figures/:
//   node learn/run-tutorial.mjs tutorials/<id> [--all | program ...]
// Each program runs in a new folder with the files of the tutorial's download and its data, so the download is what is
// tested. BioLang runs twice: as it is, and with a mark printed before each step, which cuts what it prints into the
// steps the page shows; the two must print the same. Exit code 1: something failed, prints something else, or was asked
// for and did not run. The programs and packages come from the same settings as learn/run.mjs.
import { existsSync, mkdirSync, mkdtempSync, readdirSync, readFileSync, rmSync, writeFileSync } from "node:fs";
import { arch, platform, tmpdir } from "node:os";
import { dirname, join, resolve } from "node:path";
import { base, fetchDataset, read } from "./lib.mjs";
import { Missing, tools } from "./tools.mjs";
import { codeSteps, compareText, token, tutorialBundle, tutorialInputs, tutorialPrograms } from "./tutorials.mjs";

const folder = resolve(process.argv[2] ?? ""), args = process.argv.slice(3), all = args.includes("--all"), only = args.filter((a) => a !== "--all");
const facts = JSON.parse(read(folder, "tutorial.json"));
for (const id of only) if (!tutorialPrograms(facts).some((p) => p.id === id)) throw new Error(`the tutorial has no program "${id}"`);
const env = { ...process.env, DO_NOT_TRACK: "1", BIOLANG_NO_UPDATE_CHECK: "1", PYTHONIOENCODING: "utf8", PYTHONUTF8: "1", MPLBACKEND: "Agg", DOTNET_CLI_TELEMETRY_OPTOUT: "1", DOTNET_NOLOGO: "1" };
const version = env.BIOLANG_PACKAGE_VERSION ?? facts.biolang;
const { command, how, shown, tool } = tools(env, version);
const data = {};
for (const d of facts.datasets) data[d.path] = await fetchDataset(d);

// A reference's version is its package's, as its own language reports it.
const packageVersion = (p) => (env.LEARN_TEST_STAND_IN ? env.LEARN_TEST_VERSION ?? "test" : p.run.startsWith("Rscript")
  ? command(".", tool("RSCRIPT", "Rscript"), "-e", `cat(as.character(packageVersion('${p.package}')))`)
  : command(".", tool("PYTHON", "python"), "-c", `import ${p.package}; print(${p.package}.__version__)`));
const isSdk = (p) => facts.implementations.includes(p);
const today = new Date().toISOString().slice(0, 10), system = `${platform()} ${arch()}`;
const MARK = "@@learn-step ";

/** Runs one program in a new folder: its result, what it printed, and the figures it saved. */
function attempt(p, file = p.file) {
  const work = mkdtempSync(join(tmpdir(), "tutorial-"));
  try {
    for (const [name, content] of Object.entries({ ...tutorialBundle(folder, facts, version), ...data, [base(p.file)]: readFileSync(join(folder, file)) })) {
      mkdirSync(dirname(join(work, name)), { recursive: true });
      writeFileSync(join(work, name), content);
    }
    mkdirSync(join(work, "out"), { recursive: true });
    if (isSdk(p)) how[p.id].prepare?.(work);
    const [program, ...rest] = shown(p, work);
    const began = performance.now();
    // `dart run` writes this in front of the output each time it builds the native library.
    const output = command(work, program, ...rest).replace(/^(Running build hooks\.\.\.)+/, "");
    const seconds = Math.round((performance.now() - began) / 100) / 10;
    const figures = {};
    for (const name of readdirSync(join(work, "out")).sort()) {
      const m = name.match(new RegExp(`^${token(p.id)}-(.+)\\.(svg|png)$`));
      if (m) figures[m[1]] = { name, bytes: readFileSync(join(work, "out", name)) };
    }
    const said = (isSdk(p) ? how[p.id].version(work) : packageVersion(p)).trim().split(/\s+/).at(-1);
    return {
      run: { state: "RAN", date: today, version: said, ...(env.BIOLANG_BUILD && isSdk(p) && { build: env.BIOLANG_BUILD }), system, inputs: tutorialInputs(folder, facts, p), seconds },
      output, figures,
    };
  } catch (error) {
    const missing = error instanceof Missing;
    return { run: { state: missing ? "NOT_RUN" : "ERROR", date: today, why: missing ? error.message : error.message.slice(0, 2000) } };
  } finally {
    rmSync(work, { recursive: true, force: true, maxRetries: 5, retryDelay: 200 });
  }
}

/** An SVG drawn as PNG by bl, to compare two pictures that are written differently. */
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
const sameFigure = (ours, theirs) => ours.bytes.equals(theirs.bytes) || (ours.name.endsWith(".svg") && theirs.name.endsWith(".svg") && rasterised(ours.bytes).equals(rasterised(theirs.bytes)));

function keep(name, bytes) {
  mkdirSync(join(folder, "figures"), { recursive: true });
  writeFileSync(join(folder, "figures", name), bytes);
  return `figures/${name}`;
}

const file = join(folder, "results.json");
const before = existsSync(file) ? JSON.parse(read(file)) : {};
const problems = [];
const say = (id, text) => console.log(`${id.padEnd(13)} ${text}`);
const save = (results) => {
  writeFileSync(file, JSON.stringify({ ...results, problems }, null, 2) + "\n");
  if (problems.length) console.log(`\n${problems.length} problems:\n- ${problems.join("\n- ")}`);
  process.exit(problems.length ? 1 : 0);
};

const own = facts.implementations[0];
const ours = attempt(own);
if (ours.run.state !== "RAN") {
  say("biolang", `${ours.run.state} ${ours.run.why}`);
  problems.push(`biolang: ${ours.run.state}: ${ours.run.why}`);
  const runs = { biolang: ours.run };
  for (const p of tutorialPrograms(facts).slice(1)) runs[p.id] = { state: "NOT_RUN", why: "BioLang's own run failed, so nothing was compared with it" };
  save({ schema: 1, runs, output: null, steps: {}, comparisons: {}, figures: {} });
}
say("biolang", `ran in ${ours.run.seconds} s`);

// The same program with a mark before each step: what it prints between two marks is that step's.
const marked = codeSteps(read(folder, own.file));
const steps = {};
{
  const work = mkdtempSync(join(tmpdir(), "steps-"));
  try {
    writeFileSync(join(work, "marked.bl"), Object.entries(marked).map(([n, code]) => (n === "0" ? code : `println("${MARK}${n}")\n${code}`)).join("\n\n") + "\n");
    for (const [name, content] of Object.entries(data)) { mkdirSync(dirname(join(work, name)), { recursive: true }); writeFileSync(join(work, name), content); }
    mkdirSync(join(work, "out"), { recursive: true });
    const said = command(work, ...shown({ ...own, run: "bl run marked.bl" }, work)).replace(/\r\n/g, "\n");
    let now = "0";
    for (const line of `${said}`.split("\n")) {
      if (line.startsWith(MARK)) { now = line.slice(MARK.length).trim(); steps[now] = []; continue; }
      (steps[now] ??= []).push(line);
    }
    for (const n of Object.keys(steps)) steps[n] = steps[n].join("\n");
    const together = Object.values(steps).filter((s) => s !== "").join("\n");
    if (together !== ours.output) problems.push("biolang: cut into steps, it prints something else than when it runs whole");
  } catch (error) {
    problems.push(`biolang: the run with a mark before each step failed: ${error.message.slice(0, 500)}`);
  } finally {
    rmSync(work, { recursive: true, force: true, maxRetries: 5, retryDelay: 200 });
  }
}

const results = { schema: 1, runs: { biolang: ours.run }, output: ours.output, steps, comparisons: {}, figures: {} };
for (const [name, f] of Object.entries(ours.figures)) results.figures[name] = { biolang: { state: "SAVED", file: keep(f.name.replace(/^bl-/, ""), f.bytes) } };

for (const p of tutorialPrograms(facts).slice(1)) {
  const asked = all || only.includes(p.id);
  if (only.length && !asked) {
    // Not asked for now: an earlier result stays while nothing it depends on has changed.
    const old = before.schema === 1 ? before.runs?.[p.id] : undefined;
    const good = old?.state === "RAN" && old.inputs === tutorialInputs(folder, facts, p) && before.output === ours.output;
    results.runs[p.id] = good ? old : { state: "NOT_RUN", why: old ? "The program or BioLang's output changed since" : "Not run yet" };
    if (good) {
      results.comparisons[p.id] = before.comparisons[p.id];
      problems.push(...(before.problems ?? []).filter((w) => w.startsWith(`${p.id}: `)));
      for (const name of Object.keys(results.figures)) if (before.figures?.[name]?.[p.id]) results.figures[name][p.id] = before.figures[name][p.id];
    }
    continue;
  }
  const theirs = attempt(p);
  results.runs[p.id] = theirs.run;
  if (theirs.run.state !== "RAN") {
    say(p.id, `${theirs.run.state} ${theirs.run.why}`);
    if (theirs.run.state === "ERROR" || asked) problems.push(`${p.id}: ${theirs.run.state}`);
    continue;
  }
  const c = compareText(ours.output, theirs.output);
  results.comparisons[p.id] = c;
  say(p.id, `ran in ${theirs.run.seconds} s; ${c.state === "SAME" ? "prints the same" : c.state === "CLOSE" ? `prints the same, numbers within rounding (most different: ${c.where})` : `prints something else, from line ${c.line}`}`);
  if (c.state === "DIFFERENT") {
    problems.push(`${p.id}: prints something else than BioLang from line ${c.line}${c.ours !== undefined ? `: "${c.theirs}", not "${c.ours}"` : `: ${c.why}`}`);
    results.comparisons[p.id].output = theirs.output;
  }
  for (const [name, f] of Object.entries(theirs.figures)) {
    results.figures[name] ??= {};
    if (!isSdk(p)) { results.figures[name][p.id] = { state: "SAVED", file: keep(f.name, f.bytes) }; continue; }
    const mine = ours.figures[name];
    const same = mine && sameFigure(mine, f);
    results.figures[name][p.id] = same ? { state: "SAME", as: f.name } : { state: "DIFFERENT", as: f.name, file: keep(f.name, f.bytes) };
    if (!same) problems.push(`${p.id}: ${f.name} is not BioLang's figure`);
  }
  if (isSdk(p)) for (const name of Object.keys(ours.figures)) if (!theirs.figures[name]) problems.push(`${p.id}: it saved no ${token(p.id)}-${name}`);
}
save(results);
