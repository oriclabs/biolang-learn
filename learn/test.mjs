// node --test learn/test.mjs: what must not pass, does not. Needs no BioLang: small stand-ins play the programs.
import assert from "node:assert/strict";
import { spawnSync } from "node:child_process";
import { createHash } from "node:crypto";
import { existsSync, mkdirSync, mkdtempSync, readFileSync, rmSync, writeFileSync } from "node:fs";
import { tmpdir } from "node:os";
import { join } from "node:path";
import { after, test } from "node:test";
import { problems, review } from "./check.mjs";
import { compareColumn, compareList, courses, here, installCommands, judge, lessons, parseCsv, programs, proofInputs, shownCommand, unzipMember, zip } from "./lib.mjs";

const table = (rows) => parseCsv("gene,log2fc,pvalue,padj\n" + rows.map((r) => r.join(",")).join("\n") + "\n");
const GOOD = [["A", 1, 0.001, 0.003], ["B", -2, 0.01, 0.02], ["C", 0.5, 0.5, 0.6], ["D", 0, "NA", "NA"]];

test("tables are compared by row name and value", () => {
  const ours = table(GOOD);
  assert.equal(compareColumn(ours, table([...GOOD].reverse()), "log2fc").share, 1);
  assert.equal(compareColumn(ours, table(GOOD.with(0, ["A", 1.0005, 0.001, 0.003])), "log2fc").share, 1);
  assert.deepEqual(compareColumn(ours, table(GOOD.with(0, ["A", 1.01, 0.001, 0.003])), "log2fc").worst, { row: "A", ours: 1, theirs: 1.01 });
  assert.equal(compareColumn(ours, table(GOOD.with(0, ["A", 1.0005, 0.001, 0.003])), "log2fc", "sdk").same, 3);
  assert.equal(compareColumn(ours, table(GOOD.with(3, ["D", 0, 0.2, "NA"])), "pvalue").same, 3, "a value only one side has");
  assert.equal(compareColumn(ours, table(GOOD.slice(1)), "log2fc").same, 3, "a row only one side has");
});

test("lists of the same length with other genes do not match", () => {
  const list = compareList(table(GOOD), table([["A", 1, 0.001, 0.003], ["B", -2, 0.5, 0.6], ["C", 0.5, 0.01, 0.02], ["D", 0, "NA", "NA"]]));
  assert.deepEqual([list.ours, list.theirs, list.shared, list.rows], [2, 2, 1, 3]);
});

test("a difference needs a reason, a limit, and must still be there", () => {
  const found = [{ table: "t.csv", column: "log2fc", rows: 100, same: 95, share: 0.95 }];
  const why = { tables: ["t.csv"], columns: ["log2fc"], reason: "METHOD", least: 0.9 };
  assert.equal(judge(found, []).rows[0].reason, "UNKNOWN");
  assert.equal(judge(found, []).errors.length, 1);
  assert.equal(judge(found, [why]).errors.length, 0);
  assert.equal(judge(found, [why]).rows[0].state, "DIFFERENT", "an explained difference is still no match");
  assert.match(judge(found, [{ ...why, least: 0.99 }]).errors[0], /no less than 99%/);
  assert.match(judge([{ ...found[0], same: 100, share: 1 }], [why]).errors[0], /Remove the reason/);
});

test("quoted cells and repeated rows", () => {
  assert.equal(parseCsv('g,x\n"a,""b""",1\r\n').rows.get('a,"b"').x, 1);
  assert.throws(() => parseCsv("g,x\na,1\na,2\n"), /two rows/);
});

const made = [];
after(() => made.forEach((f) => rmSync(f, { recursive: true, force: true })));
// The lessons' data comes from a cache, as the runner keeps downloads: seeded here with the one test file.
const dataCacheDir = mkdtempSync(join(tmpdir(), "lesson-data-"));
made.push(dataCacheDir);
writeFileSync(join(dataCacheDir, createHash("sha256").update("data\n").digest("hex")), "data\n");
/** A lesson whose programs are small Node scripts, run by the real runner. */
function lesson(change = {}) {
  const folder = mkdtempSync(join(tmpdir(), "lesson-test-"));
  made.push(folder);
  const csv = (rows) => "gene,log2fc,pvalue,padj\n" + rows.map((r) => r.join(",")).join("\n") + "\n";
  const program = (rows, count) => `process.getBuiltinModule("fs").writeFileSync("t.csv", ${JSON.stringify(csv(rows))}); console.log("changed: ${count}");`;
  const write = (name, text) => { mkdirSync(join(folder, name, ".."), { recursive: true }); writeFileSync(join(folder, name), text); };
  write("lesson.bl", program(GOOD, 2));
  write("ex.bl", 'console.log("1. yes");');
  write("lesson.py", change.python ?? program(GOOD, 2));
  write("ref.R", change.reference ?? program(GOOD, 2));
  write("ATTRIBUTION.md", "x");
  write("lesson.md", "# T\n");
  write("lesson.json", JSON.stringify({
    schema: 3, title: "T", summary: "S", biolang: "1.0.0", source: { title: "", authors: "", licence: "MIT", url: "" },
    datasets: [{ path: "data/d.txt", url: "https://example.org/d.txt", sha256: createHash("sha256").update("data\n").digest("hex") }],
    implementations: [{ id: "biolang", name: "B", file: "lesson.bl", run: "bl run lesson.bl" }, { id: "python", name: "P", file: "lesson.py", run: change.pythonRun ?? "python lesson.py" }],
    references: [{ id: "bioconductor", name: "R", file: "ref.R", run: "Rscript ref.R", differences: change.differences ?? [] }],
    tables: [{ file: "t.csv", columns: ["log2fc", "pvalue", "padj"] }],
    checks: [{ what: "Changed", pattern: "changed: (\\d+)", table: "t.csv" }],
    exercises: { file: "ex.bl", answers: [change.answer ?? "yes"] },
  }));
  return { folder, write, program, results: () => JSON.parse(readFileSync(join(folder, "results.json"), "utf8")) };
}
const run = (l, args = [], env = {}) => spawnSync(process.execPath, [join(here, "run.mjs"), l.folder, ...args], {
  encoding: "utf8", env: { ...process.env, LEARN_TEST_STAND_IN: "1", BIOLANG_LEARN_DATA: dataCacheDir, BIOLANG_CLI: process.execPath, PYTHON: process.execPath, RSCRIPT: process.execPath, ...env },
});

test("a lesson in order passes, and the numbers of its reference are compared", () => {
  const l = lesson(), ran = run(l);
  assert.equal(ran.status, 0, ran.stdout + ran.stderr);
  assert.ok(l.results().comparisons.bioconductor.every((r) => r.state === "MATCH"));
});

test("a reference with other numbers fails", () => {
  const l = lesson(), zeros = GOOD.map(([g]) => [g, 0, 1, 1]);
  l.write("ref.R", l.program(zeros, 0));
  const ran = run(l);
  assert.equal(ran.status, 1);
  assert.match(ran.stdout, /bioconductor: t\.csv log2fc: 25\.00% the same, with no reason/);
});

test("a printed number that is not in the table fails", () => {
  const l = lesson();
  l.write("ref.R", l.program(GOOD, 0));
  assert.match(run(l).stdout, /it prints 0, but t\.csv has 2/);
});

test("an SDK must give BioLang's numbers to nine digits", () => {
  const l = lesson();
  l.write("lesson.py", l.program(GOOD.with(0, ["A", 1.0001, 0.001, 0.003]), 2));
  assert.equal(run(l).status, 1);
});

test("a run that fails or cannot start does not keep the old result", () => {
  const l = lesson();
  assert.equal(run(l).status, 0);
  l.write("ref.R", "process.exit(3)");
  assert.equal(run(l).status, 1);
  assert.equal(l.results().runs.bioconductor.state, "ERROR");
  assert.equal(l.results().runs.bioconductor.output, undefined);
  assert.equal(l.results().comparisons.bioconductor, undefined);
  const gone = run(l, ["python"], { PYTHON: "no-such-program" });
  assert.equal(gone.status, 1, "asked for, so it is an error");
  assert.equal(l.results().runs.python.state, "NOT_RUN");
});

test("a result not asked for again stays only while nothing it depends on changed", () => {
  const l = lesson();
  run(l);
  run(l, ["python"]);
  assert.equal(l.results().runs.bioconductor.state, "RAN");
  l.write("ref.R", l.program(GOOD, 2) + "\n");
  run(l, ["python"]);
  assert.equal(l.results().runs.bioconductor.state, "NOT_RUN");
});

test("a wrong exercise answer fails", () => {
  const ran = run(lesson({ answer: "no" }));
  assert.equal(ran.status, 1);
  assert.match(ran.stdout, /exercises/);
});

test("the check refuses what a lesson may not have", () => {
  const l = lesson({ python: 'bl.eval("1 + 1")' });
  const text = problems(l.folder).join("\n");
  for (const want of [/runs BioLang code with eval/, /no program for go/, /category/, /source\.changed/]) assert.match(text, want);
});

test("the zip opens and holds the files", () => {
  const folder = mkdtempSync(join(tmpdir(), "lesson-zip-"));
  writeFileSync(join(folder, "a.zip"), zip("lesson", { "data/x.txt": "x", "README.txt": "hello" }));
  const listed = spawnSync(process.platform === "win32" ? "C:/Windows/System32/tar.exe" : "unzip", process.platform === "win32" ? ["-tf", join(folder, "a.zip")] : ["-Z1", join(folder, "a.zip")], { encoding: "utf8" });
  assert.equal(listed.stdout.trim().split(/\r?\n/).join(" "), "lesson/data/x.txt lesson/README.txt");
  rmSync(folder, { recursive: true });
});

test("a member of a zip archive comes out whole", () => {
  const text = "chr1\t10\t20\n".repeat(50);
  const packed = zip("project", { "data/peaks.bed": text, "README.txt": "hello" });
  assert.equal(unzipMember(packed, "project/data/peaks.bed").toString(), text);
  assert.throws(() => unzipMember(packed, "project/none.txt"), /no project\/none\.txt/);
});

test("the program reads its data from the cache, not from the lesson's folder", () => {
  const l = lesson();
  l.write("lesson.bl", 'if (process.getBuiltinModule("fs").readFileSync("data/d.txt", "utf8") !== "data\\n") process.exit(5);' + l.program(GOOD, 2));
  const ran = run(l);
  assert.equal(ran.status, 0, ran.stdout + ran.stderr);
});

// What a run found stays in results.json, and the check judges it again: a run that failed cannot pass later.
test("a reference below the share its reason allows fails the run and every later check", () => {
  const half = GOOD.map(([g, f, p, q], i) => [g, i % 2 ? f : f + 1, p, q]);
  const l = lesson({ reference: lesson().program(half, 2), differences: [{ tables: ["t.csv"], columns: ["log2fc"], reason: "METHOD", least: 0.9 }] });
  const ran = run(l, [], { BIOLANG_BUILD: "test" });
  assert.equal(ran.status, 1);
  for (const strict of [false, true]) assert.match(problems(l.folder, { strict }).join("\n"), /bioconductor: t\.csv log2fc: 50\.00% the same, but its reason allows no less than 90%/);
});

test("an SDK that prints something else than BioLang fails every later check", () => {
  const l = lesson();
  l.write("lesson.py", l.program(GOOD, 2) + 'console.log("more");');
  assert.equal(run(l, [], { BIOLANG_BUILD: "test" }).status, 1);
  for (const strict of [false, true]) assert.match(problems(l.folder, { strict }).join("\n"), /python: it prints something else than BioLang/);
});

test("the version each run reports must be the one the lesson is for", () => {
  const l = lesson();
  assert.equal(run(l, [], { LEARN_TEST_VERSION: "1.9.1" }).status, 0);
  assert.equal(l.results().runs.python.version, "1.9.1");
  const said = (strict) => problems(l.folder, { strict }).join("\n");
  assert.match(said(true), /python ran on BioLang 1\.9\.1, but the lesson is for 1\.0\.0/);
  assert.match(said(false), /biolang ran on BioLang 1\.9\.1, but the lesson is for 1\.0\.0: name a local build/);
  run(l, [], { LEARN_TEST_VERSION: "1.9.1", BIOLANG_BUILD: "a local build" });
  assert.doesNotMatch(said(false), /ran on BioLang/, "a named local build is allowed while not releasing");
  assert.match(said(true), /biolang ran on BioLang 1\.9\.1 \(a local build\), but the lesson is for 1\.0\.0/);
  run(l, [], { LEARN_TEST_VERSION: "1.0.0" });
  assert.doesNotMatch(said(true), /ran on BioLang/);
});

test("a change to the exercises, their answers or the rules makes the stored results out of date", () => {
  const l = lesson();
  assert.equal(run(l, [], { BIOLANG_BUILD: "test" }).status, 0);
  const said = () => problems(l.folder).join("\n");
  assert.doesNotMatch(said(), /run learn\/run\.mjs again/);
  const facts = JSON.parse(readFileSync(join(l.folder, "lesson.json"), "utf8"));
  l.write("lesson.json", JSON.stringify({ ...facts, exercises: { ...facts.exercises, answers: ["no"] } }));
  assert.match(said(), /the exercises or their answers changed/);
  l.write("lesson.json", JSON.stringify(facts));
  l.write("ex.bl", 'console.log("1. yes"); ');
  assert.match(said(), /the exercises or their answers changed/);
  l.write("ex.bl", 'console.log("1. yes");');
  const rules = { ...facts, references: [{ ...facts.references[0], differences: [{ tables: ["t.csv"], columns: ["log2fc"], reason: "METHOD", least: 0.5 }] }] };
  l.write("lesson.json", JSON.stringify(rules));
  assert.match(said(), /the result of bioconductor is of an older ref\.R or older rules/);
  l.write("lesson.json", JSON.stringify({ ...facts, checks: [{ ...facts.checks[0], pattern: "changed (\\d+)" }] }));
  assert.match(said(), /the result of python is of an older lesson\.py or older rules/);
});

test("the proof is out of date when its program or its rules change", () => {
  const l = lesson();
  l.write("proof.bl", "1");
  const facts = { ...JSON.parse(readFileSync(join(l.folder, "lesson.json"), "utf8")), proof: { file: "proof.bl", with: "bioconductor", differences: [] } };
  const before = proofInputs(l.folder, facts);
  l.write("proof.bl", "2");
  assert.notEqual(proofInputs(l.folder, facts), before);
  l.write("proof.bl", "1");
  assert.notEqual(proofInputs(l.folder, { ...facts, proof: { ...facts.proof, differences: [{ reason: "METHOD" }] } }), before);
});

test("a BioLang run that fails leaves no earlier result standing", () => {
  const l = lesson();
  assert.equal(run(l, [], { BIOLANG_BUILD: "test" }).status, 0);
  const gone = run(l, [], { BIOLANG_BUILD: "test", BIOLANG_CLI: "no-such-program" });
  assert.equal(gone.status, 1);
  const r = l.results();
  assert.notEqual(r.runs.biolang.state, "RAN");
  assert.equal(r.runs.python.state, "NOT_RUN");
  assert.equal(r.runs.bioconductor.state, "NOT_RUN");
  assert.deepEqual(r.comparisons, {});
  assert.match(problems(l.folder).join("\n"), /BioLang's own run did not pass/);
});

test("the runner runs the command the page shows", () => {
  const l = lesson({ pythonRun: "python other.py" });
  assert.equal(run(l, [], { BIOLANG_BUILD: "test" }).status, 1);
  assert.equal(l.results().runs.python.state, "ERROR", "the page says other.py, which the download does not have");
});

test("a C program is where its page runs it, ./lesson in the lesson's folder", () => {
  const cmake = readFileSync(join(here, "projects", "c", "CMakeLists.txt"), "utf8");
  assert.match(cmake, /CMAKE_RUNTIME_OUTPUT_DIRECTORY\$\{config\} "\$\{CMAKE_SOURCE_DIR\}"/);
  assert.match(cmake, /copy_if_different "\$\{library\}" "\$\{CMAKE_SOURCE_DIR\}"/);
  for (const [course, name] of lessons()) {
    const facts = JSON.parse(readFileSync(join(courses, course, name, "lesson.json"), "utf8"));
    for (const p of programs(facts)) {
      const [program] = shownCommand(p.run, p.id, {}, "/work", false);
      if (p.id === "c") assert.equal(program, join("/work", "lesson"), `${course}/${name}`);
      else assert.equal(program, p.run.split(" ")[0], `${course}/${name} ${p.id}`);
    }
  }
  for (const id of ["javascript", "dart", "dotnet", "go", "c"]) assert.ok(installCommands(id, "1.0.0").length, `${id} shows how to install`);
});

test("the published site has pages only for lessons that pass the release check", () => {
  const site = mkdtempSync(join(tmpdir(), "learn-site-"));
  made.push(site);
  const built = spawnSync(process.execPath, [join(here, "build.mjs"), site, "--released"], { encoding: "utf8" });
  assert.equal(built.status, 0, built.stderr);
  const home = readFileSync(join(site, "index.html"), "utf8");
  assert.match(readFileSync(join(site, "404.html"), "utf8"), /Not found/, "without it, Pages answers a missing lesson with the home page");
  for (const [course, name] of lessons()) {
    const passes = problems(join(courses, course, name), { strict: true }).length === 0;
    assert.equal(existsSync(join(site, course, name, "index.html")), passes, `${course}/${name}`);
    assert.equal(home.includes(`${course}/${name}/index.html`), passes, `${course}/${name} on the home page`);
    if (!passes) assert.match(readFileSync(join(site, course, "index.html"), "utf8"), /Not published yet/);
  }
});

test("a draft shows what its results lack as notes, and is never released", () => {
  const half = GOOD.map(([g, f, p, q], i) => [g, i % 2 ? f : f + 1, p, q]);
  const l = lesson({ reference: lesson().program(half, 2) });
  assert.equal(run(l, [], { BIOLANG_BUILD: "test" }).status, 1);
  const facts = JSON.parse(readFileSync(join(l.folder, "lesson.json"), "utf8"));
  l.write("lesson.json", JSON.stringify({ ...facts, draft: "The engine changed; waiting for 1.10." }));
  const loose = review(l.folder);
  assert.doesNotMatch(loose.wrong.join("\n"), /bioconductor: t\.csv log2fc/);
  assert.match(loose.notes.join("\n"), /bioconductor: t\.csv log2fc/);
  assert.match(problems(l.folder, { strict: true }).join("\n"), /a draft is not published: The engine changed/);
  assert.match(problems(l.folder, { strict: true }).join("\n"), /bioconductor: t\.csv log2fc/);
  l.write("lesson.json", JSON.stringify({ ...facts, draft: "" }));
  assert.match(problems(l.folder).join("\n"), /say why the lesson is a draft/);
});
