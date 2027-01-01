// node --test learn/test.mjs: what must not pass, does not. Needs no BioLang: small stand-ins play the programs.
import assert from "node:assert/strict";
import { spawnSync } from "node:child_process";
import { createHash } from "node:crypto";
import { existsSync, mkdirSync, mkdtempSync, readFileSync, rmSync, writeFileSync } from "node:fs";
import { tmpdir } from "node:os";
import { dirname, join } from "node:path";
import { after, test } from "node:test";
import { gunzipSync, gzipSync } from "node:zlib";
import { problems, review, reviewApp, reviewTutorial } from "./check.mjs";
import { apps } from "./apps.mjs";
import { archiveMember, compareColumn, compareList, courses, here, installCommands, judge, lessons, parseCsv, programs, proofInputs, shownCommand, untarMember, unzipMember, zip } from "./lib.mjs";
import { codeSteps, compareText, tutorials } from "./tutorials.mjs";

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

test("a reference that has not run fails the check, even in a draft, or its page has nothing beside BioLang's", () => {
  const l = lesson();
  run(l);
  l.write("ref.R", l.program(GOOD, 2) + "\n");
  run(l, ["python"]);
  assert.match(problems(l.folder).join("\n"), /bioconductor has not run since BioLang's results changed/);
  const facts = JSON.parse(readFileSync(join(l.folder, "lesson.json"), "utf8"));
  l.write("lesson.json", JSON.stringify({ ...facts, draft: "SDKs later" }));
  assert.match(review(l.folder).wrong.join("\n"), /bioconductor has not run/);
});

test("a lesson of pairs cuts each step into as many pieces in every program, a blank line ending each", () => {
  const l = lesson();
  l.write("lesson.md", "# T\n\n## Step: Count\n");
  l.write("lesson.bl", "// Count\nconst a = 1;\n\nconsole.log(a);\n");
  l.write("ref.R", "// Count\nconst a = 1; console.log(a);\n");
  const facts = JSON.parse(readFileSync(join(l.folder, "lesson.json"), "utf8"));
  assert.doesNotMatch(review(l.folder).wrong.join("\n"), /pieces/, "only a lesson of pairs is held to them");
  l.write("lesson.json", JSON.stringify({ ...facts, pairs: true }));
  assert.match(review(l.folder).wrong.join("\n"), /ref\.R, step "Count": 1 pieces, BioLang 2/);
  l.write("ref.R", "// Count\nconst a = 1;\n  \nconsole.log(a);\n");
  assert.doesNotMatch(review(l.folder).wrong.join("\n"), /pieces/);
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

/** A .tar.gz of files (name to text), as tar writes it; a name over 100 bytes gets a GNU long-name entry. */
function tarGz(files) {
  const header = (name, size, type) => {
    const h = Buffer.alloc(512);
    h.write(name.slice(0, 100), 0);
    h.write("0000644\0", 100);
    h.write(size.toString(8).padStart(11, "0") + "\0", 124);
    h.write(" ".repeat(8), 148);
    h.write(type, 156);
    h.write("ustar\0" + "00", 257);
    h.write((h.reduce((a, b) => a + b, 0).toString(8).padStart(6, "0")) + "\0 ", 148);
    return h;
  };
  const pad = (b) => Buffer.concat([b, Buffer.alloc((512 - (b.length % 512)) % 512)]);
  const parts = [];
  for (const [name, text] of Object.entries(files)) {
    const body = Buffer.from(text);
    if (name.length > 100) parts.push(header("././@LongLink", name.length + 1, "L"), pad(Buffer.from(name + "\0")));
    parts.push(header(name, body.length, "0"), pad(body));
  }
  return gzipSync(Buffer.concat([...parts, Buffer.alloc(1024)]));
}

test("a member of a tar.gz archive comes out whole, long names too", () => {
  const long = `pkg/${"deep/".repeat(25)}counts.tsv`;
  const packed = tarGz({ "pkg/DESCRIPTION": "Package: pkg\n", "pkg/data/a.rda": "x".repeat(700), [long]: "gene\t1\n" });
  assert.equal(untarMember(packed, "pkg/data/a.rda").toString(), "x".repeat(700));
  assert.equal(untarMember(packed, long).toString(), "gene\t1\n");
  assert.throws(() => untarMember(packed, "pkg/none"), /no pkg\/none/);
});

test("a member of a plain tar, as GEO's _RAW.tar files are, comes out whole", () => {
  const plain = gunzipSync(tarGz({ "GSM1_a.txt.gz": "gz bytes", "GSM2_b.txt.gz": "other" }));
  assert.equal(archiveMember(plain, { format: "tar", member: "GSM2_b.txt.gz" }).toString(), "other");
});

test("an archive's format is zip, tar.gz or tar", () => {
  const l = lesson();
  const file = join(l.folder, "lesson.json"), facts = JSON.parse(readFileSync(file, "utf8"));
  facts.datasets.push({ path: "data/t.rda", title: "t", url: "https://x/p.tar.gz", page: "https://x/", bytes: 1, sha256: "a".repeat(64),
    archive: { member: "p/t.rda", sha256: "b".repeat(64), bytes: 2, format: "tar.bz2" } });
  writeFileSync(file, JSON.stringify(facts));
  assert.match(problems(l.folder).join("\n"), /archive\.format is zip, tar\.gz or tar, not tar\.bz2/);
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
    if (!passes) assert.match(readFileSync(join(site, course, "index.html"), "utf8"), /Coming (with BioLang [0-9.]+|soon)/);
  }
  // Every link of the home and tutorials pages that stays on the site leads to a page.
  for (const page of ["index.html", join("tutorials", "index.html"), join("courses", "index.html")]) {
    const text = readFileSync(join(site, page), "utf8");
    for (const [, href] of text.matchAll(/href="([^"]+)"/g)) {
      if (/^(https?:|mailto:|#)/.test(href)) continue;
      const path = href.split(/[?#]/)[0];
      if (!path) continue;
      assert.ok(existsSync(join(site, dirname(page), path)), `${page} links to ${href}, which is not there`);
    }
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

// Tutorials: one program in every language and in the usual tools, which must all print what BioLang prints.
test("what two programs print is compared as biolang-samples compares it", () => {
  assert.equal(compareText("gc 0.5294\nn 3\n", "gc 0.5294\nn 3").state, "SAME");
  assert.equal(compareText("gc 0.5294", "gc 0.529412").state, "CLOSE", "the less precise number's rounding");
  assert.equal(compareText("n 3", "n 3.0").state, "CLOSE", "3 and 3.0 are the same");
  assert.equal(compareText("gc 0.5294", "gc 0.5296").state, "DIFFERENT");
  assert.equal(compareText("n 3", "n 4").state, "DIFFERENT", "two whole numbers must be equal");
  assert.equal(compareText("gc high", "gc low").state, "DIFFERENT");
  assert.equal(compareText("a\nb", "a").state, "DIFFERENT");
});

test("a program is cut at its step comments, in every language", () => {
  assert.deepEqual(codeSteps("let a = 1\n\n# Step 1: read\nread()\n# Step 2: count\ncount()\n"), { 0: "let a = 1", 1: "# Step 1: read\nread()", 2: "# Step 2: count\ncount()" });
  assert.deepEqual(Object.keys(codeSteps("int x;\n    // Step 1: a\n/* Step 2: b */\n")), ["0", "1", "2"]);
});

const TUTORIAL_LANGUAGES = [["biolang", "t.bl", "bl run t.bl"], ["python", "t.py", "python t.py"], ["r", "t.R", "Rscript t.R"], ["javascript", "t.mjs", "node t.mjs"],
  ["dart", "t.dart", "dart run t.dart"], ["dotnet", "T.cs", "dotnet run"], ["go", "t.go", "go run t.go"], ["c", "t.c", "./t"]];
/** A tutorial whose BioLang, Python and reference programs are small Node scripts; the other languages are never run. */
function tutorial(change = {}) {
  const folder = mkdtempSync(join(tmpdir(), "tutorial-test-"));
  made.push(folder);
  const write = (name, text) => { mkdirSync(join(folder, name, ".."), { recursive: true }); writeFileSync(join(folder, name), text); };
  const program = (gc = "0.5294") => `function println(x) { console.log(x); }\n// Step 1: read\nprintln("read " + process.getBuiltinModule("fs").readFileSync("data/d.txt", "utf8").trim());\n// Step 2: count\nprintln("gc ${gc}");\n`;
  for (const [id, file] of TUTORIAL_LANGUAGES) write(`code/${file}`, id === "biolang" ? program() : id === "python" ? change.python ?? program() : "// Step 1: read\n// Step 2: count\n");
  write("reference/ref.R", change.reference ?? program("0.529412"));
  write("ATTRIBUTION.md", "x");
  write("tutorial.md", "# T\n\nAbout it.\n\n## Step 1: Read\n\nRead it.\n\n{python} In Python.\n\n## Step 2: Count\n\nCount it.\n");
  write("tutorial.json", JSON.stringify({
    schema: 1, id: "t", order: 1, title: "T", summary: "S", category: "Sequences", tags: ["x"], level: "Beginner", minutes: 5, biolang: "1.0.0", from: "https://example.org/t.html",
    source: { text: "Ours." }, sample: { url: "https://example.org" },
    datasets: [{ path: "data/d.txt", title: "d", url: "https://example.org/d.txt", page: "https://example.org", bytes: 5, sha256: createHash("sha256").update("data\n").digest("hex") }],
    implementations: TUTORIAL_LANGUAGES.map(([id, file, run]) => ({ id, name: id, file: `code/${file}`, run })),
    references: [{ id: "bioconductor", name: "R", tool: "Bioconductor", file: "reference/ref.R", run: "Rscript ref.R", package: "Biostrings", needs: "R" }],
  }));
  return { folder, write, results: () => JSON.parse(readFileSync(join(folder, "results.json"), "utf8")) };
}
const runTutorial = (t, args = ["biolang", "python", "bioconductor"], env = {}) => spawnSync(process.execPath, [join(here, "run-tutorial.mjs"), t.folder, ...args], {
  encoding: "utf8", env: { ...process.env, LEARN_TEST_STAND_IN: "1", LEARN_TEST_VERSION: "1.0.0", BIOLANG_LEARN_DATA: dataCacheDir, BIOLANG_CLI: process.execPath, PYTHON: process.execPath, RSCRIPT: process.execPath, ...env },
});

test("a tutorial is run whole and step by step, and its reference may round", () => {
  const t = tutorial(), ran = runTutorial(t);
  assert.equal(ran.status, 0, ran.stdout + ran.stderr);
  const r = t.results();
  assert.deepEqual(r.steps, { 1: "read data", 2: "gc 0.5294" });
  assert.equal(r.comparisons.python.state, "SAME");
  assert.equal(r.comparisons.bioconductor.state, "CLOSE");
  const found = reviewTutorial(t.folder);
  assert.deepEqual(found.wrong, [], "the languages not run are not run yet, which only the release check refuses");
  assert.match(reviewTutorial(t.folder, { strict: true }).wrong.join("\n"), /go: no result with the published packages/);
});

test("a tutorial program that prints something else fails, now and in later checks", () => {
  const t = tutorial({ python: "console.log('read data'); console.log('gc 0.6');" }), ran = runTutorial(t);
  assert.equal(ran.status, 1);
  assert.match(ran.stdout, /python: prints something else than BioLang from line 2/);
  assert.equal(t.results().comparisons.python.state, "DIFFERENT");
  assert.match(reviewTutorial(t.folder).wrong.join("\n"), /python: it prints something else than BioLang/);
});

test("a tutorial's results go stale when a program or its rules change, and steps must match the text", () => {
  const t = tutorial();
  assert.equal(runTutorial(t).status, 0);
  t.write("code/t.py", "function println(x) { console.log(x); }\n// Step 1: read\nprintln('read data');\n// Step 2: count\nprintln('gc 0.5294');\n");
  assert.match(reviewTutorial(t.folder).wrong.join("\n"), /the result of python is of an older t\.py/);
  t.write("code/t.go", "// Step 1: read\n");
  assert.match(reviewTutorial(t.folder).wrong.join("\n"), /code\/t\.go has no "Step 2:" comment/);
  t.write("tutorial.md", "# T\n\n## Step 1: Read\n\n{perl} No.\n");
  assert.match(reviewTutorial(t.folder).wrong.join("\n"), /a note for "perl"/);
});

test("a failed BioLang run of a tutorial leaves nothing to compare with", () => {
  const t = tutorial();
  assert.equal(runTutorial(t).status, 0);
  t.write("code/t.bl", "process.exit(2)");
  assert.equal(runTutorial(t).status, 1);
  const r = t.results();
  assert.equal(r.runs.biolang.state, "ERROR");
  assert.equal(r.runs.python.state, "NOT_RUN");
  assert.match(reviewTutorial(t.folder).wrong.join("\n"), /BioLang's own run did not pass/);
});

test("every tutorial passes its check, and the published site links only to tutorials that pass the release check", () => {
  for (const t of tutorials()) assert.deepEqual(reviewTutorial(t.folder).wrong, [], t.name);
  const site = mkdtempSync(join(tmpdir(), "learn-site-"));
  made.push(site);
  const built = spawnSync(process.execPath, [join(here, "build.mjs"), site, "--released"], { encoding: "utf8" });
  assert.equal(built.status, 0, built.stderr);
  const home = readFileSync(join(site, "index.html"), "utf8"), list = readFileSync(join(site, "tutorials", "index.html"), "utf8");
  for (const t of tutorials()) {
    const passes = reviewTutorial(t.folder, { strict: true }).wrong.length === 0;
    assert.equal(existsSync(join(site, "tutorials", t.name, "index.html")), passes, t.name);
    assert.equal(list.includes(`${t.name}/index.html`), passes, `${t.name} in the list of tutorials`);
    if (!passes && !t.facts.draft) assert.ok(list.includes(t.facts.from), `${t.name} links to its old page while it has none here`);
    if (JSON.parse(readFileSync(join(here, "listed.json"), "utf8")).some((l) => l.tutorial === t.name)) {
      const where = passes ? `tutorials/${t.name}/index.html` : t.facts.draft ? null : t.facts.from;
      assert.equal(home.includes(`tutorials/${t.name}/index.html`), passes, `${t.name} on the home page`);
      if (where) assert.ok(home.includes(where), `${t.name} on the home page`);
    }
  }
});

test("a notebook lesson is checked as it was copied, with its own licence", async () => {
  const { reviewNotebook } = await import("./check.mjs");
  const { notebookLessons, nonCommercial, shareAlike, cells } = await import("./notebooks.mjs");
  const real = notebookLessons().find((l) => nonCommercial(l.facts.licence) && existsSync(join(l.folder, "results.json")) && !reviewNotebook(l.folder).wrong.length);
  if (!real) return;
  const work = mkdtempSync(join(tmpdir(), "notebook-test-"));
  try {
    const copy = join(work, real.name);
    const { cpSync } = await import("node:fs");
    cpSync(real.folder, copy, { recursive: true });
    assert.deepEqual(reviewNotebook(copy).wrong, []);
    const facts = JSON.parse(readFileSync(join(copy, "notebook.json"), "utf8"));
    const attribution = join(copy, "lesson", "ATTRIBUTION.md"), kept = readFileSync(attribution);
    writeFileSync(attribution, `${kept}\nEdited here.\n`);
    assert.ok(reviewNotebook(copy).wrong.some((w) => /ATTRIBUTION\.md is not the file of biolang-lessons/.test(w)), "an edited attribution");
    writeFileSync(attribution, kept);
    writeFileSync(join(copy, "notebook.json"), JSON.stringify({ ...facts, licence: "CC BY-SA 2.0" }));
    assert.ok(reviewNotebook(copy).wrong.some((w) => /not one this site knows/.test(w)), "a licence it does not know");
    writeFileSync(join(copy, "notebook.json"), JSON.stringify({ ...facts, licence: "CC BY-NC 4.0; code GPL-3" }));
    assert.ok(reviewNotebook(copy).wrong.some((w) => /only data may be under the GPL/.test(w)), "GPL code");
    writeFileSync(join(copy, "notebook.json"), JSON.stringify(facts));
    const results = JSON.parse(readFileSync(join(copy, "results.json"), "utf8"));
    const part = Object.keys(results.parts)[0];
    results.parts[part].cells[0] = { n: 1, error: "boom" };
    writeFileSync(join(copy, "results.json"), JSON.stringify(results));
    assert.ok(reviewNotebook(copy).wrong.some((w) => /cell 1 failed/.test(w)), "a failed cell");
    results.run = { ...results.run, build: "local" };
    writeFileSync(join(copy, "results.json"), JSON.stringify(results));
    assert.ok(reviewNotebook(copy, { strict: true }).wrong.some((w) => /not a published BioLang/.test(w)), "a local build");
  } finally { rmSync(work, { recursive: true, force: true }); }
  assert.ok(nonCommercial("CC BY-NC-SA 4.0") && shareAlike("CC BY-NC-SA") && !nonCommercial("CC BY 4.0; code MIT"));
  assert.deepEqual(cells("# T\n\n```biolang\n1 + 1\n```\n\n```text\nnot code\n```\n").map((c) => c.kind), ["markdown", "code", "markdown"]);
});

test("a notebook page shows a NonCommercial licence's terms and the attribution", async () => {
  const { licenceSection, notebookMarkdown } = await import("./build-notebooks.mjs");
  const { notebookLessons, NC_TERMS } = await import("./notebooks.mjs");
  const nc = notebookLessons().find((l) => /NC/.test(l.facts.licence));
  if (!nc) return;
  const section = licenceSection(nc);
  assert.ok(section.includes(NC_TERMS.slice(NC_TERMS.indexOf(":") + 2, NC_TERMS.indexOf(":") + 30)));
  assert.ok(section.includes(nc.facts.licence.split(";")[0].trim()));
  assert.match(notebookMarkdown("| a | b |\n|---|--:|\n| 1 | 2 |"), /<th>a<\/th><th>b<\/th><\/tr><tr><td>1<\/td>/);
  assert.match(notebookMarkdown("> quote\n>\n> more"), /<blockquote>/);
});

test("a lesson's data is fetched once per download, and each language gets its fetcher", async () => {
  const { downloads, fetcher } = await import("./fetchers.mjs");
  const zipped = { member: "", sha256: "z".repeat(64), bytes: 9 };
  const datasets = [
    { path: "data/a.txt", url: "https://x/a.txt", page: "https://x/", bytes: 1, sha256: "a".repeat(64) },
    { path: "data/b.txt", url: "https://x/p.zip", page: "https://x/", bytes: 1, sha256: "b".repeat(64), archive: { ...zipped, member: "p/b.txt" } },
    { path: "data/c.txt", url: "https://x/p.zip", page: "https://x/", bytes: 1, sha256: "c".repeat(64), archive: { ...zipped, member: "p/c.txt" } },
  ];
  const list = downloads(datasets);
  assert.deepEqual(list.map((d) => [d.url, d.archive, d.sha256, d.files.map((f) => f.member || f.path)]),
    [["https://x/a.txt", false, "a".repeat(64), ["data/a.txt"]], ["https://x/p.zip", true, "z".repeat(64), ["p/b.txt", "p/c.txt"]]]);
  for (const file of ["x.bl", "x.py", "x.R", "x.mjs", "x.go", "x.cs", "x.dart", "x.c"]) {
    const f = fetcher(file, datasets);
    assert.ok(f.run && Object.keys(f.files).length, file);
    // Every file and checksum is in the program, so it needs nothing beside it.
    for (const d of datasets) assert.ok(Object.values(f.files).join("").includes(d.sha256), `${file} checks ${d.path}`);
  }
  assert.equal(fetcher("x.py", []), null);
  // A file in a folder of data/ has its folder made first, once.
  const deep = ["a", "b"].map((n, i) => ({ ...datasets[0], path: `data/run/${n}`, url: `https://x/${n}`, sha256: String(i).repeat(64) }));
  for (const file of ["x.bl", "x.py", "x.R", "x.mjs", "x.go", "x.cs", "x.dart", "x.c"]) {
    const program = Object.values(fetcher(file, deep).files).join("");
    assert.equal(program.match(/(mkdir|makedirs|dir\.create|mkdirSync|MkdirAll|CreateDirectory|Directory)\(\\?["']data\/run/g)?.length, 1, file);
  }
});

test("the JavaScript fetcher gets the files, takes members out of an archive, replaces a bad one and says what failed", async () => {
  const { createServer } = await import("node:http");
  const { spawn } = await import("node:child_process");
  const { fetcher } = await import("./fetchers.mjs");
  const sha = (x) => createHash("sha256").update(x).digest("hex");
  const archive = zip("p", { "b.txt": "member b\n", "c.txt": "member c\n" });
  const tarball = tarGz({ "q/d.txt": "member d\n" }), plainTar = gunzipSync(tarGz({ "e.txt": "member e\n" }));
  const files = { "/a.txt": Buffer.from("plain\n"), "/p.zip": archive, "/q.tar.gz": tarball, "/r.tar": plainTar };
  const server = createServer((request, answer) => {
    const body = files[request.url];
    answer.writeHead(body ? 200 : 404).end(body ?? "");
  });
  await new Promise((done) => server.listen(0, "127.0.0.1", done));
  const at = `http://127.0.0.1:${server.address().port}`;
  const whole = { sha256: sha(archive), bytes: archive.length };
  const datasets = [
    { path: "data/a.txt", url: `${at}/a.txt`, page: at, bytes: 6, sha256: sha("plain\n") },
    { path: "data/b.txt", url: `${at}/p.zip`, page: at, bytes: 9, sha256: sha("member b\n"), archive: { ...whole, member: "p/b.txt" } },
    { path: "data/c.txt", url: `${at}/p.zip`, page: at, bytes: 9, sha256: sha("member c\n"), archive: { ...whole, member: "p/c.txt" } },
    { path: "data/d.txt", url: `${at}/q.tar.gz`, page: at, bytes: 9, sha256: sha("member d\n"),
      archive: { sha256: sha(tarball), bytes: tarball.length, member: "q/d.txt", format: "tar.gz" } },
    { path: "data/e.txt", url: `${at}/r.tar`, page: at, bytes: 9, sha256: sha("member e\n"),
      archive: { sha256: sha(plainTar), bytes: plainTar.length, member: "e.txt", format: "tar" } },
    { path: "data/gone.txt", url: `${at}/gone.txt`, page: at, bytes: 1, sha256: "0".repeat(64) },
  ];
  const folder = mkdtempSync(join(tmpdir(), "get-data-"));
  writeFileSync(join(folder, "get_data.mjs"), fetcher("x.mjs", datasets).files["get_data.mjs"]);
  const run = () => new Promise((done) => {
    const child = spawn(process.execPath, ["get_data.mjs"], { cwd: folder });
    let out = "";
    child.stdout.on("data", (b) => { out += b; });
    child.on("close", (code) => done({ code, out }));
  });
  try {
    let got = await run();
    assert.equal(got.code, 1);
    for (const f of ["a", "b", "c", "d", "e"]) assert.match(got.out, new RegExp(`^ok  data/${f}.txt$`, "m"));
    assert.equal(readFileSync(join(folder, "data/d.txt"), "utf8"), "member d\n");
    assert.match(got.out, /FAILED  data\/gone.txt: HTTP 404\n  Get it by hand: download http:\/\/127.0.0.1:\d+\/gone.txt\n  and save it as data\/gone.txt/);
    assert.equal(readFileSync(join(folder, "data/b.txt"), "utf8"), "member b\n");
    writeFileSync(join(folder, "data/a.txt"), "changed\n");
    got = await run();
    assert.match(got.out, /^ok  data\/a.txt$/m);
    assert.match(got.out, /^ok  data\/b.txt \(already here\)$/m);
    assert.equal(readFileSync(join(folder, "data/a.txt"), "utf8"), "plain\n");
  } finally {
    server.close();
    rmSync(folder, { recursive: true });
  }
});

test("each language's download runs on its own, and the .NET project leaves the fetcher out", async () => {
  const { languageFiles, packDownloads } = await import("./downloads.mjs");
  const facts = { title: "T", summary: "S.", datasets: [{ path: "data/a.txt", url: "https://x/a.txt", page: "https://x/", bytes: 1, sha256: "a".repeat(64) }] };
  const p = { id: "dotnet", name: ".NET", file: "code/Lesson.cs", run: "dotnet run" };
  const files = languageFiles({ p, code: "//", project: { "lesson.csproj": "<Project>\n</Project>\n" }, how: { needs: "the .NET SDK" }, out: true, facts, version: "1.9.1", source: "src", attribution: "a" });
  assert.match(files["lesson.csproj"], /<Compile Remove="get_data\/\*\*" \/>/);
  assert.deepEqual(Object.keys(files).sort(), ["ATTRIBUTION.md", "Lesson.cs", "README.txt", "data/README.txt", "get_data/Program.cs", "get_data/get_data.csproj", "lesson.csproj", "out/README.txt"]);
  assert.match(files["README.txt"], /2\. Get the data[\s\S]*dotnet run --project get_data[\s\S]*3\. Run it: dotnet run/);
  assert.match(files["data/README.txt"], /download https:\/\/x\/a.txt\n    and save it as data\/a.txt/);
  const packs = packDownloads("t", [{ p, files }]);
  assert.deepEqual(Object.keys(packs.zips), ["t-dotnet.zip", "t.zip"]);
  assert.equal(packs.one[0].file, "t-dotnet.zip");
});

test("every lesson and tutorial becomes a notebook: a cell per step, its data as inputs, a link to its page", async () => {
  const { lessonNotebook, tutorialNotebook, lessonUrl } = await import("./bln.mjs");
  const cellsOf = (text) => [...text.matchAll(/^```bl \{id=([a-z0-9-]+)\}\n/gm)].map((m) => m[1]);
  for (const [course, name] of lessons()) {
    const folder = join(courses, course, name), facts = JSON.parse(readFileSync(join(folder, "lesson.json"), "utf8"));
    const text = lessonNotebook(folder, course, name), ids = cellsOf(text);
    const steps = readFileSync(join(folder, "lesson.md"), "utf8").match(/^## Step: /gm)?.length ?? 0;
    assert.ok(text.startsWith("---\nbln: 1\n"), `${course}/${name}`);
    assert.ok(text.includes(`\nlesson: ${lessonUrl(course, name)}\n`), `${course}/${name} links to its page`);
    assert.equal(new Set(ids).size, ids.length, `${course}/${name}: cell ids are unique`);
    assert.ok(ids.length >= steps, `${course}/${name}: ${ids.length} cells for ${steps} steps`);
    for (const d of facts.datasets ?? []) {
      assert.ok(text.includes(`    path: "${d.path}"`) && text.includes(`    sha256: ${d.sha256}`), `${course}/${name}: input ${d.path}`);
      if (d.archive) assert.ok(text.includes(`    member: "${d.archive.member}"`), `${course}/${name}: ${d.path} comes out of its archive`);
    }
    // The exercises' program is shown, not run: indented code is text in a notebook.
    const answers = text.split("<details>")[1]?.split("</details>")[0] ?? "";
    if (facts.exercises && /^## Exercises$/m.test(readFileSync(join(folder, "lesson.md"), "utf8"))) assert.ok(answers.includes(facts.exercises.answers[0]) && !/^```/m.test(answers), `${course}/${name}: the answers are shown and do not run`);
  }
  for (const t of tutorials()) {
    const text = tutorialNotebook(t.folder, t.name), ids = cellsOf(text);
    const steps = readFileSync(join(t.folder, "tutorial.md"), "utf8").match(/^## Step \d+:/gm)?.length ?? 0;
    assert.ok(text.includes(`\nlesson: https://learn.biolang.dev/tutorials/${t.name}/\n`), t.name);
    assert.ok(ids.filter((i) => i.startsWith("step-")).length === steps, `${t.name}: a cell for each of its ${steps} steps`);
    assert.ok(!/^\{(python|r|javascript|dotnet|go|dart|c)\} /m.test(text), `${t.name}: notes for other languages are left out`);
  }
});

test("each notebook's cells are its program, whole and in order, for BioLang and every reference", async () => {
  const { codeOf, referenceNotebooks } = await import("./bln.mjs");
  // Blank lines, the step comments the cells are cut at, and the line that makes out/ do not count.
  const lines = (text, markers) => text.replace(/\r\n/g, "\n").split("\n").map((l) => l.trimEnd())
    .filter((l) => l.trim() && !markers(l) && !/# where this notebook saves its files$/.test(l));
  const check = (label, made, markers) => {
    const program = readFileSync(join(made.folder, made.program.file), "utf8");
    assert.deepEqual(lines(made.cells.join("\n"), () => false), lines(program, markers), `${label} ${made.program.id}`);
  };
  for (const [course, name] of lessons()) {
    const folder = join(courses, course, name), facts = JSON.parse(readFileSync(join(folder, "lesson.json"), "utf8"));
    const titles = readFileSync(join(folder, "lesson.md"), "utf8").replace(/\r\n/g, "\n").split("\n").filter((l) => l.startsWith("## Step: ")).map((l) => l.slice(9));
    const marker = (l) => titles.includes(l.replace(/^\s*(#+|\/\/|\/\*)\s*/, "").replace(/\s*\*\/\s*$/, "").trim());
    for (const p of [facts.implementations[0], ...facts.references]) check(`${course}/${name}`, { folder, ...codeOf("lesson", folder, course, name, p.id) }, marker);
    for (const [file, text] of Object.entries(referenceNotebooks("lesson", folder, course, name))) {
      if (file.endsWith(".ipynb")) {
        const nb = JSON.parse(text);
        assert.equal(nb.nbformat, 4, file);
        assert.ok(nb.cells.some((c) => c.cell_type === "code"), `${course}/${name} ${file} has code`);
      } else assert.ok(/^---\ntitle: /.test(text) && /^```\{r [a-z0-9-]+\}$/m.test(text), `${course}/${name} ${file}`);
    }
  }
  for (const t of tutorials()) {
    for (const p of [t.facts.implementations[0], ...(t.facts.references ?? [])]) check(t.name, { folder: t.folder, ...codeOf("tutorial", t.folder, t.name, p.id) }, () => false);
    assert.ok(Object.keys(referenceNotebooks("tutorial", t.folder, t.name)).length >= 1, `${t.name} has a reference notebook`);
  }
});

test("an app lesson without its run is a draft, which the release check refuses; a failed sample is wrong", () => {
  // A copy beside the real one, with its own name, so the check finds its id in the folder's name.
  const a = apps().find((x) => x.name === "maui"), named = join(tmpdir(), `maui-${Date.now()}`);
  mkdirSync(named);
  for (const f of ["app.json", "app.md"]) writeFileSync(join(named, f), readFileSync(join(a.folder, f)));
  const facts = JSON.parse(readFileSync(join(named, "app.json"), "utf8"));
  facts.id = named.split(/[\\/]/).at(-1);
  facts.draft = "Waiting for its run, in this test.";
  writeFileSync(join(named, "app.json"), JSON.stringify(facts));
  try {
    const draft = reviewApp(named);
    assert.deepEqual(draft.wrong, []);
    assert.ok(draft.notes.some((n) => n.includes("results/ios.json")));
    assert.ok(reviewApp(named, { strict: true }).wrong.some((w) => w.startsWith("a draft")));
    mkdirSync(join(named, "results"));
    const sample = (status) => ({ area: "formats", name: "fasta", results: { [facts.id]: { status } } });
    const run = { app: facts.id, samples: [sample("mismatch")], device_check: { ok: true }, versions: { engine: facts.biolang } };
    writeFileSync(join(named, "results", "android.json"), JSON.stringify(run));
    assert.ok(reviewApp(named).wrong.some((w) => w.includes("not every sample passed") && w.includes("formats/fasta")));
    writeFileSync(join(named, "results", "android.json"), JSON.stringify({ ...run, samples: [sample("match-within-tolerance")] }));
    assert.deepEqual(reviewApp(named).wrong, []);
    const md = readFileSync(join(named, "app.md"), "utf8");
    writeFileSync(join(named, "app.md"), md.replace("## Reading a FASTA file", "## Reading FASTA"));
    assert.ok(reviewApp(named).wrong.some((w) => w.includes('"## Reading a FASTA file"')));
  } finally {
    rmSync(named, { recursive: true, force: true });
  }
});

test("a web app lesson wants one browser run whose checks all pass", () => {
  const a = apps().find((x) => x.name === "streamlit"), named = join(tmpdir(), `streamlit-${Date.now()}`);
  mkdirSync(named);
  for (const f of ["app.json", "app.md"]) writeFileSync(join(named, f), readFileSync(join(a.folder, f)));
  const facts = JSON.parse(readFileSync(join(named, "app.json"), "utf8"));
  facts.id = named.split(/[\\/]/).at(-1);
  facts.draft = "Waiting for its run, in this test.";
  writeFileSync(join(named, "app.json"), JSON.stringify(facts));
  try {
    const draft = reviewApp(named);
    assert.deepEqual(draft.wrong, []);
    assert.ok(draft.notes.some((n) => n.includes('results/web.json: bring in a "Web apps" run')));
    assert.ok(!draft.notes.some((n) => n.includes("android") || n.includes("ios")));
    mkdirSync(join(named, "results"));
    const run = { app: facts.id, checks: [{ name: "the counts", ok: true }, { name: "every tab draws", ok: false }], versions: { engine: facts.biolang } };
    writeFileSync(join(named, "results", "web.json"), JSON.stringify(run));
    assert.ok(reviewApp(named).wrong.some((w) => w.includes("not every check passed: every tab draws")));
    writeFileSync(join(named, "results", "web.json"), JSON.stringify({ ...run, checks: [{ name: "the counts", ok: true }] }));
    assert.deepEqual(reviewApp(named).wrong, []);
  } finally {
    rmSync(named, { recursive: true, force: true });
  }
});
