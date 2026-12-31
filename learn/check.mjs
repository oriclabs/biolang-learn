// Checks every lesson without running it: node learn/check.mjs [--released]
// --released also refuses results that are missing, from a test build, or on another BioLang than the lesson is for:
// what the published site needs.
import { existsSync, readFileSync, readdirSync } from "node:fs";
import { join } from "node:path";
import { REASONS, base, bundle, categories, courses, exerciseInputs, inputs, judge, lessons, programs, proofInputs, read, setup } from "./lib.mjs";
import { codeSteps, compareText, tutorialBundle, tutorialInputs, tutorialPrograms, tutorialText, tutorials } from "./tutorials.mjs";
import { steps as cut } from "./bln.mjs";
import { apps, reviewApp } from "./apps.mjs";

export { reviewApp };
import { NOTEBOOK_LICENCES, codeCells, fileSha, licenceParts, notebookInputs, notebookLessons, parts } from "./notebooks.mjs";

const released = process.argv.includes("--released");
const LANGUAGES = ["biolang", "python", "r", "javascript", "dart", "dotnet", "go", "c"];
const LICENCES = ["CC BY 4.0", "CC BY-SA 4.0", "CC BY-SA 3.0", "CC0", "MIT", "Artistic-2.0", "Apache-2.0"];

/**
 * What is wrong with a lesson. A lesson marked `"draft": "<why>"` in lesson.json is never published; while it is
 * one, what its stored results show is given as notes, not problems, except by the release check.
 */
export function problems(folder, options) { return review(folder, options).wrong; }

export function review(folder, { strict = false } = {}) {
  const wrong = [], facts = JSON.parse(read(folder, "lesson.json"));
  let notes = [];
  const must = (good, text) => { if (!good) wrong.push(text); };
  const there = (file) => { must(existsSync(join(folder, file)), `${file} is missing`); return existsSync(join(folder, file)); };
  must(facts.schema === 3, "schema is not 3");
  for (const f of ["id", "type", "title", "summary", "level", "minutes", "biolang"]) must(facts[f], `${f} is missing`);
  must(categories.includes(facts.category), `the category "${facts.category}" is not in categories.json`);
  must(facts.tags?.length >= 1 && facts.tags.length <= 5, "give it one to five tags");
  for (const f of ["title", "authors", "url", "licence", "licenceUrl", "changed"]) must(facts.source?.[f], `source.${f} is missing`);
  must(LICENCES.includes(facts.source?.licence), `the licence "${facts.source?.licence}" is not one we may adapt`);
  there("ATTRIBUTION.md");
  // Data is never kept in the repository: readers and the runner download it from its source.
  must(!existsSync(join(folder, "data")) && !existsSync(join(folder, "..", "data")), "a data folder is in the repository: give each file's source instead");
  for (const d of facts.datasets) {
    must(!d.stored, `${d.path}: "stored" is gone: data comes from its url`);
    must(/^data\/([\w.-]+\/)?[^/]+$/.test(d.path ?? "") && !d.path.includes(".."), `${d.path}: a dataset goes in data/<name>, or data/<folder>/<name>`);
    must(/^[0-9a-f]{64}$/.test(d.sha256 ?? ""), `${d.path}: sha256 is missing`);
    for (const f of ["title", "url", "page", "bytes"]) must(d[f], `${d.path}: ${f} is missing`);
    if (d.archive) for (const f of ["member", "sha256", "bytes"]) must(d.archive[f], `${d.path}: archive.${f} is missing`);
    if (d.archive) must([undefined, "zip", "tar.gz", "tar"].includes(d.archive.format), `${d.path}: archive.format is zip, tar.gz or tar, not ${d.archive.format}`);
  }
  const ids = facts.implementations.map((p) => p.id);
  for (const id of LANGUAGES) must(ids.includes(id) || facts.missing?.[id], `no program for ${id}, and no reason in "missing"`);
  must(facts.implementations[0].id === "biolang", "the first program must be BioLang's");
  must(facts.references.length, "no reference program");
  for (const p of programs(facts)) {
    must(setup[p.id], `setup.json has nothing for ${p.id}`);
    if (!there(p.file)) continue;
    const code = read(folder, p.file);
    if (p.id !== "biolang" && ids.includes(p.id)) must(!/\b(bl_)?eval\w*\s*\(/i.test(code), `${p.file} runs BioLang code with eval: use the SDK's methods`);
    for (const title of read(folder, "lesson.md").matchAll(/^## Step: (.*)$/gm)) must(code.includes(title[1]), `${p.file} has no step "${title[1]}"`);
  }
  for (const p of facts.references) {
    must(p.made, `${p.id}: say who wrote it, in "made"`);
    for (const d of p.differences) {
      must(REASONS.includes(d.reason), `${p.id}: the reason ${d.reason} is not one of ${REASONS.join(", ")}`);
      must(typeof d.least === "number" && d.least >= 0 && d.least < 1, `${p.id}: a difference needs "least", the smallest share that may agree`);
    }
    must(!p.differences.length || facts.explained?.length, "differences without an explanation in \"explained\"");
  }
  for (const id of facts.show ?? []) must(facts.references.some((p) => p.id === id), `show names ${id}, which is no reference`);
  if (facts.sameFiles) {
    for (const id of facts.sameFiles.between) must(facts.references.some((p) => p.id === id), `sameFiles names ${id}, which is no reference`);
    for (const f of facts.sameFiles.files) must(read(folder, "lesson.md").includes(`## Step: ${f.step}\n`) || read(folder, "lesson.md").includes(`## Step: ${f.step}\r\n`), `${f.file}: "${f.step}" is not a step of lesson.md`);
  }
  if (there(facts.exercises.file)) must(facts.exercises.answers.length, "the exercises have no answers");
  if (facts.proof) there(facts.proof.file);
  // The page names each compared column, so each needs its words in "columns".
  for (const t of facts.tables ?? []) {
    for (const c of t.columns ?? []) must(facts.columns?.[c], `${t.file}: say what the column ${c} is, in "columns"`);
  }
  const steps = [...read(folder, "lesson.md").matchAll(/^## Step: (.*)$/gm)].map((m) => m[1]);
  for (const f of facts.figures ?? []) {
    must(/\.(png|svg)$/.test(f.file), `${f.file}: a figure is a PNG or an SVG`);
    must(f.what, `${f.file}: say what the figure shows, in "what"`);
    if (f.numbers) must((facts.tables ?? []).some((t) => t.file === f.numbers), `${f.file}: numbers names ${f.numbers}, which is not one of the lesson's tables`);
    for (const id of Object.keys(f.notes ?? {})) must(f.references?.[id], `${f.file}: a note for ${id}, which draws no such figure`);
    must(steps.includes(f.step), `${f.file}: "${f.step}" is not a step of lesson.md`);
    for (const id of Object.keys(f.references ?? {})) must(facts.references.some((p) => p.id === id), `${f.file}: no reference ${id}`);
  }
  try { bundle(folder, facts); } catch (error) { wrong.push(error.message); }
  // "pairs": the page sets each step's pieces, the parts between blank lines, beside the same pieces of the
  // other program, so every program cuts each step into as many pieces as BioLang does.
  if (facts.pairs) {
    const pieces = (text) => (text ? text.split(/\n[ \t]*\n/).length : 0);
    const each = (p) => { try { return cut(read(folder, p.file), steps); } catch { return {}; } };
    const own = each(facts.implementations[0]);
    for (const p of programs(facts).slice(1).filter((p) => existsSync(join(folder, p.file)))) {
      const theirs = each(p);
      for (const t of steps) {
        if (!theirs[t]) continue;
        must(pieces(theirs[t]) === pieces(own[t]), `${base(p.file)}, step "${t}": ${pieces(theirs[t])} pieces, BioLang ${pieces(own[t])}; a blank line ends a piece, and "pairs" sets them side by side`);
      }
    }
  }

  if (facts.draft !== undefined) {
    must(typeof facts.draft === "string" && facts.draft.trim(), "say why the lesson is a draft, in \"draft\"");
    must(!strict, `a draft is not published: ${facts.draft}`);
  }
  const before = wrong.length, unrun = [];
  const done = () => {
    if (facts.draft && !strict) notes = wrong.splice(before);
    wrong.push(...unrun);
    return { wrong, notes, draft: facts.draft };
  };

  // Results: never from another version of the program, never a failure, and never a problem the run found.
  const file = join(folder, "results.json");
  if (!existsSync(file)) { must(!strict, "no results.json: run learn/run.mjs"); return done(); }
  const results = JSON.parse(read(file));
  if (results.schema !== 2) { wrong.push("results.json was written by an older runner: run learn/run.mjs again"); return done(); }
  for (const w of results.problems ?? []) wrong.push(`the last run found: ${w}`);
  const own = results.runs.biolang;
  must(own?.state === "RAN", `BioLang's own run did not pass (${own?.state}${own?.why ? `: ${own.why}` : ""}): nothing is compared with it`);
  for (const p of programs(facts)) {
    const run = results.runs[p.id];
    if (!facts.references.includes(p)) must(run?.state !== "ERROR", `${p.id} failed: ${run?.why}`);
    if (run?.state === "RAN") must(run.inputs === inputs(folder, facts, p), `the result of ${p.id} is of an older ${base(p.file)} or older rules: run learn/run.mjs again`);
    if (strict) must(run?.state === "RAN" && !run.build, `${p.id}: no result with the published packages`);
    // The SDK programs of a draft may wait for the next SDK build; the references never wait, or the page has
    // nothing to show beside BioLang's tables and figures.
    if (facts.references.includes(p) && run?.state !== "RAN") unrun.push(run?.state === "ERROR" ? `${p.id} failed: ${run.why}`
      : `${p.id} has not run since BioLang's results changed (${run?.why ?? "no result"}): run learn/run.mjs with ${p.id}`);
    // BioLang and the SDKs: the engine each run reported must be the one the lesson is for, or a named local build.
    if (facts.implementations.includes(p) && run?.state === "RAN") {
      const on = `${p.id} ran on BioLang ${run.version}${run.build ? ` (${run.build})` : ""}`;
      if (strict) must(!run.build && run.version === facts.biolang, `${on}, but the lesson is for ${facts.biolang}`);
      else must(run.build || run.version === facts.biolang, `${on}, but the lesson is for ${facts.biolang}: name a local build with BIOLANG_BUILD`);
    }
    if (p.id === "biolang" || run?.state !== "RAN") continue;
    const rows = results.comparisons?.[p.id];
    if (!rows) { wrong.push(`${p.id}: its comparisons are missing`); continue; }
    // Judged again from what was found, with the lesson's rules as they are now.
    const found = rows.map(({ state, reason, ...f }) => f);
    if (facts.implementations.includes(p)) {
      for (const f of found) must(f.same === f.rows, `${p.id}: ${f.table} ${f.column}: ${f.same} of ${f.rows} the same as BioLang's`);
      must(own?.state !== "RAN" || run.output === own.output, `${p.id}: it prints something else than BioLang`);
    } else for (const e of judge(found, p.differences ?? []).errors) wrong.push(`${p.id}: ${e}`);
  }
  for (const f of facts.figures ?? []) {
    const made = results.figures?.[f.file] ?? {};
    must(made.biolang?.file && there(made.biolang.file), `${f.file}: BioLang's figure is not kept: run learn/run.mjs again`);
    for (const p of facts.implementations.slice(1)) if (results.runs[p.id]?.state === "RAN") must(made[p.id]?.state === "SAME", `${p.id}: ${f.file} is not BioLang's figure`);
    for (const id of Object.keys(f.references ?? {})) if (results.runs[id]?.state === "RAN") must(made[id]?.file && there(made[id].file), `${id}: its ${f.references[id]} is not kept`);
  }
  if (facts.sameFiles) {
    const [a, b] = facts.sameFiles.between;
    for (const f of facts.sameFiles.files) {
      const one = results.files?.[a]?.[f.file], other = results.files?.[b]?.[f.file];
      if (!one || !other) unrun.push(`${f.file}: not compared yet between ${a} and ${b}`);
      else must(one.sha256 === other.sha256, `${f.file}: ${a} and ${b} do not write the same`);
    }
  }
  must(results.exercises?.state === "MATCH", "the exercises were not checked");
  must(results.exercises?.inputs === exerciseInputs(folder, facts), "the exercises or their answers changed since they were checked: run learn/run.mjs again");
  if (facts.proof) {
    must(results.proof?.state === "PROVED", "the proof did not pass");
    must(results.proof?.inputs === proofInputs(folder, facts), "the proof or what it proves changed since it passed: run learn/run.mjs again");
  }
  return done();
}

/**
 * What is wrong with a tutorial: the same rules as for a lesson where they apply. Every program prints what BioLang
 * prints (the references within rounding), and every step the text has is a step of every program.
 */
export function reviewTutorial(folder, { strict = false } = {}) {
  const wrong = [], facts = JSON.parse(read(folder, "tutorial.json"));
  let notes = [];
  const must = (good, text) => { if (!good) wrong.push(text); };
  const there = (file) => { must(existsSync(join(folder, file)), `${file} is missing`); return existsSync(join(folder, file)); };
  must(facts.schema === 1, "schema is not 1");
  for (const f of ["id", "order", "title", "summary", "level", "minutes", "biolang", "from"]) must(facts[f], `${f} is missing`);
  must(categories.includes(facts.category), `the category "${facts.category}" is not in categories.json`);
  must(facts.tags?.length >= 1 && facts.tags.length <= 5, "give it one to five tags");
  must(facts.source?.text, "source.text is missing: say who wrote it and where the programs come from");
  there("ATTRIBUTION.md");
  must(!existsSync(join(folder, "data")), "a data folder is in the repository: give each file's source instead");
  for (const d of facts.datasets) {
    must(/^data\/([\w.-]+\/)?[^/]+$/.test(d.path ?? "") && !d.path.includes(".."), `${d.path}: a dataset goes in data/<name>, or data/<folder>/<name>`);
    must(/^[0-9a-f]{64}$/.test(d.sha256 ?? ""), `${d.path}: sha256 is missing`);
    for (const f of ["title", "url", "page", "bytes"]) must(d[f], `${d.path}: ${f} is missing`);
  }
  const ids = facts.implementations.map((p) => p.id);
  for (const id of LANGUAGES) must(ids.includes(id), `no program for ${id}`);
  must(ids[0] === "biolang", "the first program must be BioLang's");
  must(facts.references.length, "no reference program");
  for (const p of facts.implementations) must(setup[p.id], `setup.json has nothing for ${p.id}`);
  for (const p of facts.references) for (const f of ["tool", "package", "needs"]) must(p[f], `${p.id}: ${f} is missing`);
  if (!there("tutorial.md")) return { wrong, notes, draft: facts.draft };
  const text = tutorialText(folder);
  must(text.title === facts.title, `tutorial.md's title is not "${facts.title}"`);
  must(text.steps.length, "tutorial.md has no \"## Step N: title\"");
  text.steps.forEach((s, i) => must(Number(s.n) === i + 1, `step ${s.n} of tutorial.md is not number ${i + 1}`));
  const languages = new Set([...ids, ...facts.references.map((p) => p.id)]);
  for (const m of read(folder, "tutorial.md").matchAll(/^\{([a-z]+)\} /gm)) must(languages.has(m[1]), `tutorial.md has a note for "${m[1]}", which is no program of the tutorial`);
  for (const p of tutorialPrograms(facts)) {
    if (!there(p.file)) continue;
    const code = read(folder, p.file), steps = codeSteps(code);
    if (facts.implementations.includes(p) && p.id !== "biolang") must(!/\b(bl_)?eval\w*\s*\(/i.test(code), `${p.file} runs BioLang code with eval: use the SDK's methods`);
    for (const s of text.steps) must(steps[s.n] !== undefined, `${p.file} has no "Step ${s.n}:" comment`);
    for (const n of Object.keys(steps)) must(n === "0" || text.steps.some((s) => s.n === n), `${p.file} has a step ${n}, which tutorial.md does not`);
  }
  try { tutorialBundle(folder, facts); } catch (error) { wrong.push(error.message); }
  if (facts.draft !== undefined) {
    must(typeof facts.draft === "string" && facts.draft.trim(), "say why the tutorial is a draft, in \"draft\"");
    must(!strict, `a draft is not published: ${facts.draft}`);
  }
  const before = wrong.length, unrun = [];
  const done = () => {
    if (facts.draft && !strict) notes = wrong.splice(before);
    wrong.push(...unrun);
    return { wrong, notes, draft: facts.draft };
  };

  const file = join(folder, "results.json");
  if (!existsSync(file)) { must(!strict, "no results.json: run learn/run-tutorial.mjs"); return done(); }
  const results = JSON.parse(read(file));
  if (results.schema !== 1) { wrong.push("results.json is not a tutorial's: run learn/run-tutorial.mjs again"); return done(); }
  for (const w of results.problems ?? []) wrong.push(`the last run found: ${w}`);
  const own = results.runs.biolang;
  must(own?.state === "RAN", `BioLang's own run did not pass (${own?.state}${own?.why ? `: ${own.why}` : ""}): nothing is compared with it`);
  for (const s of text.steps) must(results.steps?.[s.n] !== undefined, `step ${s.n}: what BioLang prints in it is missing`);
  for (const p of tutorialPrograms(facts)) {
    const run = results.runs[p.id];
    if (!facts.references.includes(p)) must(run?.state !== "ERROR", `${p.id} failed: ${run?.why}`);
    if (run?.state === "RAN") must(run.inputs === tutorialInputs(folder, facts, p), `the result of ${p.id} is of an older ${base(p.file)} or older rules: run learn/run-tutorial.mjs again`);
    if (strict) must(run?.state === "RAN" && !run.build, `${p.id}: no result with the published packages`);
    // The SDK programs of a draft may wait for the next SDK build; the references never wait, or the page has
    // nothing to show beside BioLang's tables and figures.
    if (facts.references.includes(p) && run?.state !== "RAN") unrun.push(run?.state === "ERROR" ? `${p.id} failed: ${run.why}`
      : `${p.id} has not run since BioLang's results changed (${run?.why ?? "no result"}): run learn/run-tutorial.mjs with ${p.id}`);
    if (facts.implementations.includes(p) && run?.state === "RAN") {
      const on = `${p.id} ran on BioLang ${run.version}${run.build ? ` (${run.build})` : ""}`;
      if (strict) must(!run.build && run.version === facts.biolang, `${on}, but the tutorial is for ${facts.biolang}`);
      else must(run.build || run.version === facts.biolang, `${on}, but the tutorial is for ${facts.biolang}: name a local build with BIOLANG_BUILD`);
    }
    if (p.id === "biolang" || run?.state !== "RAN") continue;
    const c = results.comparisons?.[p.id];
    if (!c) { wrong.push(`${p.id}: its comparison is missing`); continue; }
    // Judged again from what it printed, when it printed something else.
    must(c.state === "SAME" || c.state === "CLOSE", `${p.id}: it prints something else than BioLang`);
    if (c.output !== undefined && own?.state === "RAN") must(compareText(results.output, c.output).state !== "DIFFERENT", `${p.id}: it prints something else than BioLang`);
  }
  for (const [name, made] of Object.entries(results.figures ?? {})) {
    if (made.biolang) must(made.biolang.file && there(made.biolang.file), `${name}: BioLang's figure is not kept: run learn/run-tutorial.mjs again`);
    for (const p of facts.implementations.slice(1)) if (results.runs[p.id]?.state === "RAN" && made.biolang) must(made[p.id]?.state === "SAME", `${p.id}: ${name} is not BioLang's figure`);
    for (const p of facts.references) if (made[p.id]) must(made[p.id].file && there(made[p.id].file), `${p.id}: its ${name} is not kept`);
  }
  return done();
}

/**
 * What is wrong with a notebook lesson. Its lesson/ is a copy of biolang-lessons and is never edited here; its
 * licence is the one the lesson and the registry give, shown on the page as given, and its data is only linked to.
 */
export function reviewNotebook(folder, { strict = false } = {}) {
  const wrong = [], must = (good, text) => { if (!good) wrong.push(text); };
  const facts = JSON.parse(read(folder, "notebook.json")), manifest = JSON.parse(read(folder, "lesson", "lesson.json"));
  must(facts.schema === 1, "schema is not 1");
  for (const f of ["name", "topic", "version", "licence"]) must(facts[f], `${f} is missing`);
  must(/^\d+\.\d+\.\d+$/.test(facts.version ?? ""), `the version "${facts.version}" is not the registry's x.y.z`);
  for (const f of ["source", "registry"]) must(/^[0-9a-f]{40}$/.test(facts[f]?.commit ?? ""), `${f}.commit is not a commit`);
  must(manifest.id === facts.name, `lesson.json is of ${manifest.id}, not ${facts.name}`);
  // The copy is the lesson as it is in biolang-lessons: a changed file would be an edit, or another licence.
  for (const [file, sum] of Object.entries(facts.files ?? {})) {
    if (!existsSync(join(folder, "lesson", file))) { wrong.push(`lesson/${file} is missing: run learn/import-notebooks.mjs`); continue; }
    must(fileSha(folder, "lesson", file) === sum, `lesson/${file} is not the file of biolang-lessons: it is never edited here`);
  }
  const attribution = manifest.attribution ?? "ATTRIBUTION.md";
  must(facts.files?.[attribution], `${attribution} is not copied: the attribution is kept with the lesson`);
  if (existsSync(join(folder, "lesson", attribution))) must(read(folder, "lesson", attribution).trim().length > 100, `${attribution} is empty`);
  for (const p of parts(manifest)) must(facts.files?.[p.entry], `${p.entry} is not copied`);
  // The lesson's licence (the registry's line) and its source's: each must be one we know, and is shown as given.
  for (const [what, line] of [["the lesson", facts.licence], ["its source", manifest.source?.licence]]) {
    const [main, ...rest] = licenceParts(line);
    must(main && NOTEBOOK_LICENCES[main], `the licence of ${what}, "${main}", is not one this site knows how to show`);
    // A clause such as "data GPL-3" is about the data, which is linked to and never copied here.
    for (const r of rest) if (/GPL/.test(r)) must(/\b(data|annotation)\b/i.test(r), `"${r}": only data may be under the GPL, and data is never copied here`);
  }
  must(manifest.source?.url && manifest.source?.copyright, "the source's url and copyright are missing from lesson.json");
  for (const d of manifest.datasets ?? []) {
    must(d.url && /^[0-9a-f]{64}$/.test(d.sha256 ?? ""), `${d.path}: url or sha256 is missing`);
    must(!existsSync(join(folder, d.path)) && !existsSync(join(folder, "lesson", d.path)), `${d.path} is in the repository: data is only linked to`);
  }
  const file = join(folder, "results.json");
  if (!existsSync(file)) { wrong.push("no results.json: run learn/run-notebook.mjs"); return { wrong, notes: [] }; }
  const results = JSON.parse(read(file));
  if (results.schema !== 1) { wrong.push("results.json is not a notebook's: run learn/run-notebook.mjs again"); return { wrong, notes: [] }; }
  // A lesson whose data its source does not give as the lesson names it cannot run, here or in Studio: it waits,
  // with why, until biolang-lessons is put right; it has no page on the published site.
  if (results.run?.state === "NOT_RUN") {
    const why = (results.problems ?? []).map((w) => `not run: ${w}`);
    return strict ? { wrong: [...wrong, ...why], notes: [] } : { wrong, notes: why, waiting: true };
  }
  for (const w of results.problems ?? []) wrong.push(`the last run found: ${w}`);
  if (strict) must(!results.run?.build && /^\d+\.\d+\.\d+$/.test(results.run?.version ?? ""), `it ran on ${results.run?.version}${results.run?.build ? ` (${results.run.build})` : ""}, not a published BioLang`);
  for (const p of parts(manifest)) {
    const r = results.parts?.[p.id];
    if (!r?.cells) { wrong.push(`${p.id}: no result${r?.why ? `: ${r.why}` : ""}`); continue; }
    must(r.inputs === notebookInputs(folder, manifest, p), `${p.id}: the result is of an older notebook or data: run learn/run-notebook.mjs again`);
    must(r.cells.length === codeCells(read(folder, "lesson", p.entry)).length, `${p.id}: the result does not have every cell`);
    for (const c of r.cells) {
      must(!c.error, `${p.id}: cell ${c.n} failed`);
      if (c.figure) must(existsSync(join(folder, c.figure)), `${p.id}: ${c.figure} is missing`);
    }
  }
  return { wrong, notes: [] };
}

/** Commands of BioToolX that no lesson uses, by the list beside its course. */
export function unusedCommands(folder = courses) {
  const list = join(folder, "biotoolx", "commands.json");
  if (!existsSync(list)) return [];
  const programs = ["biotoolx", "bedtools-tutorial"].flatMap((course) => readdirSync(join(folder, course))
    .map((name) => join(folder, course, name, "reference", "biotoolx.sh")).filter((file) => existsSync(file)))
    .flatMap((file) => readFileSync(file, "utf8").split(/\r?\n/).filter((line) => !/^\s*#/.test(line))).join("\n");
  return Object.entries(JSON.parse(readFileSync(list, "utf8")).commands).flatMap(([tool, names]) => names
    .map((name) => tool === "hts" ? name : `${tool} ${name}`)
    .filter((command) => !new RegExp(`\\bbiotoolx ${command}(?![\\w-])`).test(programs)));
}

if (process.argv[1] && import.meta.url.endsWith(base(process.argv[1].replaceAll("\\", "/")))) {
  let bad = 0;
  for (const [course, name] of lessons()) {
    const { wrong: found, notes, draft } = review(join(courses, course, name), { strict: released });
    bad += found.length;
    console.log(`${found.length ? "WRONG" : draft ? "draft" : "ok   "} ${course}/${name}${found.map((f) => `\n  - ${f}`).join("")}${notes.map((f) => `\n  - (draft) ${f}`).join("")}`);
  }
  for (const t of tutorials()) {
    const { wrong: found, notes, draft } = reviewTutorial(t.folder, { strict: released });
    bad += found.length;
    console.log(`${found.length ? "WRONG" : draft ? "draft" : "ok   "} tutorials/${t.name}${found.map((f) => `\n  - ${f}`).join("")}${notes.map((f) => `\n  - (draft) ${f}`).join("")}`);
  }
  for (const n of notebookLessons()) {
    const { wrong: found, notes, waiting } = reviewNotebook(n.folder, { strict: released });
    bad += found.length;
    console.log(`${found.length ? "WRONG" : waiting ? "wait " : "ok   "} notebooks/${n.name}${found.map((f) => `\n  - ${f}`).join("")}${notes.map((f) => `\n  - (waits) ${f}`).join("")}`);
  }
  for (const a of apps()) {
    const { wrong: found, notes, draft } = reviewApp(a.folder, { strict: released });
    bad += found.length;
    console.log(`${found.length ? "WRONG" : draft ? "draft" : "ok   "} apps/${a.name}${found.map((f) => `\n  - ${f}`).join("")}${notes.map((f) => `\n  - (draft) ${f}`).join("")}`);
  }
  const unused = unusedCommands();
  bad += unused.length;
  console.log(unused.length ? `WRONG commands of BioToolX that no lesson uses: ${unused.join(", ")}` : "ok    every command of BioToolX is used in a lesson");
  process.exit(bad ? 1 : 0);
}
