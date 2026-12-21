// Phone-app lessons: BioLang inside a Flutter, React Native or .NET MAUI app, on Android and iOS. The apps are
// biolang-samples' mobile/ apps; a lesson points to their code at one commit and shows each screen of the app's
// unattended run on both systems. Its folder, apps/<id>/:
//   app.json   what it is, the package, where the app is (repository, commit, folder), how it is built, its screens
//   app.md     the text: "# title", an introduction, then "## <screen title>" for each screen, in order
//   screens/<android|ios>-<screen>.png, results/<android|ios>.json
//              from a run of biolang-samples' "Mobile apps" workflow, brought in by learn/import-app-run.mjs
import { existsSync, readdirSync } from "node:fs";
import { join } from "node:path";
import { here, read } from "./lib.mjs";

export const appsFolder = join(here, "..", "apps");

/** The two systems each app runs on, as the run names them and as the page does. */
export const SYSTEMS = [
  ["android", "Android"],
  ["ios", "iPhone"],
];

/** A result that passes: the same text, or numbers within the comparison's rounding. */
const PASSING = new Set(["match", "match-within-tolerance"]);

/** The app lessons in their order. */
export function apps() {
  if (!existsSync(appsFolder)) return [];
  return readdirSync(appsFolder).filter((n) => existsSync(join(appsFolder, n, "app.json")))
    .map((name) => ({ name, folder: join(appsFolder, name), facts: JSON.parse(read(appsFolder, name, "app.json")) }))
    .sort((a, b) => a.facts.order - b.facts.order);
}

/** app.md: its title, the introduction, and each "## " section by its heading. */
export function appText(folder) {
  const text = read(folder, "app.md");
  const title = /^# (.+)$/m.exec(text)?.[1]?.trim() ?? "";
  const parts = text.split(/^## /m);
  const intro = parts[0].replace(/^# .+$/m, "").trim();
  const sections = parts.slice(1).map((p) => {
    const [heading, ...rest] = p.split("\n");
    return { heading: heading.trim(), text: rest.join("\n").trim() };
  });
  return { title, intro, sections };
}

/** The file of the app's code on GitHub, at the lesson's commit. */
export const codeLink = (facts, file) => `https://github.com/${facts.source.repo}/blob/${facts.source.commit}/${file}`;

/** A run's results for one system, or null. */
export function appRun(folder, system) {
  const file = join(folder, "results", `${system}.json`);
  return existsSync(file) ? JSON.parse(read(file)) : null;
}

/**
 * What is wrong with an app lesson. Its screenshots and results come from a run, so until there is one a draft
 * lists them as notes; strict (the published site) wants them, from a run of the BioLang the lesson is for.
 */
export function reviewApp(folder, { strict = false } = {}) {
  const wrong = [], notes = [];
  const must = (ok, why) => { if (!ok) wrong.push(why); };
  const facts = JSON.parse(read(folder, "app.json"));
  const later = (ok, why) => { if (!ok) (strict || !facts.draft ? wrong : notes).push(why); };
  must(facts.schema === 1, "app.json: schema is not 1");
  must(facts.id === folder.split(/[\\/]/).at(-1), `app.json: id "${facts.id}" is not the folder's name`);
  for (const key of ["title", "summary", "framework", "level", "category", "biolang"]) must(typeof facts[key] === "string" && facts[key], `app.json: no ${key}`);
  must(Number.isFinite(facts.minutes) && Number.isFinite(facts.order), "app.json: minutes and order are numbers");
  must(facts.package?.name && facts.package?.install && facts.package?.page, "app.json: the package needs a name, how it is installed and its page");
  must(/^[\w.-]+\/[\w.-]+$/.test(facts.source?.repo ?? "") && /^[0-9a-f]{40}$/.test(facts.source?.commit ?? "") && facts.source?.folder,
    "app.json: source needs the repository, a whole commit and the app's folder");
  for (const [system] of SYSTEMS) must(Array.isArray(facts.build?.[system]) && facts.build[system].length, `app.json: no build steps for ${system}`);
  must(typeof facts.needs === "string" && facts.needs, "app.json: say what building the app needs, in \"needs\"");
  must(Array.isArray(facts.screens) && facts.screens.length, "app.json: no screens");
  for (const s of facts.screens ?? []) {
    must(/^[a-z]+$/.test(s.name ?? "") && s.title && Array.isArray(s.code) && s.code.length, `app.json: screen ${s.name ?? "?"} needs a name, a title and its code`);
    for (const file of s.code ?? []) must(file.startsWith(`${facts.source?.folder}/`), `app.json: screen ${s.name}: ${file} is not in the app's folder`);
  }
  must(new Set((facts.screens ?? []).map((s) => s.name)).size === (facts.screens ?? []).length, "app.json: two screens share a name");
  if (facts.draft !== undefined) must(typeof facts.draft === "string" && facts.draft.trim(), "say why the lesson is a draft, in \"draft\"");
  if (strict) must(!facts.draft, `a draft: ${facts.draft}`);

  if (!existsSync(join(folder, "app.md"))) { wrong.push("no app.md"); return { wrong, notes, draft: facts.draft }; }
  const text = appText(folder);
  must(text.title === facts.title, `app.md's title is not "${facts.title}"`);
  must(text.intro, "app.md has no introduction");
  const headings = text.sections.map((s) => s.heading);
  for (const s of facts.screens ?? []) must(headings.includes(s.title), `app.md has no section "## ${s.title}" for the screen ${s.name}`);
  const order = (facts.screens ?? []).map((s) => headings.indexOf(s.title)).filter((i) => i >= 0);
  must(order.every((v, i) => i === 0 || v > order[i - 1]), "app.md's screen sections are not in the order of app.json's screens");

  for (const [system, name] of SYSTEMS) {
    const run = appRun(folder, system);
    later(run, `no results/${system}.json: bring in a "Mobile apps" run with learn/import-app-run.mjs`);
    if (run) {
      must(run.app === facts.id, `results/${system}.json is a run of ${run.app}, not ${facts.id}`);
      const bad = run.samples.filter((s) => !PASSING.has(s.results?.[facts.id]?.status)).map((s) => `${s.area}/${s.name}`);
      must(!bad.length && run.samples.length, `results/${system}.json: not every sample passed on ${name}: ${bad.join(", ") || "no samples"}`);
      must(run.device_check?.ok, `results/${system}.json: the device check failed on ${name}`);
      later(run.versions?.engine === facts.biolang, `results/${system}.json is a run with BioLang ${run.versions?.engine}, but the lesson is for ${facts.biolang}`);
    }
    for (const s of facts.screens ?? []) later(existsSync(join(folder, "screens", `${system}-${s.name}.png`)), `no screens/${system}-${s.name}.png`);
  }
  return { wrong, notes, draft: facts.draft };
}
