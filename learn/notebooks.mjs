// What the notebook importer, runner, check and builder share. A notebook lesson is one of the Studio lessons of
// oriclabs/biolang-lessons, shown here as a page with each cell's result. Its folder, notebooks/<name>/:
//   notebook.json   where it comes from (the lessons and registry commits), its version, licence and Studio link
//   lesson/         the lesson's own files, copied unchanged by learn/import-notebooks.mjs: never edited here
//   results.json, output/  written by learn/run-notebook.mjs, never by hand
// The lesson keeps its own licence. Several are NonCommercial (CC BY-NC, CC BY-NC-SA): the page shows the licence,
// what NonCommercial and ShareAlike ask, and the attribution, and nothing here gives the lesson another licence.
import { createHash } from "node:crypto";
import { existsSync, readdirSync, readFileSync, statSync } from "node:fs";
import { join } from "node:path";
import { here, read } from "./lib.mjs";

export const notebooksFolder = join(here, "..", "notebooks");
export const STUDIO = "https://studio.biolang.dev/?lesson=oriclabs/";

/**
 * Notebook lessons are published once BioLang Notebook opens at notebook.biolang.dev, and then open there:
 * studio.biolang.dev's lesson format is being retired. Until then the published site has no notebook pages, and
 * LEARN_NOTEBOOKS=1 builds them for a preview. The lessons are still imported, run and checked as before.
 */
export const NOTEBOOKS_PUBLISHED = process.env.LEARN_NOTEBOOKS === "1";

/** The notebook lessons, by topic and then name. */
export function notebookLessons(root = notebooksFolder) {
  if (!existsSync(root)) return [];
  return readdirSync(root).filter((n) => existsSync(join(root, n, "notebook.json"))).map((name) => {
    const folder = join(root, name);
    return { name, folder, facts: JSON.parse(read(folder, "notebook.json")), manifest: JSON.parse(read(folder, "lesson", "lesson.json")) };
  }).sort((a, b) => a.facts.topic.localeCompare(b.facts.topic) || a.name.localeCompare(b.name));
}

/** The notebooks of a lesson: one, or the parts it lists in order. */
export function parts(manifest) {
  if (manifest.lessons?.length) return manifest.lessons.map((l) => ({ id: l.id, title: l.title, summary: l.summary, entry: l.entry }));
  return [{ id: manifest.id, title: manifest.title, summary: manifest.summary, entry: manifest.entry ?? "lesson.bln" }];
}

/** A notebook cut into its Markdown and its BioLang cells. Other fenced blocks are Markdown. */
export function cells(text) {
  const out = [];
  let prose = [], code = null;
  const flush = () => { if (prose.join("\n").trim()) out.push({ kind: "markdown", text: prose.join("\n").trim() }); prose = []; };
  let fence = null;
  for (const line of text.replace(/\r\n/g, "\n").split("\n")) {
    if (code) {
      if (/^```\s*$/.test(line)) { out.push({ kind: "code", code: code.join("\n") }); code = null; } else code.push(line);
    } else if (fence) {
      prose.push(line);
      if (/^```\s*$/.test(line)) fence = null;
    } else if (/^```biolang\s*$/.test(line)) { flush(); code = []; } else {
      if (/^```/.test(line)) fence = line;
      prose.push(line);
    }
  }
  if (code) throw new Error("a BioLang cell is not closed");
  flush();
  return out;
}
export const codeCells = (text) => cells(text).filter((c) => c.kind === "code");

const sha = (bytes) => createHash("sha256").update(bytes).digest("hex");
export const fileSha = (folder, ...p) => sha(readFileSync(join(folder, ...p)));

/** Every file under a folder, with / between parts. */
export function filesUnder(folder, prefix = "") {
  if (!existsSync(folder)) return [];
  return readdirSync(folder).sort().flatMap((n) => statSync(join(folder, n)).isDirectory() ? filesUnder(join(folder, n), `${prefix}${n}/`) : [`${prefix}${n}`]);
}

/** What a run depends on: the notebook's text and its data. A change makes the stored result stale. */
export function notebookInputs(folder, manifest, part) {
  return sha(JSON.stringify([read(folder, "lesson", part.entry), (manifest.datasets ?? []).map((d) => [d.path, d.sha256])])).slice(0, 16);
}

export const studioLink = (facts) => `${STUDIO}${facts.name}@${facts.version}`;

/**
 * The licences a notebook lesson may have, and what they ask. A licence line is the lesson's licence, then, after
 * ";", what holds for its data or code ("data GPL-3"): the data is never copied here, only linked to.
 */
export const NOTEBOOK_LICENCES = {
  "CC BY 3.0": "https://creativecommons.org/licenses/by/3.0/",
  "CC BY 4.0": "https://creativecommons.org/licenses/by/4.0/",
  "CC BY-NC 4.0": "https://creativecommons.org/licenses/by-nc/4.0/",
  "CC BY-NC-SA": "https://creativecommons.org/licenses/by-nc-sa/4.0/",
  "CC BY-NC-SA 4.0": "https://creativecommons.org/licenses/by-nc-sa/4.0/",
  "CC0-1.0": "https://creativecommons.org/publicdomain/zero/1.0/",
  MIT: "https://opensource.org/license/mit",
  "Public domain / Unlicense": "https://unlicense.org/",
};
export const licenceParts = (line) => String(line ?? "").split(";").map((s) => s.trim()).filter(Boolean);
export const nonCommercial = (line) => /\bNC\b|-NC\b|NC-/.test(licenceParts(line)[0] ?? "");
export const shareAlike = (line) => /-SA\b/.test(licenceParts(line)[0] ?? "");
export const NC_TERMS = "NonCommercial: you may copy, share and adapt this lesson only for purposes that are not commercial, and only if you give credit as the attribution below says.";
export const SA_TERMS = "ShareAlike: what you make from it must be shared under the same licence.";
