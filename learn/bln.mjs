// Every lesson and tutorial as a BioLang notebook (.bln): its text, and its BioLang program cut into one cell per
// step, the same cut the page shows. The notebook's front matter lists the data as inputs, with the address and
// checksum the lesson gives, so `bl notebook prepare` (or Get in the notebook page) fetches it, and links back to the
// page, which has the same program in the other languages, the references and the comparison.
//
// The notebook is made from the tested files when the site is built, never written by hand, and
// learn/check-bln.mjs runs it to show it prints and saves what the program does.
import { base, read } from "./lib.mjs";
import { codeSteps, tutorialText } from "./tutorials.mjs";

export const SITE = "https://learn.biolang.dev";
export const lessonUrl = (course, name) => `${SITE}/${course}/${name}/`;
export const tutorialUrl = (name) => `${SITE}/tutorials/${name}/`;

/** The lesson's program cut at its step comments: "" is what comes before the first step. */
export function steps(code, titles) {
  const parts = { "": [] };
  let now = "";
  for (const line of code.trimEnd().split("\n")) {
    const said = line.replace(/^\s*(#+|\/\/|\/\*)\s*/, "").replace(/\s*\*\/\s*$/, "").trim();
    if (titles.includes(said)) parts[now = said] = [];
    else parts[now].push(line);
  }
  for (const title of titles) if (!parts[title]) throw new Error(`no step "${title}"`);
  return Object.fromEntries(Object.entries(parts).map(([k, v]) => [k, v.join("\n").replace(/^\n+|\s+$/g, "")]));
}

/** A YAML double-quoted string, which the notebook's front matter reads as written. */
const quoted = (text) => `"${String(text).replace(/[\\"]/g, (c) => `\\${c}`).replace(/[\n\r\t]+/g, " ")}"`;

/** Input names: the data file's name without its endings, unique within the notebook. */
function inputNames(datasets) {
  const taken = new Set();
  return datasets.map((d) => {
    const stem = base(d.path).replace(/\.(gz|bz2|xz|zst|zip)$/i, "").replace(/\.[^.]+$/, "") || "data";
    let name = stem, n = 2;
    while (taken.has(name)) name = `${stem}-${n++}`;
    taken.add(name);
    return name;
  });
}

/** The front matter: what the notebook is, where its page is, and the data it reads. */
function frontMatter(facts, url) {
  const lines = ["---", "bln: 1", `title: ${quoted(facts.title)}`];
  if (facts.summary) lines.push(`abstract: ${quoted(facts.summary)}`);
  if (facts.biolang) lines.push(`biolang: ${quoted(`>=${facts.biolang}`)}`);
  lines.push(`lesson: ${url}`);
  const datasets = facts.datasets ?? [];
  if (datasets.length) {
    lines.push("inputs:");
    inputNames(datasets).forEach((name, i) => {
      const d = datasets[i];
      lines.push(`  - name: ${quoted(name)}`);
      if (d.title) lines.push(`    title: ${quoted(d.title)}`);
      lines.push(`    url: ${quoted(d.url)}`);
      if (d.archive) {
        lines.push(`    archive: ${d.archive.format === "tar.gz" ? "tar.gz" : "zip"}`, `    member: ${quoted(d.archive.member)}`);
        if (d.archive.sha256) lines.push(`    archive_sha256: ${d.archive.sha256}`);
        if (d.archive.bytes) lines.push(`    archive_bytes: ${d.archive.bytes}`);
      }
      if (d.sha256) lines.push(`    sha256: ${d.sha256}`);
      if (d.bytes) lines.push(`    bytes: ${d.bytes}`);
      lines.push(`    path: ${quoted(d.path)}`);
    });
  }
  lines.push("---");
  return lines.join("\n");
}

/** A cell id from a step's title: lowercase words joined by -, at most 64 characters, unique in the notebook. */
function cellIds() {
  const taken = new Set();
  return (title) => {
    const stem = title.toLowerCase().replace(/[^a-z0-9]+/g, "-").replace(/^-|-$/g, "").slice(0, 56).replace(/-$/, "") || "step";
    let id = stem, n = 2;
    while (taken.has(id)) id = `${stem}-${n++}`;
    taken.add(id);
    return id;
  };
}

/** The line a notebook starts with when its program saves into out/, which a download has and a notebook does not. */
const OUT = /["'`]out\//;
const MAKE_OUT = { biolang: 'mkdir("out")  # where this notebook saves its files', py: 'import os; os.makedirs("out", exist_ok=True)  # where this notebook saves its files', r: 'dir.create("out", showWarnings = FALSE)  # where this notebook saves its files' };
const makeOut = (language, all, first) => (MAKE_OUT[language] && OUT.test(all) ? `${MAKE_OUT[language]}\n${first ?? ""}` : first);

/** Code shown without running: indented, which a notebook keeps as text. */
const shownCode = (code) => code.trimEnd().split("\n").map((l) => (l ? `    ${l}` : "")).join("\n");

/** Where the data comes from, for the Data section. */
function dataList(datasets) {
  return datasets.map((d) => {
    const size = d.bytes ? `, ${d.bytes.toLocaleString("en-US")} bytes` : "";
    const from = d.archive ? `the file \`${d.archive.member}\` of [this archive](${d.url})` : `[${base(d.path)}](${d.url})`;
    return `- ${d.title ?? base(d.path)}: ${from}${size}${d.page ? `, from [its own page](${d.page})` : ""}. The code reads it as \`${d.path}\`.`;
  }).join("\n");
}

const PREPARE = "Preparing the notebook fetches it once and checks its checksum: Get in the notebook page, or `bl notebook prepare` with this file.";
const BY_HAND = "Save each file where the code reads it, in a folder `data` beside this notebook (the lesson's download has a program `get_data` that fetches and checks them).";

/** The language a program is written in, by its file: biolang, py or r. */
const languageOf = (file) => (file.endsWith(".bl") ? "biolang" : file.endsWith(".py") ? "py" : file.endsWith(".R") ? "r" : null);

/**
 * A lesson as blocks of text and code for one of its programs: BioLang's (the default) or a reference's. Text is
 * the lesson's own; each step's code is that program's, cut where the page cuts it; a step the program does not
 * have gets no code.
 */
function lessonBlocks(folder, course, name, programId) {
  const facts = JSON.parse(read(folder, "lesson.json"));
  const md = read(folder, "lesson.md");
  const [first, ...sections] = `\n${md}`.split(/\n## /);
  const titles = sections.map((s) => s.split("\n")[0]).filter((t) => t.startsWith("Step: ")).map((t) => t.slice(6));
  const p = programId ? [...facts.implementations, ...facts.references].find((x) => x.id === programId) : facts.implementations[0];
  const language = languageOf(p.file), own = p === facts.implementations[0];
  const program = read(folder, p.file), code = steps(program, titles);
  code[""] = makeOut(language, program, code[""]);
  const url = lessonUrl(course, name), id = cellIds();
  const blocks = [], text = (t) => t && blocks.push({ text: t }), run = (cellId, c) => c && blocks.push({ id: cellId, code: c });
  text(first.trim());
  text(own ? `This notebook is the BioLang program of the lesson, a cell for each step. [The lesson's page](${url}) has the same program in Python, R, JavaScript, .NET, Go, Dart and C, the original course's code, the figures, and how the results compare.`
    : `This notebook is the lesson's code in ${p.tool ?? p.name} (${p.name}), a cell for each step: what the original course does, as [the lesson's page](${url}) shows it beside BioLang. The text explains each step; the page also has BioLang's program and how the results compare.`);
  for (const section of sections) {
    const title = section.split("\n")[0].trim(), body = section.slice(section.indexOf("\n") + 1).trim();
    if (title === "Data") {
      text(`## Data\n\n${body}`);
      if (facts.datasets?.length) text(`${dataList(facts.datasets)}\n\n${own ? PREPARE : BY_HAND}`);
      run("read-the-data", code[""]);
    } else if (title.startsWith("Step: ")) {
      const t = title.slice(6);
      text(`## ${t.replace(/\.$/, "")}\n\n${body}`.trim());
      run(id(t), code[t]);
    } else if (title === "Exercises" && facts.exercises) {
      if (!own) continue;
      const e = facts.exercises;
      text(`## Exercises\n\n${body}`);
      run("your-answers", "# Your answers here.");
      text(`<details><summary>Answers</summary>\n\n${e.answers.map((a, i) => `${i + 1}. ${a}`).join("\n")}\n\nThe program that gives them, from \`${e.file}\`:\n\n${shownCode(read(folder, e.file))}\n\n</details>`);
    } else text(`## ${title}\n\n${body}`.trim());
  }
  const n = facts.names;
  if (n?.rows?.length) text(`## The same thing in other tools\n\n| What | ${n.columns.join(" | ")} |\n|${"---|".repeat(n.columns.length + 1)}\n${
    n.rows.map((r) => `| ${r.map((c) => (/[(=]/.test(c) ? `\`${c}\`` : c).replace(/\|/g, "\\|")).join(" | ")} |`).join("\n")}`);
  const s = facts.source;
  text(`## Source\n\nFollows [${s.title}](${s.url}) by the ${s.authors}, [${s.licence}](${s.licenceUrl})${s.doi ? `, [doi:${s.doi}](https://doi.org/${s.doi})` : ""}. ${s.changed ?? ""}`.trim());
  return { facts, url, blocks, program: p, language };
}

/** A tutorial as blocks for one of its programs; paragraphs for one language ({id} ...) only in that language's. */
function tutorialBlocks(folder, name, programId) {
  const facts = JSON.parse(read(folder, "tutorial.json"));
  const words = tutorialText(folder);
  const p = programId ? [...facts.implementations, ...(facts.references ?? [])].find((x) => x.id === programId) : facts.implementations[0];
  const language = languageOf(p.file), own = p === facts.implementations[0];
  const program = read(folder, p.file), code = codeSteps(program);
  code["0"] = makeOut(language, program, code["0"]);
  const url = tutorialUrl(name);
  const mine = (t) => t.trim().split(/\n{2,}/).map((b) => {
    const only = b.match(/^\{([a-z0-9-]+)\} ([^]*)$/);
    return only ? (only[1] === p.id ? only[2] : null) : b;
  }).filter((b) => b !== null).join("\n\n");
  const blocks = [], text = (t) => t && blocks.push({ text: t }), run = (cellId, c) => c && blocks.push({ id: cellId, code: c });
  text(`# ${words.title}`);
  text(mine(words.intro));
  text(own ? `This notebook is the BioLang program of the tutorial, a cell for each step. [The tutorial's page](${url}) has the same program in Python, R, JavaScript, .NET, Go, Dart and C, and in the usual tools.`
    : `This notebook is the tutorial in ${p.tool ?? p.name} (${p.name}), a cell for each step, as [the tutorial's page](${url}) shows it beside BioLang.`);
  if (facts.datasets?.length) text(`## The data\n\n${dataList(facts.datasets)}\n\n${own ? PREPARE : BY_HAND}`);
  run("start", code["0"]);
  for (const section of words.sections) {
    const step = section.title.match(/^Step (\d+): (.+)$/);
    const said = mine(section.text);
    if (step) {
      text(`## ${section.title}${said ? `\n\n${said}` : ""}`);
      run(`step-${step[1]}`, code[step[1]]);
    } else if (said && section.title !== "Installing") text(`## ${section.title}\n\n${said}`);
  }
  if (facts.source?.text) text(`## Source\n\n${facts.source.text}`);
  return { facts, url, blocks, program: p, language };
}

/** Blocks as a BioLang notebook. */
function asBln({ facts, url, blocks }) {
  const body = blocks.map((b) => (b.code ? `\`\`\`bl {id=${b.id}}\n${b.code.trimEnd()}\n\`\`\`` : b.text));
  return `${frontMatter(facts, url)}\n${body.join("\n\n")}\n`;
}

/** Blocks as a Jupyter notebook (nbformat 4), for a Python program. */
function asIpynb({ facts, url, blocks }) {
  const lines = (t) => t.split("\n").map((l, i, all) => (i < all.length - 1 ? `${l}\n` : l));
  const cells = blocks.map((b) => (b.code
    ? { cell_type: "code", execution_count: null, id: b.id, metadata: {}, outputs: [], source: lines(b.code.trimEnd()) }
    : { cell_type: "markdown", id: `text-${blocks.indexOf(b)}`, metadata: {}, source: lines(b.text) }));
  return `${JSON.stringify({
    cells,
    metadata: { kernelspec: { display_name: "Python 3", language: "python", name: "python3" }, language_info: { name: "python" }, biolang: { lesson: url, title: facts.title } },
    nbformat: 4, nbformat_minor: 5,
  }, null, 1)}\n`;
}

/** Blocks as R Markdown, for an R program: RStudio and Quarto run its chunks. */
function asRmd({ facts, url, blocks }) {
  const head = ["---", `title: ${quoted(facts.title)}`, ...(facts.summary ? [`abstract: ${quoted(facts.summary)}`] : []), `lesson: ${url}`, "output: html_document", "---"];
  const body = blocks.map((b) => (b.code ? `\`\`\`{r ${b.id}}\n${b.code.trimEnd()}\n\`\`\`` : b.text));
  return `${head.join("\n")}\n\n${body.join("\n\n")}\n`;
}

/** A lesson of a course as a BioLang notebook. */
export const lessonNotebook = (folder, course, name) => asBln(lessonBlocks(folder, course, name));
/** A tutorial as a BioLang notebook. */
export const tutorialNotebook = (folder, name) => asBln(tutorialBlocks(folder, name));

/**
 * The notebooks of a lesson's or tutorial's references, by file name: a Jupyter notebook for each Python program
 * (lesson-pydeseq2.ipynb) and R Markdown for each R one (lesson-bioconductor.Rmd), each with the same text.
 * `kind` is "lesson" or "tutorial".
 */
export function referenceNotebooks(kind, folder, ...where) {
  const facts = JSON.parse(read(folder, `${kind}.json`));
  const out = {};
  for (const r of facts.references ?? []) {
    const made = kind === "lesson" ? lessonBlocks(folder, ...where, r.id) : tutorialBlocks(folder, ...where, r.id);
    const stem = kind === "lesson" ? "lesson" : where[0];
    if (made.language === "py") out[`${stem}-${r.id}.ipynb`] = asIpynb(made);
    else if (made.language === "r") out[`${stem}-${r.id}.Rmd`] = asRmd(made);
  }
  return out;
}

/** The code cells of any of these notebooks, for tests: what runs, in order. */
export function codeOf(kind, folder, ...where) {
  const programId = where.length > (kind === "lesson" ? 2 : 1) ? where.pop() : undefined;
  const made = kind === "lesson" ? lessonBlocks(folder, ...where, programId) : tutorialBlocks(folder, ...where, programId);
  return { program: made.program, cells: made.blocks.filter((b) => b.code && b.id !== "your-answers").map((b) => b.code) };
}
