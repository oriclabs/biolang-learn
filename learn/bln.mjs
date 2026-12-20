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
const makeOut = (all, first) => (OUT.test(all) ? `mkdir("out")  # where this notebook saves its files\n${first ?? ""}` : first);

const cell = (id, code) => `\`\`\`bl {id=${id}}\n${code.trimEnd()}\n\`\`\``;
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

/** A lesson of a course as a notebook. */
export function lessonNotebook(folder, course, name) {
  const facts = JSON.parse(read(folder, "lesson.json"));
  const md = read(folder, "lesson.md");
  const [first, ...sections] = `\n${md}`.split(/\n## /);
  const titles = sections.map((s) => s.split("\n")[0]).filter((t) => t.startsWith("Step: ")).map((t) => t.slice(6));
  const own = facts.implementations[0];
  const program = read(folder, own.file), code = steps(program, titles);
  code[""] = makeOut(program, code[""]);
  const url = lessonUrl(course, name), id = cellIds();
  const body = [first.trim(), `This notebook is the BioLang program of the lesson, a cell for each step. [The lesson's page](${url}) has the same program in Python, R, JavaScript, .NET, Go, Dart and C, the original course's code, the figures, and how the results compare.`];
  for (const section of sections) {
    const title = section.split("\n")[0].trim(), text = section.slice(section.indexOf("\n") + 1).trim();
    if (title === "Data") {
      body.push(`## Data\n\n${text}`);
      if (facts.datasets?.length) body.push(`${dataList(facts.datasets)}\n\n${PREPARE}`);
      if (code[""]) body.push(cell("read-the-data", code[""]));
    } else if (title.startsWith("Step: ")) {
      const t = title.slice(6);
      body.push(`## ${t.replace(/\.$/, "")}\n\n${text}`.trim());
      if (code[t]) body.push(cell(id(t), code[t]));
    } else if (title === "Exercises" && facts.exercises) {
      const e = facts.exercises;
      body.push(`## Exercises\n\n${text}`, cell("your-answers", "# Your answers here."),
        `<details><summary>Answers</summary>\n\n${e.answers.map((a, i) => `${i + 1}. ${a}`).join("\n")}\n\nThe program that gives them, from \`${e.file}\`:\n\n${shownCode(read(folder, e.file))}\n\n</details>`);
    } else body.push(`## ${title}\n\n${text}`.trim());
  }
  const n = facts.names;
  if (n?.rows?.length) body.push(`## The same thing in other tools\n\n| What | ${n.columns.join(" | ")} |\n|${"---|".repeat(n.columns.length + 1)}\n${
    n.rows.map((r) => `| ${r.map((c) => (/[(=]/.test(c) ? `\`${c}\`` : c).replace(/\|/g, "\\|")).join(" | ")} |`).join("\n")}`);
  const s = facts.source;
  body.push(`## Source\n\nFollows [${s.title}](${s.url}) by the ${s.authors}, [${s.licence}](${s.licenceUrl})${s.doi ? `, [doi:${s.doi}](https://doi.org/${s.doi})` : ""}. ${s.changed ?? ""}`.trim());
  return `${frontMatter(facts, url)}\n${body.join("\n\n")}\n`;
}

/** A tutorial as a notebook: its text for BioLang (notes for other languages left out) and its BioLang program. */
export function tutorialNotebook(folder, name) {
  const facts = JSON.parse(read(folder, "tutorial.json"));
  const text = tutorialText(folder);
  const program = read(folder, facts.implementations[0].file), code = codeSteps(program);
  code["0"] = makeOut(program, code["0"]);
  const url = tutorialUrl(name);
  // Paragraphs for one language start with {id}: BioLang's keep their text, the others go.
  const forBioLang = (t) => t.trim().split(/\n{2,}/).map((b) => {
    const only = b.match(/^\{([a-z]+)\} ([^]*)$/);
    return only ? (only[1] === "biolang" ? only[2] : null) : b;
  }).filter((b) => b !== null).join("\n\n");
  const body = [`# ${text.title}`, forBioLang(text.intro), `This notebook is the BioLang program of the tutorial, a cell for each step. [The tutorial's page](${url}) has the same program in Python, R, JavaScript, .NET, Go, Dart and C, and in the usual tools.`];
  if (facts.datasets?.length) body.push(`## The data\n\n${dataList(facts.datasets)}\n\n${PREPARE}`);
  if (code["0"]) body.push(cell("start", code["0"]));
  for (const section of text.sections) {
    const step = section.title.match(/^Step (\d+): (.+)$/);
    const said = forBioLang(section.text);
    if (step) {
      body.push(`## ${section.title}${said ? `\n\n${said}` : ""}`);
      if (code[step[1]]) body.push(cell(`step-${step[1]}`, code[step[1]]));
    } else if (said && section.title !== "Installing" && section.title !== "Data") body.push(`## ${section.title}\n\n${said}`);
    else if (section.title === "Data" && said) body.push(`## Data\n\n${said}`);
  }
  if (facts.source?.text) body.push(`## Source\n\n${facts.source.text}`);
  return `${frontMatter(facts, url)}\n${body.join("\n\n")}\n`;
}
