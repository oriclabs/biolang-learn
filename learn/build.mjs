// Writes the Learn pages: node learn/build.mjs <output folder>
// Code and results come from the tested files, never from the page text.
import { existsSync, mkdirSync, readdirSync, writeFileSync, copyFileSync, cpSync } from "node:fs";
import { dirname, join } from "node:path";
import { problems, reviewApp, reviewNotebook, reviewTutorial } from "./check.mjs";
import { appRun, appText, apps, codeLink, systemsOf, tally } from "./apps.mjs";
import { notebookPages, topicName } from "./build-notebooks.mjs";
import { NOTEBOOKS_PUBLISHED } from "./notebooks.mjs";
import { base, categories, courses, here, inputs, listed as hasList, platforms, programs, projectFiles, read, setup } from "./lib.mjs";
import { languageFiles, packDownloads, programName } from "./downloads.mjs";
import { fetcher } from "./fetchers.mjs";
import { lessonNotebook, referenceNotebooks, steps, tutorialNotebook } from "./bln.mjs";
import { codeSteps, referenceSetup, tutorialInputs, tutorialProjectFiles, tutorialPrograms, tutorialText, tutorials, writesOut } from "./tutorials.mjs";

// --released: only the lessons that pass the release check (node learn/check.mjs --released) get a page; the others
// are listed as not yet checked, without a link. The published site is built this way.
const released = process.argv.includes("--released");
const out = process.argv.slice(2).find((a) => !a.startsWith("--")) ?? join(here, "out");
// The phone-app lessons: each with a page when it passes the release check (or always, but for the published site).
const appList = apps().map((a) => {
  const found = reviewApp(a.folder, { strict: true }).wrong;
  if (released && found.length) console.log(`not published: apps/${a.name}: ${found.length} problems, such as: ${found[0]}`);
  return { ...a, checked: !found.length, ready: !found.length || !released };
});
const html = (s) => String(s).replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;").replace(/"/g, "&quot;");
// The languages to choose from: JavaScript, which most readers know, then BioLang and the others.
const options = (list) => [...list].sort((a, b) => (b.id === "javascript") - (a.id === "javascript")).map((i) => `<option value="${i.id}">${html(i.name)}</option>`).join("");
// Code is set aside while the text around it becomes bold or italic, so that it keeps its asterisks.
const inline = (s) => {
  const code = [];
  return html(s).replace(/`([^`]+)`/g, (_, c) => `\u0001${code.push(c) - 1}\u0002`)
    .replace(/\*\*([^*]+)\*\*/g, "<strong>$1</strong>").replace(/(^|[^\w*])\*([^*\s][^*]*?)\*(?![\w*])/g, "$1<em>$2</em>")
    .replace(/\u0001(\d+)\u0002/g, (_, i) => `<code>${code[i]}</code>`);
};

/** The small part of Markdown the lessons use. A picture stands on a line of its own; `picture(file, words)` draws it. */
function markdown(text, picture = (file, words) => `<figure><img src="figures/${html(file)}" alt="${html(words)}" loading="lazy"><figcaption>${html(words)}</figcaption></figure>`) {
  return text.trim().split(/\n{2,}/).map((block) => {
    const lines = block.split("\n");
    if (lines[0].startsWith("|")) {
      const cells = (l) => l.trim().replace(/^\||\|$/g, "").split("|").map((c) => c.trim());
      return `<div class="scroll"><table><tr>${cells(lines[0]).map((c) => `<th>${inline(c)}</th>`).join("")}</tr>`
        + lines.slice(2).map((l) => `<tr>${cells(l).map((c) => `<td>${inline(c)}</td>`).join("")}</tr>`).join("") + "</table></div>";
    }
    const image = block.trim().match(/^!\[([^\]]*)\]\(figures\/([^)]+)\)$/);
    if (image) return picture(image[2], image[1]);
    const list = /^(- |\d+\. )/;
    if (list.test(lines[0])) {
      const items = [];
      for (const l of lines) list.test(l) ? items.push(l.replace(list, "")) : items.push(`${items.pop()} ${l.trim()}`);
      const tag = lines[0].startsWith("- ") ? "ul" : "ol";
      return `<${tag}>${items.map((i) => `<li>${inline(i)}</li>`).join("")}</${tag}>`;
    }
    return `<p>${inline(lines.join(" "))}</p>`;
  }).join("\n");
}

/** Cuts a program at its step comments: "" is the part before the first step. */
/** Comments and strings in their own colour. */
const coloured = (code, language) => {
  const comment = { c: "\\/\\*[^]*?\\*\\/|\\/\\/[^\\n]*" }[/^(javascript|dart|csharp|go|c)$/.test(language) ? "c" : ""] ?? "#[^\\n]*";
  const parts = new RegExp(`("""[^]*?"""|"(?:\\\\.|[^"\\\\\\n])*"|'(?:\\\\.|[^'\\\\\\n])*'|\`[^\`]*\`)|(${comment})`, "g");
  let done = 0, text = "";
  for (const m of code.matchAll(parts)) {
    text += html(code.slice(done, m.index)) + `<span class="${m[1] ? "s" : "c"}">${html(m[0])}</span>`;
    done = m.index + m[0].length;
  }
  return byLine(text + html(code.slice(done)));
};
/** Each line in its own element, so a long line that wraps keeps a hanging indent; a coloured span that runs over
 * several lines (a long string or comment) is closed at each line's end and opened again on the next. */
const byLine = (text) => {
  let open = null;
  return text.split("\n").map((line, i, all) => {
    const start = open ? `<span class="${open}">` : "";
    for (const m of line.matchAll(/<span class="(\w+)">|<\/span>/g)) open = m[1] ?? null;
    return `<span class="l">${start}${line}${open ? "</span>" : ""}${i < all.length - 1 ? "\n" : ""}</span>`;
  }).join("");
};
const slug = (t) => t.replace(/<[^>]+>/g, "").toLowerCase().replace(/[^a-z0-9]+/g, "-").replace(/^-|-$/g, "");

const page = (title, description, body) => `<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>${html(title)}</title><meta name="description" content="${html(description)}"><link rel="icon" href="ROOT/favicon.svg">
<script src="ROOT/design/theme.js"></script>
<link rel="stylesheet" href="ROOT/design/tokens.css"><link rel="stylesheet" href="ROOT/design/base.css"><link rel="stylesheet" href="ROOT/learn.css"></head>
<body><header class="top"><nav><a class="brand" href="ROOT/index.html"><img src="ROOT/favicon.svg" alt="" width="26" height="26">BioLang Learn</a>
<span class="sections"><a href="ROOT/tutorials/index.html">Tutorials</a>${NOTEBOOKS_PUBLISHED ? `<a href="ROOT/notebooks/index.html">Notebooks</a>` : ""}<a href="ROOT/courses/index.html">Courses</a>${appList.some((a) => a.ready) ? `<a href="ROOT/apps/index.html">Apps</a>` : ""}<a href="https://www.biolang.dev/docs/">Docs</a></span><a class="far" href="https://www.biolang.dev">biolang.dev</a><button id="theme" type="button" hidden>Dark</button></nav></header>
${body}
<script src="ROOT/learn.js"></script></body></html>
`;
const write = (path, text) => {
  const root = path.split("/").slice(1).map(() => "..").join("/") || ".";
  mkdirSync(dirname(join(out, path)), { recursive: true });
  writeFileSync(join(out, path), text.replaceAll('="ROOT/', `="${root}/`));
};

/**
 * The Files box at the top of a lesson or tutorial: whether it needs data
 * that is not in its download, the download, and one line per data download
 * (a file and where to save it, or an archive and the files to copy out of it).
 */
function filesBox(kind, packs, datasets, { out = false, internet = false, requires = "", notebook = null, others = [] } = {}) {
  const fetched = new Map(datasets.map((d) => [d.url, d.archive ? d.archive.bytes : d.bytes]));
  const total = [...fetched.values()].reduce((n, b) => n + b, 0);
  const needs = datasets.length
    ? `<p class="needs"><strong>This ${kind} needs data.</strong> ${datasets.length === 1 ? "One file" : `${datasets.length} files`}, ${size(total)} to download, not part of the ${kind}'s download. Its program <code>get_data</code> fetches ${datasets.length === 1 ? "it" : "them"} into the folder <code>data</code> and checks ${datasets.length === 1 ? "it" : "each"}; the links below are for getting ${datasets.length === 1 ? "it" : "them"} by hand.</p>`
    : `<p class="needs none"><strong>No data to download.</strong> ${internet ? "The programs ask public databases, so they need the internet." : `The ${kind}'s download has all it needs.`}</p>`;
  const data = [...Map.groupBy(datasets, (d) => d.url).values()].map((group) => group[0].archive
    ? `<li>Data: <a href="${group[0].url}">one archive</a>, ${size(group[0].archive.bytes)}. Unpack it, then copy ${group.length === 1 ? "this file" : `these ${group.length} files`} out of it:<ul>${
      group.map((d) => `<li><code>${html(d.archive.member)}</code> to <code>${html(d.path)}</code></li>`).join("")}</ul></li>`
    : `<li>Data: <a href="${group[0].url}">${html(group[0].title)}</a>, ${size(group[0].bytes)}. Save it as <code>${html(group[0].path)}</code>.</li>`).join("");
  // What must be installed and running before the programs can work, such as Docker: said before anything else.
  const before = requires ? `<p class="needs"><strong>This ${kind} needs ${html(requires)}.</strong> Without it the programs stop at their first step.</p>` : "";
  const one = packs.one.map((d) => `<a href="${d.file}" download>${html(programName(d.p))}</a> (${size(d.bytes)})`).join(", ");
  const holds = `the program, the project files its language needs${datasets.length ? ", <code>get_data</code> for the data" : ""}${out ? ", a folder <code>out</code> where it saves its files" : ""} and a README with the steps`;
  return `<section class="files" aria-labelledby="files"><h2 id="files">Files</h2>${before}${needs}<ul><li>Download this ${kind} for one language: ${one}. Each has ${holds}.</li><li>Or <a href="${packs.all.file}" download>every language</a> (${size(packs.all.bytes)}), a folder each.</li>${
    notebook ? `<li>Or the BioLang program as a notebook, <a href="${notebook}" download>${notebook}</a>, a cell for each step with this page's text. Open it with <code>bl notebook serve</code>; its Data panel, or <code>bl notebook prepare ${notebook}</code>, fetches the data.</li>` : ""}${
    others.length ? `<li>The original tools' code as notebooks, with the same text: ${others.map((f) => `<a href="${f}" download>${f}</a>`).join(", ")} (Jupyter for Python, R Markdown for R).</li>` : ""}${data}</ul>${
    datasets.length ? `<p>Where the data comes from, and how to check it, is under <a href="#data">Data</a>.${internet ? " The programs also ask public databases, so they need the internet." : ""}</p>` : ""}</section>`;
}

/** Where a lesson is in its course: the course, and the lessons before and after it. */
function place(course, title, names, at) {
  // Only a lesson with a page gets a link.
  const link = (n) => (n.ready ? `<a href="../${n.name}/index.html">${html(n.title)}</a>` : `${html(n.title)} (not yet checked)`);
  const next = (i) => names[i] && link(names[i]);
  return {
    // Above the title: the course and its lessons in order, this one marked.
    top: `<nav class="course" aria-label="The course this lesson is part of"><p>Lesson ${at + 1} of ${names.length} in the course <a href="../index.html">${html(title)}</a></p><ol>${names.map((n, i) => i === at
      ? `<li aria-current="page"><span>${html(n.title)}</span></li>` : `<li>${link(n)}</li>`).join("")}</ol></nav>`,
    end: `<nav class="pager" aria-label="Lessons of the course">${at > 0 ? `<p>Before: ${next(at - 1)}</p>` : ""}${at + 1 < names.length ? `<p>Next: ${next(at + 1)}</p>` : `<p>This is the last lesson of the course.</p>`}</nav>`,
  };
}

/** Under a lesson's title: the episodes it follows, the course they come from, who made it and its licence. */
function adaptedLine(course, facts) {
  const s = facts.source, up = facts.upstream ?? [], publisher = JSON.parse(read(courses, course, "course.json")).publisher;
  const shown = up.length > 3 ? up.slice(0, 2) : up;
  const episodes = shown.map((u) => `<a href="${u.url}">${html(u.title)}</a>`).join(", ") + (up.length > shown.length ? ` and ${up.length - shown.length} more` : "");
  return `<p class="meta">Adapted from ${episodes ? `${episodes} in ` : ""}<a href="${s.url}">${html(s.title)}</a>${publisher ? ` by ${html(publisher)}` : ""}, <a href="${s.licenceUrl}">${html(s.licence)}</a>. More under <a href="#source">Source</a>.</p>`;
}

function lesson(course, name, where, checked) {
  const folder = join(courses, course, name);
  const facts = JSON.parse(read(folder, "lesson.json"));
  const [, ...sections] = `\n${read(folder, "lesson.md")}`.split(/\n## /);
  const intro = read(folder, "lesson.md").split("\n## ")[0].replace(/^# .*\n/, "");
  const titles = sections.map((s) => s.split("\n")[0]).filter((t) => t.startsWith("Step: ")).map((t) => t.slice(6));
  const all = programs(facts);
  for (const i of all) { i.code = read(folder, i.file); i.steps = steps(i.code, titles); }
  const results = existsSync(join(folder, "results.json")) ? JSON.parse(read(folder, "results.json")) : { runs: {}, comparisons: {} };
  // A result of another version of the program is not shown as this one's.
  for (const i of all) if (results.runs[i.id]?.state === "RAN" && results.runs[i.id].inputs !== inputs(folder, facts, i)) results.runs[i.id] = { state: "NOT_RUN" };
  // "pairs": a step's pieces, the parts between blank lines, each a block the page sets beside the same piece of
  // the other program; the blank line between them stays in the text that is copied.
  const paired = (text, id) => (facts.pairs ? text.split(/\n[ \t]*\n/).map((piece) => `<span class="piece">${coloured(piece, id)}</span>`).join(`<span class="gap">\n\n</span>`) : coloured(text, id));
  const code = (title) => `<div class="code${title === null ? " whole" : facts.pairs ? " pairs" : ""}">${all.map((i) => `<section data-code="${i.id}"><h4>${html(i.tool ?? i.name)}${i.made ? ` <small>${html(i.made[0].toLowerCase() + i.made.slice(1))}</small>` : ""}</h4>${
    title === null ? `<p><a href="${base(i.file)}" download>Download ${html(base(i.file))}</a></p>` : ""}<pre><code>${
    title === null ? coloured(i.code, i.id) : i.steps[title] ? paired(i.steps[title], i.id) : "Not available in this tool"}</code></pre></section>`).join("")}</div>`;
  // The figures of a step, in the chosen language: BioLang's for an SDK that draws the same, a reference's own.
  const own = facts.implementations[0], made = results.figures ?? {};
  // How the numbers a reference drew from agree with BioLang's, by the run's comparisons.
  const agreement = (f, i) => {
    const rows = (results.comparisons?.[i.id] ?? []).filter((c) => c.table === f.numbers);
    if (!f.numbers || !rows.length) return "";
    const same = rows.reduce((n, c) => n + c.same, 0), all = rows.reduce((n, c) => n + c.rows, 0);
    return ` Its numbers, in ${html(f.numbers)}: ${same === all ? `all ${all.toLocaleString("en-US")}` : `${same.toLocaleString("en-US")} of ${all.toLocaleString("en-US")}`} the same as BioLang's${same === all ? "" : `; the rest are explained under <a href="#comparison">Comparison</a>`}.`;
  };
  const drawing = (f) => `<div class="code figures">${all.map((i) => {
    const got = made[f.file]?.[i.id], shown = got?.file ?? (got?.state === "SAME" ? made[f.file].biolang.file : null);
    const said = i === own ? `Drawn by BioLang, as ${html(f.file)}.`
      : got?.state === "SAME" ? `Drawn by the ${html(i.name)} package: byte for byte the same as BioLang's${got.as !== f.file ? `, saved as ${html(got.as)} and the same once drawn` : ""}.`
      : got?.state === "DIFFERENT" ? "Not the same as BioLang's: a bug."
      : got?.state === "SAVED" ? `Drawn by ${html(i.tool)}${f.notes?.[i.id] ? `. ${html(f.notes[i.id])}` : ""}.${agreement(f, i)}` : i.tool ? `${html(i.tool)} draws no such figure here.` : "Not run yet.";
    return `<section data-code="${i.id}"><h4>${html(i.tool ?? i.name)}</h4>${shown ? `<figure><img src="${shown}" alt="${html(f.what)}" loading="lazy"><figcaption>${html(f.what)}. ${said}</figcaption></figure>` : `<p>${said}</p>`}</section>`;
  }).join("")}</div>`;
  // A figure the text names is shown there; the others of a step follow its code.
  const named = new Set([...sections.join("\n").matchAll(/^!\[[^\]]*\]\(figures\/([^)]+)\)$/gm)].map((m) => m[1]));
  const figures = (title) => (facts.figures ?? []).filter((f) => f.step === title && !named.has(f.file)).map(drawing).join("");
  const words = (text) => markdown(text, (file) => {
    const f = (facts.figures ?? []).find((one) => one.file === file);
    if (!f) throw new Error(`${course}/${name}: lesson.md shows figures/${file}, which lesson.json does not list`);
    return drawing(f);
  });
  const source = `Based on "${facts.source.title}" by ${facts.source.authors}, ${facts.source.licence}.\n${facts.source.url}`;
  const packs = packDownloads(name, all.map((p) => ({ p, files: languageFiles({ p, code: p.code, project: projectFiles(p.id, facts.biolang), how: setup[p.id],
    out: writesOut([p]), facts, version: facts.biolang, source, attribution: read(folder, "ATTRIBUTION.md") }) })));
  const body = [];
  for (const section of sections) {
    const title = section.split("\n")[0], text = section.slice(title.length);
    if (title === "Data") {
      body.push(`<h2 id="setup">Setup</h2><p>Download this lesson for the language you work in, from <a href="#files">Files</a>, unpack it and open a terminal in its folder. Its program <code>get_data</code> fetches the data into the folder <code>data</code>; the links under <a href="#data">Data</a> are for getting it by hand.</p><p>Install only what the language you work in needs. The <code>bl</code> program is for BioLang code; the packages for the other languages carry BioLang themselves.</p>` + `<div class="code">${all.map((i) => {
        return setupBox(i, html(i.name), setup[i.id], facts.biolang, i.note, facts.datasets ?? [], name, "Run the lesson");
      }).join("")}</div>`);
      body.push(`<h2 id="data">Data</h2>${words(text)}${facts.datasets.map((d) => d.archive
        ? `<p>${html(d.title)}, ${size(d.bytes)}: the file <code>${html(d.archive.member)}</code> of <a href="${d.url}">this archive</a> (${size(d.archive.bytes)}), from <a href="${d.page}">its own page</a>. Unpack the archive once and copy the file to <code>${html(d.path)}</code>.</p>`
        : `<p><a href="${d.url}">${html(d.title)}</a>, ${size(d.bytes)}, from <a href="${d.page}">its own page</a>. Save it as <code>${html(d.path)}</code>.</p>`).join("")}`);
      body.push(`<h3>Read the data</h3>${code("")}`);
    } else if (title.startsWith("Step: ")) {
      const t = title.slice(6);
      body.push(`<h2>${html(t.replace(/\.$/, ""))}</h2>${words(text)}${code(t)}${figures(t)}`);
      if (t === titles.at(-1)) body.push(`<h2 id="result">What you should see</h2><pre><code>${html(results.runs.biolang?.output ?? "")}</code></pre>`);
    } else if (title === "Exercises") {
      const e = facts.exercises;
      body.push(`<h2>Exercises</h2>${markdown(text)}<details><summary>Answers</summary><ol>${e.answers.map((a) => `<li>${html(a)}</li>`).join("")}</ol><pre><code>${html(read(folder, e.file).trimEnd())}</code></pre></details>`);
    } else body.push(`<h2>${html(title)}</h2>${words(text)}`);
  }
  const n = facts.names;
  body.push(`<h2>The same thing in other tools</h2><div class="scroll"><table><tr><th>What</th>${n.columns.map((c) => `<th>${html(c)}</th>`).join("")}</tr>${
    n.rows.map(([a, ...r]) => `<tr><td>${html(a)}</td>${r.map((c) => `<td>${/[(=]/.test(c) ? `<code>${html(c)}</code>` : html(c)}</td>`).join("")}</tr>`).join("")}</table></div>`);
  body.push(`<h2 id="comparison">Comparison</h2>${comparison(facts, results)}${sameFiles(facts, results)}${facts.explained.length || !facts.sameFiles ? `<h3>Why they differ</h3><ul>${facts.explained.map((d) => `<li>${inline(d)}</li>`).join("")}</ul>` : ""}`);
  body.push(`<h2 id="script">The whole script</h2><p>Each one runs from the folder of its language's download, under <a href="#files">Files</a>, which has the project file it needs, and the data once <code>get_data</code> has run.</p>${code(null)}`);
  const s = facts.source;
  body.push(`<h2>Source</h2><p>Follows <a href="${s.url}">${html(s.title)}</a> by the ${html(s.authors)}, <a href="${s.licenceUrl}">${html(s.licence)}</a>${s.doi ? ", " : ""}${s.doi ? `<a href="https://doi.org/${s.doi}">doi:${s.doi}</a>` : ""}. ${html(s.changed)}</p>${facts.upstream ? `<p>The course's own pages, unchanged: ${facts.upstream.map((u) => `<a href="${u.url}">${html(u.title)}</a>`).join(", ")}.</p>` : ""}`);
  const choose = `<label class="choose">Show the code in <select id="language">${options(facts.implementations)}<optgroup label="Other tools">${
    facts.references.map((i) => `<option value="${i.id}"${facts.show?.[0] === i.id ? " data-first" : ""}>${both(i.name, i.tool)}</option>`).join("")}</optgroup></select></label>
<label class="choose">beside it <select id="beside"><option value="">nothing</option>${
    facts.references.map((i, n) => `<option value="${i.id}"${(facts.show ? facts.show[1] === i.id : n === 0) ? " data-first" : ""}>${both(i.tool, i.name)}</option>`).join("")}<optgroup label="BioLang in another language">${
    options(facts.implementations)}</optgroup></select></label><button type="button" id="only-biolang" class="plain">BioLang only</button>`;
  let contents = `<li><a href="#files">Files</a></li>`;
  const text = body.join("\n").replace(/<h2(?: id="([^"]+)")?>(.*?)<\/h2>/g, (_, id, title) => {
    id ??= slug(title);
    contents += `<li><a href="#${id}">${title}</a></li>`;
    return `<h2 id="${id}">${title}</h2>`;
  });
  write(`${course}/${name}/index.html`, page(`${facts.title} - BioLang Learn`, facts.summary,
    `<main class="lesson"><details class="toc" open><summary>On this page</summary><ul>${contents}</ul></details><article>${where.top}${checked ? "" : `<p class="draft"><strong>Draft.</strong> ${facts.draft ? `${html(facts.draft)} ` : ""}This lesson does not yet pass the release check: its results are not yet from the published BioLang ${html(facts.biolang)} and its packages, so they may change. Run <code>node learn/check.mjs --released</code> to see why.</p>`}<h1>${html(facts.title)}</h1><p class="meta"><a href="ROOT/index.html?category=${encodeURIComponent(facts.category)}">${html(facts.category)}</a>, ${html(facts.level.toLowerCase())}, about ${facts.minutes} minutes. You need to know: ${facts.needs.map((x) => x[0].toLowerCase() + x.slice(1)).map(html).join("; ")}.</p>${adaptedLine(course, facts)}
<p class="tags">Tags: ${facts.tags.map((t) => `<a href="ROOT/index.html?q=${encodeURIComponent(t)}">${html(t)}</a>`).join(", ")}</p>
${markdown(intro)}${filesBox("lesson", packs, facts.datasets ?? [], { out: writesOut(all), notebook: "lesson.bln", others: Object.keys(referenceNotebooks("lesson", folder, course, name)) })}<p class="choosing">Pick the language the code is shown in, and one to show beside it for comparison: the same program in another language, or the tool the original analysis used. Your choice is kept for every page of this site.</p><div class="bar">${choose}</div>${text}${where.end}</article></main>`));
  for (const [file, bytes] of Object.entries(packs.zips)) writeFileSync(join(out, course, name, file), bytes);
  if (existsSync(join(folder, "figures"))) cpSync(join(folder, "figures"), join(out, course, name, "figures"), { recursive: true });
  // Each whole script on its own, beside the page.
  for (const i of all) writeFileSync(join(out, course, name, base(i.file)), i.code);
  // The BioLang program as a notebook, with the page's text: made from the same files.
  writeFileSync(join(out, course, name, "lesson.bln"), lessonNotebook(folder, course, name));
  for (const [file, text] of Object.entries(referenceNotebooks("lesson", folder, course, name))) writeFileSync(join(out, course, name, file), text);
  return { ...facts, path: `${course}/${name}/index.html` };
}

/** In a language's Setup: its own download, and the command that gets the data. */
function fetching(p, datasets, name) {
  const get = fetcher(p.file, datasets);
  return [`<p><a href="${name}-${p.id}.zip" download>Download the ${html(programName(p))} version</a>.</p>`,
    get ? `<p>Get the data, from its folder:</p><pre><code>${get.build ? `${html(get.build)}\n` : ""}${html(get.run)}</code></pre>` : ""];
}

// How to set up one language: the same rows in every language, empty where it has nothing to say, so that two
// side by side line up row by row (learn.js levels each row with the same one of the other language).
const SETUP_ROWS = ["needs", "text", "install", "check", "download", "data", "run"];
function setupBox(p, title, s, version, note, datasets, name, run) {
  const v = (t) => html(t.replaceAll("{version}", version));
  const [download, data] = fetching(p, datasets, name);
  const rows = {
    needs: `<p>${html(s.needs)}.${note ? ` ${html(note)}` : ""}</p>`,
    text: s.text ? `<p>${s.text.replaceAll("{version}", version)}</p>` : "",
    install: s.install ? `<pre><code>${v(s.install)}</code></pre>` : "",
    check: s.check ? `<p>Check it: <code>${v(s.check)}</code></p>` : "",
    download, data,
    run: `<p>${run}: <code>${html(p.run)}</code></p>`,
  };
  return `<section data-code="${p.id}"><h4>${title}</h4>${SETUP_ROWS.map((r) => `<div class="row" data-row="${r}">${rows[r]}</div>`).join("")}</section>`;
}

const size = (bytes) => (bytes < 1024 ? `${bytes} bytes` : bytes < 1e6 ? `${Math.round(bytes / 1024)} KB` : `${(bytes / 1048576).toFixed(1)} MB`);
const SYSTEM = { win32: "Windows", darwin: "macOS", linux: "Linux" };
const STATE = { NOT_RUN: "Not run yet", ERROR: "Failed" };
const REASON = { SEARCH: "stops its search at another point", METHOD: "uses another method", DEFAULTS: "has other settings", VERSION: "is another version", RANDOM: "draws other random numbers", REFERENCE: "has an error", DATA: "has other data" };

/** A program and its tool, said once if one name holds the other. */
const both = (a, b) => (a.startsWith(b) ? html(a) : b.startsWith(a) ? html(b) : `${html(a)} (${html(b)})`);

/** Files that two programs must write alike, with the commands by which readers confirm it on their own computer. */
function sameFiles(facts, { files }) {
  if (!facts.sameFiles) return "";
  const [one, other] = facts.sameFiles.between.map((id) => facts.references.find((p) => p.id === id));
  const [a, b] = [one, other].map((p) => files?.[p.id]);
  const list = facts.sameFiles.files, n = list.filter((f) => a?.[f.file] && a[f.file].sha256 === b?.[f.file]?.sha256).length;
  const first = list[0].file, folders = [one, other].map((p) => p.id);
  const script = `mkdir ${folders.join(" ")}\n${[one, other].map((p) => `bash ${base(p.file)} && mv out ${p.id}/`).join("\n")}\ndiff -r ${folders.map((f) => `${f}/out`).join(" ")} && echo the same`;
  return `<h3>The same files, byte for byte</h3><p>${html(one.name)} and ${html(other.name)} write whole files here. ${a && b ? `<strong>${n} of ${list.length} are the same in every byte.</strong>` : "They have not been compared yet."}</p>
<div class="scroll"><table><tr><th>File</th><th>Step</th><th>Lines</th><th>Size</th><th>SHA-256, ${html(one.name)}</th><th>${html(other.name)}</th></tr>${list.map((f) => { const x = a?.[f.file], y = b?.[f.file]; return `<tr><td><code>${html(f.file)}</code></td><td>${html(f.step)}</td><td>${x ? x.lines.toLocaleString("en-US") : ""}</td><td>${x ? size(x.bytes) : ""}</td><td><code>${x ? `${x.sha256.slice(0, 16)}…` : ""}</code></td><td>${x && y ? (x.sha256 === y.sha256 ? "the same" : "different") : STATE.NOT_RUN}</td></tr>`; }).join("")}</table></div>
<h4>Check it yourself</h4><p>Run both scripts in the folder of the download and compare what they wrote:</p><pre><code>${html(script)}</code></pre>
<p>For one file, <code>sha256sum ${html(first)}</code> gives the checksum of the table; in PowerShell, <code>Get-FileHash ${html(first)}</code>.</p>`;
}

/** The results of every tool, how close they are gene by gene, and each SDK. Nothing here is typed by hand. */
function comparison(facts, { runs, comparisons, proof }) {
  const table = (head, rows) => `<div class="scroll"><table><tr>${head.map((h) => `<th>${h}</th>`).join("")}</tr>${rows.map((r) => `<tr>${r.map((c) => `<td>${c}</td>`).join("")}</tr>`).join("")}</table></div>`;
  const ran = (id) => runs[id]?.state === "RAN", number = (v) => (/^\d+$/.test(String(v)) ? Number(v).toLocaleString("en-US") : html(v));
  const value = (p, check) => {
    if (p.without?.includes(check.table)) return "Not available";
    if (!ran(p.id)) return STATE[runs[p.id]?.state] ?? STATE.NOT_RUN;
    // A reference that follows the original episode prints its numbers its own way, as R's [1] 64.5.
    const found = runs[p.id].output.match(new RegExp(check.pattern));
    return found ? number(found[1]) : "Printed in its own form";
  };
  const own = facts.implementations[0], sdks = facts.implementations.slice(1);
  const agree = (p) => ran(p.id) && comparisons[p.id]?.every((r) => r.state === "MATCH");
  const tools = [...facts.references, own], title = (p) => (p === own ? (sdks.length && sdks.every(agree) ? "BioLang and all SDKs" : "BioLang") : html(p.tool));
  const seconds = (p) => (p.untimed && ran(p.id) ? html(p.untimed) : ran(p.id) ? `${runs[p.id].seconds.toFixed(1)} s` : STATE[runs[p.id]?.state] ?? STATE.NOT_RUN);
  const shown = facts.checks.filter((c) => !c.hidden);
  const results = table(["Result", ...tools.map(title)], [...shown.map((c) => [html(c.what), ...tools.map((p) => value(p, c))]), ["Time, with starting", ...tools.map(seconds)]]);

  const refs = facts.references.filter((p) => ran(p.id));
  const share = (r) => (r.state === "MATCH" ? "All" : r.share > 0.9995 ? "More than 99.9%" : `${(100 * r.share).toFixed(r.share > 0.95 ? 1 : 0)}%`);
  const gap = (x) => (x < 1e-4 ? "below 0.01%" : `${(100 * x).toFixed(x < 1e-3 ? 2 : 1)}%`);
  // What a row of a table is: a gene unless the table says otherwise ("rows": "samples").
  const rowsOf = (t) => t.rows ?? "genes";
  const close = facts.tables.map((t) => `<h4>${html(t.what)}</h4>${table([`${rowsOf(t)[0].toUpperCase()}${rowsOf(t).slice(1)} with the same value as BioLang`, ...refs.map((p) => html(p.tool))],
    [...t.columns, ...(hasList(t) ? ["list"] : [])].map((c) => [html(facts.columns[c]), ...refs.map((p) => {
      const r = comparisons[p.id].find((x) => x.table === t.file && x.column === c);
      return r ? share(r) + (r.state !== "MATCH" && r.typical !== undefined && r.typical !== null ? `, typical gap ${gap(r.typical)}` : "") : "Not available";
    })]))}`).join("");
  const why = refs.map((p) => {
    const reasons = [...new Set(comparisons[p.id].filter((r) => r.reason).map((r) => r.reason))];
    const match = comparisons[p.id].filter((r) => r.state === "MATCH").length;
    return `<li>${html(p.tool)}: ${match} of ${comparisons[p.id].length} comparisons match in every row. ${reasons.length ? `The others are counted as different: it ${reasons.map((r) => REASON[r]).join(", and ")}.` : ""}</li>`;
  }).join("");
  const proved = proof?.state === "PROVED" ? `<p><strong>Checked:</strong> ${html(facts.proof.what)} ${facts.tables.map((t) => {
    const r = proof.rows.find((x) => x.table === t.file && x.column === "list");
    if (r) return `${html(t.what)}: ${number(r.shared)} of ${number(r.rows)} ${rowsOf(t)} the same.`;
    const all = proof.rows.filter((x) => x.table === t.file), same = all.reduce((n, x) => n + x.same, 0), of = all.reduce((n, x) => n + x.rows, 0);
    return `${html(t.what)}: ${same === of ? "all" : number(same) + " of"} ${number(of)} values the same.`;
  }).join(" ")}</p>` : "";

  const state = (p) => (agree(p) ? "Same as BioLang" : ran(p.id) ? "Different: a bug" : STATE[runs[p.id]?.state] ?? STATE.NOT_RUN);
  const each = table(["", "Result", "Version", "Time", "Run on"], [
    ...facts.implementations.map((p) => { const run = runs[p.id] ?? {}; return [html(p.name), p === own ? "" : state(p), html(run.build ?? run.version ?? ""), ran(p.id) ? seconds(p) : "", ran(p.id) ? `${html(run.system.replace(/^\w+/, (x) => SYSTEM[x] ?? x))}, ${run.date}` : ""]; }),
    ...facts.references.map((p) => { const run = runs[p.id] ?? {}; return [html(p.tool), "See above", html(run.version ?? ""), ran(p.id) ? seconds(p) : "", ran(p.id) ? `${html(run.system.replace(/^\w+/, (x) => SYSTEM[x] ?? x))}, ${run.date}` : ""]; }),
    ...platforms.map((p) => [html(p.name), facts.platforms?.[p.id] ?? STATE.NOT_RUN, "", "", ""])]);
  const left = sdks.filter((p) => !ran(p.id)).length;
  return `${results}${left ? `<p>${left} of ${sdks.length} SDKs are not run yet.</p>` : ""}
<details><summary>Value by value</summary><p>The same means three digits for a number, and 2% for a p-value.</p>${close}<ul>${why}</ul></details>
<details><summary>Every language, with versions</summary><p>Same as BioLang means every value of every gene to nine digits, and a p-value to eight. Further than that, programs built by different compilers can round in the last bit.</p>${each}</details>${proved}`;
}

/** One category from the list, and at most five tags: more would only be noise. */
function sorted(l) {
  if (!categories.includes(l.category)) throw new Error(`${l.title}: the category "${l.category}" is not in categories.json`);
  if (!l.tags?.length || l.tags.length > 5) throw new Error(`${l.title}: give it one to five tags`);
  return l;
}

/** What keeps a lesson from the published site: what the release check finds. Said once in the build's log. */
const why = (course, name) => {
  const found = problems(join(courses, course, name), { strict: true });
  if (released && found.length) console.log(`not published: ${course}/${name}: ${found.length} problems, such as: ${found[0]}`);
  return found;
};
const made = [];
for (const course of readdirSync(courses)) {
  if (!existsSync(join(courses, course, "course.json"))) continue;
  const c = { ...JSON.parse(read(courses, course, "course.json")), id: course, lessons: [] };
  const names = readdirSync(join(courses, course)).sort().filter((name) => existsSync(join(courses, course, name, "lesson.json")))
    .map((name) => ({ name, title: JSON.parse(read(courses, course, name, "lesson.json")).title, checked: !why(course, name).length }))
    .map((n) => ({ ...n, ready: n.checked || !released }));
  names.forEach(({ name, ready, checked }, at) => c.lessons.push(ready ? { ...lesson(course, name, place(course, c.title, names, at), checked), ready }
    : { ...JSON.parse(read(courses, course, name, "lesson.json")), ready, path: null }));
  made.push(c);
}
/** A tutorial's text: the same Markdown, where a paragraph "{python} ..." is said only to those who read Python. */
function tutorialMarkdown(text, names) {
  return text.trim().split(/\n{2,}/).map((block) => {
    const only = block.match(/^\{([a-z]+)\} ([^]*)$/);
    if (only) return `<p class="only" data-only="${only[1]}"><small>${html(names[only[1]] ?? only[1])}</small> ${linked(only[2])}</p>`;
    if (block.startsWith("### ")) return `<h3>${linked(block.slice(4))}</h3>`;
    if (/^- /.test(block)) return `<ul>${block.split(/\n(?=- )/).map((i) => `<li>${linked(i.slice(2))}</li>`).join("")}</ul>`;
    return `<p>${linked(block.replace(/\n/g, " "))}</p>`;
  }).join("\n");
}
/** Inline Markdown with links and *emphasis*. */
const linked = (s) => inline(s).replace(/\*([^*]+)\*/g, "<em>$1</em>").replace(/\[([^\]]*)\]\(([^)\s]+)\)/g, (_, t, u) => `<a href="${u}">${t}</a>`);

const SAID = { SAME: "Prints the same as BioLang", CLOSE: "Prints the same as BioLang, numbers within rounding", DIFFERENT: "Prints something else: a bug" };
function tutorialComparison(facts, results) {
  const ran = (id) => results.runs[id]?.state === "RAN";
  const said = (p) => {
    if (p.id === "biolang") return ran("biolang") ? "Gives the output shown on this page" : STATE[results.runs.biolang?.state] ?? STATE.NOT_RUN;
    if (!ran(p.id)) return STATE[results.runs[p.id]?.state] ?? STATE.NOT_RUN;
    const c = results.comparisons[p.id];
    return `${SAID[c.state]}${c.state === "CLOSE" ? ` (largest difference: ${html(c.where)})` : ""}`;
  };
  const rows = tutorialPrograms(facts).map((p) => {
    const run = results.runs[p.id] ?? {};
    return `<tr><td>${html(p.tool ? `${p.tool} (${p.name})` : p.name)}</td><td>${said(p)}</td><td>${html(run.build ?? run.version ?? "")}</td><td>${ran(p.id) ? `${run.seconds.toFixed(1)} s` : ""}</td><td>${ran(p.id) ? `${html(run.system.replace(/^\w+/, (x) => SYSTEM[x] ?? x))}, ${run.date}` : ""}</td></tr>`;
  }).join("");
  const sdks = facts.implementations.slice(1), same = sdks.filter((p) => ran(p.id) && results.comparisons[p.id]?.state !== "DIFFERENT").length;
  return `<p>Every program on this page was run as the download gives it, and what it printed was compared with what BioLang printed, line by line. Text must be the same; a number may differ only by the rounding of the less precise of the two, or by one part in a million. ${same === sdks.length ? `All ${sdks.length} packages print what BioLang prints.` : `${same} of ${sdks.length} packages print what BioLang prints.`}</p>
<div class="scroll"><table><tr><th>Program</th><th>Result</th><th>Version</th><th>Time</th><th>Run on</th></tr>${rows}</table></div>`;
}

/** The figures of a step: BioLang's for BioLang and for a package that draws the same, a reference tool's own. */
function tutorialFigures(facts, results, n, steps) {
  const all = tutorialPrograms(facts), names = Object.keys(results.figures ?? {}).filter((name) => steps[n]?.includes(`bl-${name}`));
  return names.map((name) => {
    const made = results.figures[name];
    return `<div class="code figures">${all.map((p) => {
      const got = made[p.id], file = got?.file ?? (got?.state === "SAME" ? made.biolang.file : null);
      const said = p.id === "biolang" ? `Drawn by BioLang, saved as out/bl-${name}.`
        : got?.state === "SAME" ? `Drawn by the ${html(p.name)} package: the same picture as BioLang's.`
        : got?.state === "DIFFERENT" ? "Not the same as BioLang's: a bug."
        : got?.state === "SAVED" ? `Drawn by ${html(p.tool)}, saved as out/${html(base(got.file))}.` : p.tool ? `${html(p.tool)} draws no such figure here.` : "Not run yet.";
      return `<section data-code="${p.id}"><h4>${html(p.tool ?? p.name)}</h4>${file ? `<figure><img src="${file}" alt="${html(name)}" loading="lazy"><figcaption>${said}</figcaption></figure>` : `<p>${said}</p>`}</section>`;
    }).join("")}</div>`;
  }).join("");
}

function tutorialPage(t, list, checked) {
  const { folder, name, facts } = t;
  const text = tutorialText(folder), all = tutorialPrograms(facts);
  for (const p of all) { p.code = read(folder, p.file); p.steps = codeSteps(p.code); }
  const results = existsSync(join(folder, "results.json")) ? JSON.parse(read(folder, "results.json")) : { runs: {}, comparisons: {}, steps: {}, figures: {} };
  for (const p of all) if (results.runs[p.id]?.state === "RAN" && results.runs[p.id].inputs !== tutorialInputs(folder, facts, p)) results.runs[p.id] = { state: "NOT_RUN" };
  const names = Object.fromEntries(all.map((p) => [p.id, p.tool ?? p.name]));
  const code = (n) => `<div class="code${n === null ? " whole" : ""}">${all.map((p) => `<section data-code="${p.id}"><h4>${html(p.tool ?? p.name)}</h4>${
    n === null ? `<p><a href="${base(p.file)}" download>Download ${html(base(p.file))}</a></p>` : ""}<pre><code>${
    n === null ? coloured(p.code, p.id) : p.steps[n] ? coloured(p.steps[n], p.id) : "Nothing here in this tool"}</code></pre></section>`).join("")}</div>`;
  const setupOf = (p) => (facts.implementations.includes(p) ? setup[p.id] : referenceSetup(p));
  const packs = packDownloads(name, all.map((p) => ({ p, files: languageFiles({ p, code: p.code, project: facts.implementations.includes(p) ? tutorialProjectFiles(p, facts.biolang) : {},
    how: setupOf(p), out: writesOut([p]), facts, version: facts.biolang, source: facts.source.text, attribution: read(folder, "ATTRIBUTION.md") }) })));
  const body = [];
  const install = (p) => {
    const s = facts.implementations.includes(p) ? setup[p.id] : referenceSetup(p);
    return setupBox(p, html(p.tool ? `${p.tool} (${p.name})` : p.name), s, facts.biolang, "", facts.datasets, name, "Run the program");
  };
  const section = (title) => text.sections.find((s) => s.title === title);
  body.push(`<h2 id="setup">Setup</h2><p>Download this tutorial for the language you work in, from <a href="#files">Files</a>: the program and the project files it needs. Unpack it and open a terminal in its folder${facts.datasets.length ? ". Its program <code>get_data</code> fetches the data into the folder <code>data</code>; the links under <a href=\"#data\">Data</a> are for getting it by hand" : ""}${writesOut(all) ? ". The program saves its files in its folder <code>out</code>" : ""}.${facts.internet ? " The program asks public databases, so it needs the internet, and their answers can change." : ""}</p><p>Install only what the language you work in needs. The <code>bl</code> program is for BioLang code; the packages for the other languages carry BioLang themselves.</p><div class="code">${all.map(install).join("")}</div>${section("Installing") ? tutorialMarkdown(section("Installing").text, names) : ""}`);
  if (facts.datasets.length) body.push(`<h2 id="data">Data</h2>${section("Data") ? tutorialMarkdown(section("Data").text, names) : ""}${facts.datasets.map((d) => `<p><a href="${d.url}">${html(d.title)}</a>, ${size(d.bytes)}, from <a href="${d.page}">its own page</a>. Save it as <code>${html(d.path)}</code>.</p>`).join("")}`);
  if (Object.values(all).some((p) => p.steps["0"])) body.push(`<h3>The start of the program</h3><p>The program begins with this. The steps follow it, in order.</p>${code("0")}`);
  for (const s of text.steps) {
    const at = section(`Step ${s.n}: ${s.title}`);
    body.push(`<h2 id="step-${s.n}">Step ${s.n}: ${html(s.title)}</h2>${tutorialMarkdown(at.text, names)}${code(s.n)}${tutorialFigures(facts, results, s.n, facts.implementations[0].steps)}${results.steps?.[s.n] ? `<p>It prints:</p><pre><code>${html(results.steps[s.n])}</code></pre>` : ""}`);
  }
  if (section("Want to know more?")) body.push(`<h2>Want to know more?</h2>${tutorialMarkdown(section("Want to know more?").text, names)}`);
  body.push(`<h2 id="comparison">Comparison</h2>${tutorialComparison(facts, results)}`);
  body.push(`<h2 id="script">The whole program</h2><p>Each one runs from the folder of its language's download, under <a href="#files">Files</a>, which has the project file it needs.</p>${code(null)}`);
  body.push(`<h2>Source</h2><p>${html(facts.source.text)}${facts.sample ? ` <a href="${facts.sample.url}">The programs on GitHub</a>.` : ""}</p>`);
  const choose = `<label class="choose">Show the code in <select id="language">${options(facts.implementations)}<optgroup label="Other tools">${
    facts.references.map((i) => `<option value="${i.id}">${html(i.tool)} (${html(i.name)})</option>`).join("")}</optgroup></select></label>
<label class="choose">beside it <select id="beside"><option value="">nothing</option>${
    facts.references.map((i, n) => `<option value="${i.id}"${n === 0 ? " data-first" : ""}>${html(i.tool)} (${html(i.name)})</option>`).join("")}<optgroup label="BioLang in another language">${
    options(facts.implementations)}</optgroup></select></label><button type="button" id="only-biolang" class="plain">BioLang only</button>`;
  let contents = `<li><a href="#files">Files</a></li>`;
  const joined = body.join("\n").replace(/<h2(?: id="([^"]+)")?>(.*?)<\/h2>/g, (_, id, title) => {
    id ??= slug(title);
    contents += `<li><a href="#${id}">${title}</a></li>`;
    return `<h2 id="${id}">${title}</h2>`;
  });
  const at = list.findIndex((x) => x.name === name), link = (x) => (x.ready ? `<a href="../${x.name}/index.html">${html(x.facts.title)}</a>` : `<a href="${x.facts.from}">${html(x.facts.title)}</a> (on biolang.dev)`);
  const pager = `<nav class="pager" aria-label="Tutorials">${at > 0 ? `<p>Before: ${link(list[at - 1])}</p>` : ""}${at + 1 < list.length ? `<p>Next: ${link(list[at + 1])}</p>` : "<p>This is the last tutorial.</p>"}</nav>`;
  write(`tutorials/${name}/index.html`, page(`${facts.title} - BioLang Learn`, facts.summary,
    `<main class="lesson"><details class="toc" open><summary>On this page</summary><ul>${contents}</ul></details><article><p class="up">Tutorial ${at + 1} of ${list.length}: <a href="../index.html">all tutorials</a></p>${checked ? "" : `<p class="draft"><strong>Draft.</strong> ${facts.draft ? `${html(facts.draft)} ` : ""}This tutorial does not yet pass the release check: its results are not yet from the published BioLang ${html(facts.biolang)} and its packages, so they may change. Run <code>node learn/check.mjs --released</code> to see why.</p>`}<h1>${html(facts.title)}</h1><p class="meta"><a href="ROOT/index.html?category=${encodeURIComponent(facts.category)}">${html(facts.category)}</a>, ${html(facts.level.toLowerCase())}, about ${facts.minutes} minutes. BioLang ${html(facts.biolang)}.</p>
<p class="tags">Tags: ${facts.tags.map((x) => `<a href="ROOT/index.html?q=${encodeURIComponent(x)}">${html(x)}</a>`).join(", ")}</p>
${tutorialMarkdown(text.intro, names)}${filesBox("tutorial", packs, facts.datasets, { out: writesOut(all), internet: facts.internet, requires: facts.requires, notebook: `${name}.bln`, others: Object.keys(referenceNotebooks("tutorial", folder, name)) })}<p class="choosing">Pick the language the code is shown in, and one to show beside it for comparison: the same program in another language, or the tool the original analysis used. Your choice is kept for every page of this site.</p><div class="bar">${choose}</div>${joined}${pager}</article></main>`));
  for (const [file, bytes] of Object.entries(packs.zips)) writeFileSync(join(out, "tutorials", name, file), bytes);
  if (existsSync(join(folder, "figures"))) cpSync(join(folder, "figures"), join(out, "tutorials", name, "figures"), { recursive: true });
  for (const p of all) writeFileSync(join(out, "tutorials", name, base(p.file)), p.code);
  writeFileSync(join(out, "tutorials", name, `${name}.bln`), tutorialNotebook(folder, name));
  for (const [file, text] of Object.entries(referenceNotebooks("tutorial", folder, name))) writeFileSync(join(out, "tutorials", name, file), text);
}

// The tutorials: each with a page when it passes the release check (or always, but for the published site).
const tutorialList = tutorials().map((t) => {
  const found = reviewTutorial(t.folder, { strict: true }).wrong;
  if (released && found.length) console.log(`not published: tutorials/${t.name}: ${found.length} problems, such as: ${found[0]}`);
  return { ...t, checked: !found.length, ready: !found.length || !released };
});
for (const t of tutorialList) if (t.ready) tutorialPage(t, tutorialList, t.checked);
// The BioLang the site is published with: the newest one a published tutorial is checked with. What waits for a
// newer one says which; anything else waiting is simply coming.
const newer = (a, b) => { const x = a.split(".").map(Number), y = b.split(".").map(Number); for (let i = 0; i < 3; i++) if ((x[i] ?? 0) !== (y[i] ?? 0)) return (x[i] ?? 0) > (y[i] ?? 0); return false; };
const publishedWith = tutorialList.filter((t) => t.ready && t.checked).map((t) => t.facts.biolang).reduce((m, v) => (newer(v, m) ? v : m), "0.0.0");
const coming = (version) => (newer(version, publishedWith) ? `Coming with BioLang ${version.replace(/\.0$/, "")}` : "Coming soon");
const tutorialRow = (t, prefix = "") => `<li data-category="${html(t.facts.category)}" data-words="${html([t.facts.title, t.facts.summary, t.facts.category, t.facts.level, ...(t.tags ?? [])].join(" ").toLowerCase())}"><a href="${t.ready ? `${prefix}${t.name}/index.html` : t.facts.from}"><b>${html(t.facts.title)}</b><span class="facts"><span>${html(t.facts.category)}</span><span>${html(t.facts.level)}</span><span>${t.facts.minutes} min</span></span><i>${html(t.facts.summary)}${t.ready ? "" : " On biolang.dev while it is checked here."}</i></a></li>`;
const tutorialTags = Object.fromEntries(JSON.parse(read(here, "listed.json")).filter((l) => l.tutorial).map((l) => [l.tutorial, l.tags ?? []]));
for (const t of tutorialList) t.tags = tutorialTags[t.name] ?? [];
const filterButtons = (items, label) => {
  const counts = categories.map((c) => [c, items.filter((i) => i.split("|").includes(c)).length]).filter(([, n]) => n);
  return `<p class="filter" id="categories" role="group" aria-label="${label}"><button type="button" data-filter="" aria-pressed="true">All</button>${counts.map(([c, n]) => `<button type="button" data-filter="${html(c)}" aria-pressed="false">${html(c)} (${n})</button>`).join("")}</p>`;
};
{
  const out = tutorialList.filter((t) => t.ready || !t.facts.draft), later = tutorialList.filter((t) => !t.ready && t.facts.draft);
  write("tutorials/index.html", page("Tutorials - BioLang Learn", "Short tutorials, each one program in BioLang, Python, R and five more languages, beside the usual tools.", `<main><p class="up"><a href="../index.html">Learn home</a></p><h1>Tutorials</h1>
<p class="lead">Each tutorial is one short program, step by step, in BioLang and in each of its packages, beside the same steps in the tools most people use. All of them print the same.</p>
<p>They are in a suggested order, from a first sequence to whole studies; each one also stands alone. ${out.length} tutorials, about ${Math.round(out.reduce((n, t) => n + t.facts.minutes, 0) / 60)} hours in all.</p>
<p class="search"><label for="search">Search tutorials</label><input id="search" type="search" placeholder="Topic, function or tool, such as volcano plot"></p>
${filterButtons(out.map((t) => t.facts.category), "Topic")}
<section><ol class="list steps tutorials">${out.map((t) => tutorialRow(t)).join("")}</ol></section>
<p id="none" hidden>No tutorial matches. Try another word, or search the <a href="https://www.biolang.dev/docs/">documentation</a>.</p>
${later.length ? `<section class="later"><h2>Coming soon</h2><ul class="list">${later.map((t) => `<li class="waiting"><b>${html(t.facts.title)}</b><span>${coming(t.facts.biolang)}</span><i>${html(t.facts.summary)}</i></li>`).join("")}</ul></section>` : ""}</main>`));
}

/** About how long a course takes, from its lessons' minutes. */
const duration = (minutes) => (minutes < 90 ? `${minutes} min` : `about ${Math.round(minutes / 30) / 2} hours`.replace(".5 hours", "½ hours"));
const levels = (ls) => [...new Set(ls.map((l) => l.level))].join(" to ");
// Each course has its own page: its lessons in order, and where it comes from.
for (const c of made) {
  const minutes = c.lessons.reduce((n, l) => n + l.minutes, 0), s = c.lessons[0]?.source;
  write(`${c.id}/index.html`, page(`${c.title} - BioLang Learn`, c.summary, `<main><p class="up"><a href="../index.html">All courses and lessons</a></p><h1>${html(c.title)}</h1>
<p class="lead">${html(c.summary)}</p><p class="meta">${c.lessons.length} lessons, ${duration(minutes)}, ${html(levels(c.lessons).toLowerCase())}.</p>
${s ? `<p>Adapted from <a href="${s.url}">${html(s.title)}</a> by ${html(s.authors)}, <a href="${s.licenceUrl}">${html(s.licence)}</a>. Each lesson follows one part of it, with the same steps and data, and links to the original; the text and all the code here are ours.</p>` : ""}
<ol class="list steps">${c.lessons.map((l) => l.ready ? `<li><a href="${l.path.slice(c.id.length + 1)}"><b>${html(l.title)}</b><span>${l.minutes} min</span><i>${html(l.summary)}</i></a></li>`
  : `<li class="waiting"><b>${html(l.title)}</b><span>${l.minutes} min</span><i>${html(l.summary)} ${coming(l.biolang)}.</i></li>`).join("")}</ol>
${c.lessons[0]?.ready ? `<p><a href="${c.lessons[0].path.slice(c.id.length + 1)}">Start with lesson 1: ${html(c.lessons[0].title)}</a></p>` : ""}
${c.after ? `<section class="after"><h2>${html(c.after.title)}</h2>
${tutorialMarkdown(c.after.text, {})}</section>` : ""}</main>`));
  c.minutes = minutes;
}
const ready = (c) => c.lessons.filter((l) => l.ready);
const lessonCount = (c) => (ready(c).length === c.lessons.length ? `${c.lessons.length} lessons` : `${ready(c).length} of ${c.lessons.length} lessons ready`);
const words = (l) => [l.title, l.summary, l.category, ...l.tags, ...(l.references ?? []).map((o) => o.tool), ...(l.names?.rows ?? []).flat(), ...(l.words ?? [])].join(" ").toLowerCase();
const row = (l, kind) => `<li data-category="${html(sorted(l).category)}" data-words="${html(words(l))}"><a href="${l.path}"><b>${html(l.title)}</b><span>${html(l.category)}</span><span>${kind}</span><span>${html(l.level)}</span><span>${l.time ?? `${l.minutes} min`}</span><i>${html(l.summary)}</i></a></li>`;
// Other entries of listed.json (books, practice): tutorials are listed from their own facts, so that each has one
// name everywhere.
const listed = JSON.parse(read(here, "listed.json")).filter((l) => !l.tutorial);
const notebookList = NOTEBOOKS_PUBLISHED ? notebookPages({ write, page, out, released, review: reviewNotebook }) : [];
// Until then, the address of the notebook lessons says where they are going.
if (!NOTEBOOKS_PUBLISHED) write("notebooks/index.html", page("Notebook lessons - BioLang Learn", "Notebook lessons open with BioLang Notebook.", `<main><p class="up"><a href="../index.html">Learn home</a></p><h1>Notebook lessons</h1>
<p>Chapters of open textbooks and courses as BioLang notebooks will be here when BioLang Notebook opens at notebook.biolang.dev, and each one will open there.</p>
<p>Until then, the <a href="../tutorials/index.html">tutorials</a> and <a href="../courses/index.html">courses</a> run in BioLang, Python, R and five more languages.</p></main>`));
// An app lesson: BioLang in a phone app, each screen of its unattended run on Android and iOS beside the code
// behind it, then how to build it and the run's results.
function appPage(a, list) {
  const { folder, name, facts } = a, text = appText(folder);
  const systems = systemsOf(facts), web = facts.kind === "web";
  const runs = Object.fromEntries(systems.map(([s]) => [s, appRun(folder, s)]));
  const section = (title) => text.sections.find((s) => s.heading === title);
  const shot = (system, label, screen) => existsSync(join(folder, "screens", `${system}-${screen.name}.png`))
    ? `<figure><img src="screens/${system}-${screen.name}.png" alt="${html(`${screen.title}, on ${label}`)}" loading="lazy"><figcaption>${runs[system] ? `${html(runs[system].system)}, ${html(runs[system].device)}` : label}</figcaption></figure>`
    : `<figure class="none"><p>No picture yet: it comes from the next run of the app ${web ? "in a browser" : `on ${label}`}.</p></figure>`;
  const code = (files) => `<p class="code-links">The code: ${files.map((f) => `<a href="${codeLink(facts, f)}">${html(f.slice(facts.source.folder.length + 1))}</a>`).join(", ")}.</p>`;
  const body = [];
  for (const screen of facts.screens) body.push(`<h2 id="${screen.name}">${html(screen.title)}</h2>${markdown(section(screen.title)?.text ?? "")}${code(screen.code)}<div class="${web ? "browser" : "phones"}">${systems.map(([s, label]) => shot(s, label, screen)).join("")}</div>`);
  const build = section("Build and run it");
  body.push(`<h2 id="build">Build and run it</h2>${build ? markdown(build.text) : ""}<p>${html(facts.needs)}</p>${systems.map(([s, label]) => `${web ? "" : `<h3>${label}</h3>`}<pre><code>${html(facts.build[s].join("\n"))}</code></pre>`).join("")}`);
  const row = ([s, label]) => {
    const r = runs[s];
    if (!r) return `<tr><td>${label}</td><td colspan="4">Not yet run</td></tr>`;
    const [passed, of, within] = tally(r, facts.id);
    return `<tr><td>${label}</td><td>${html(r.system)}, ${html(r.device)}${r.simulator ? (s === "android" ? " (emulator)" : " (simulator)") : ""}</td><td>${html(r.versions?.engine ?? "")}</td><td>${passed} of ${of}${within ? `, ${within} within rounding` : ""}</td><td><a href="${html(r.run)}">${html(r.run_date.slice(0, 10))}</a> (<a href="results/${s}.json">results</a>)</td></tr>`;
  };
  const checked = web
    ? `The app's tests run it without a browser: its numbers are the desktop sample's expected output, they follow the controls, and every plot draws.${runs.web ? ` They checked: ${runs.web.checks.map((c) => html(c.name)).join("; ")}.` : ""}`
    : "Every sample's output is compared with the same expected output the desktop run is compared with.";
  body.push(`<h2 id="results">The results</h2><p>${checked} The pictures above come from ${systems.length > 1 ? "these runs" : "this run"}; a picture never decides whether a run passed.</p><div class="scroll"><table><tr><th>System</th><th>${web ? "Browser" : "Device"}</th><th>BioLang</th><th>${web ? "Checks" : "Samples"} that pass</th><th>Run</th></tr>${systems.map(row).join("")}</table></div>`);
  body.push(`<h2 id="source">Source</h2><p>The app is in <a href="https://github.com/${facts.source.repo}/tree/${facts.source.commit}/${facts.source.folder}">${html(facts.source.repo)}/${html(facts.source.folder)}</a>, at commit <code>${facts.source.commit.slice(0, 7)}</code>, under the licence of that repository. ${html(facts.package.name)}: <a href="${html(facts.package.page)}">its page</a>.</p>`);
  const contents = body.map((b) => /<h2 id="([^"]+)">(.*?)<\/h2>/.exec(b)).map(([, id, title]) => `<li><a href="#${id}">${title}</a></li>`).join("");
  const at = list.findIndex((x) => x.name === name);
  const pager = `<nav class="pager" aria-label="Apps">${at > 0 ? `<p>Before: <a href="../${list[at - 1].name}/index.html">${html(list[at - 1].facts.title)}</a></p>` : ""}${at + 1 < list.length ? `<p>Next: <a href="../${list[at + 1].name}/index.html">${html(list[at + 1].facts.title)}</a></p>` : "<p>This is the last app.</p>"}</nav>`;
  write(`apps/${name}/index.html`, page(`${facts.title} - BioLang Learn`, facts.summary,
    `<main class="lesson"><details class="toc" open><summary>On this page</summary><ul>${contents}</ul></details><article><p class="up">App ${at + 1} of ${list.length}: <a href="../index.html">all apps</a></p>${a.checked ? "" : `<p class="draft"><strong>Draft.</strong> ${facts.draft ? `${html(facts.draft)} ` : ""}This lesson does not yet pass the release check. Run <code>node learn/check.mjs --released</code> to see why.</p>`}<h1>${html(facts.title)}</h1><p class="meta">${html(facts.framework)}, ${html(facts.level.toLowerCase())}, about ${facts.minutes} minutes. BioLang ${html(facts.biolang)}, ${html(facts.package.name)}.</p>
${markdown(text.intro)}<pre><code>${html(facts.package.install)}</code></pre>${body.join("\n")}${pager}</article></main>`));
  for (const dir of ["screens", "results"]) if (existsSync(join(folder, dir))) cpSync(join(folder, dir), join(out, "apps", name, dir), { recursive: true });
}
const shownApps = appList.filter((a) => a.ready);
for (const a of shownApps) appPage(a, shownApps);
const appRow = (a, prefix = "") => `<li><a href="${prefix}${a.name}/index.html"><b>${html(a.facts.title)}</b><span class="facts"><span>${html(a.facts.framework)}</span><span>${html(a.facts.level)}</span><span>${a.facts.minutes} min</span></span><i>${html(a.facts.summary)}</i></a></li>`;
const appsNote = "BioLang inside a phone app, on Android and iOS: each app runs the same samples as the desktop and checks every output.";
if (shownApps.length) write("apps/index.html", page("Apps - BioLang Learn", appsNote, `<main><p class="up"><a href="../index.html">Learn home</a></p><h1>Apps</h1>
<p class="lead">${appsNote}</p>
<section><ul class="list">${shownApps.map((a) => appRow(a)).join("")}</ul></section></main>`));

const first = tutorialList.find((t) => t.name === "hello-genomics");
const shownTutorials = tutorialList.filter((t) => t.ready || !t.facts.draft);
const shownNotebooks = notebookList.filter((n) => n.ready);
const notebookTopics = [...new Set(shownNotebooks.map((n) => n.facts.topic))];
/** Where a course comes from, after its summary in the lists. */
const adapted = (c) => (c.publisher && c.lessons[0] ? ` Adapted from ${c.publisher}, ${c.lessons[0].source.licence}.` : "");
const andList = (xs) => (xs.length > 1 ? `${xs.slice(0, -1).join(", ")} and ${xs.at(-1)}` : xs.join(""));
const sourcesNote = `The courses are adapted from open courses by ${andList([...new Set(made.map((c) => c.publisher).filter(Boolean))])}, under their own licences; each lesson names its original.`;
const courseStatus = (c) => (ready(c).length ? lessonCount(c) : coming(c.lessons.map((l) => l.biolang).reduce((m, v) => (newer(v, m) ? v : m), "0.0.0")));
const courseRow = (c, prefix = "") => `<li id="${c.id}" data-category="${html([...new Set(c.lessons.map((l) => l.category))].join("|"))}" data-words="${html([c.title, c.summary, ...c.lessons.map(words)].join(" ").toLowerCase())}"><a href="${prefix}${c.id}/index.html"><b>${html(c.title)}</b><span>${html(c.lessons[0]?.category ?? "")}</span><span>${html(levels(c.lessons))}</span><span>${courseStatus(c)}</span><i>${html(c.summary + adapted(c))}</i></a></li>`;
const notebookRow = (n) => `<li data-category="" data-words="${html([n.manifest.title, n.manifest.summary, topicName(n.facts.topic)].join(" ").toLowerCase())}"><a href="notebooks/${n.name}/index.html"><b>${html(n.manifest.title)}</b><span>${html(topicName(n.facts.topic))}</span><span>Notebook</span><span></span><i>${html(n.manifest.summary)}</i></a></li>`;
const coursesNote = "Each course follows a published course episode by episode, on its own data, in BioLang and every language beside the course's own code.";
write("courses/index.html", page("Courses - BioLang Learn", coursesNote, `<main><p class="up"><a href="../index.html">Learn home</a></p><h1>Courses</h1>
<p class="lead">${coursesNote}</p>
<p>${html(sourcesNote)}</p>
<section><ul class="list">${made.map((c) => courseRow(c, "../")).join("")}</ul></section></main>`));
// Home: one list of courses, tutorials (and notebooks), each row labelled with what it is. The search, the
// topics and the kind buttons all narrow the same list; the script shows it ten at a time.
const entry = (kind, label, href, title, summary, facts, words, category, extra = "") => `<li data-kind="${kind}"${extra} data-category="${html(category)}" data-words="${html(words.toLowerCase())}"><a href="${href}"><b>${html(title)}</b><span class="kind ${kind}">${label}</span>${facts.map((f) => `<span>${f}</span>`).join("")}<i>${html(summary)}</i></a></li>`;
const homeRows = [
  ...made.map((c) => entry("courses", "Course", `${c.id}/index.html`, c.title, c.summary + adapted(c), [html(c.lessons[0]?.category ?? ""), html(levels(c.lessons)), courseStatus(c)], ["course", c.title, c.summary, ...c.lessons.map(words)].join(" "), [...new Set(c.lessons.map((l) => l.category))].join("|"))),
  ...shownTutorials.map((t) => entry("tutorials", "Tutorial", t.ready ? `tutorials/${t.name}/index.html` : t.facts.from, t.facts.title, `${t.facts.summary}${t.ready ? "" : " On biolang.dev while it is checked here."}`, [html(t.facts.category), html(t.facts.level), `${t.facts.minutes} min`], ["tutorial", t.facts.title, t.facts.summary, t.facts.category, t.facts.level, ...(t.tags ?? [])].join(" "), t.facts.category)),
  ...shownApps.map((a) => entry("apps", "App", `apps/${a.name}/index.html`, a.facts.title, a.facts.summary, [html(a.facts.framework), html(a.facts.level), `${a.facts.minutes} min`], ["app", "phone", "mobile", "android", "ios", a.facts.framework, a.facts.title, a.facts.summary].join(" "), "")),
  ...shownNotebooks.map((n) => entry("notebooks", "Notebook", `notebooks/${n.name}/index.html`, n.manifest.title, n.manifest.summary, [html(topicName(n.facts.topic)), "", ""], ["notebook", n.manifest.title, n.manifest.summary, topicName(n.facts.topic)].join(" "), "")),
  // A course's single lessons are listed only for a search or a topic; otherwise the course stands for them.
  ...made.flatMap((c) => ready(c).map((l) => entry("courses", "Course lesson", l.path, l.title, `${l.summary} In the course ${c.title}.`, [html(l.category), html(l.level), l.time ?? `${l.minutes} min`], words(l), sorted(l).category, " data-lesson hidden"))),
];
const kindButtons = [["courses", "Courses", made.length], ["tutorials", "Tutorials", shownTutorials.length], ...(shownNotebooks.length ? [["notebooks", "Notebooks", shownNotebooks.length]] : []), ...(shownApps.length ? [["apps", "Apps", shownApps.length]] : [])];
const showRow = `<p class="filter show" role="group" aria-label="Show" hidden><span>Show</span>${kindButtons.map(([id, name, n]) => `<button type="button" data-show="${id}" aria-pressed="true">${name} (${n})</button>`).join("")}</p>`;
const coursesSection = `<p id="count" class="note" aria-live="polite"></p>
<ul class="list mixed" id="results">${homeRows.join("")}</ul>
<nav class="pager" id="pager" aria-label="Pages" hidden><button type="button" id="previous">Previous</button><span id="page"></span><button type="button" id="next">Next</button></nav>
<p class="note">Or see all <a href="tutorials/index.html">${shownTutorials.length} tutorials in order</a> and all <a href="courses/index.html">${made.length} courses</a>${shownApps.length ? `, or BioLang in <a href="apps/index.html">phone apps</a>` : ""}.</p>`;
write("index.html", page("Learn bioinformatics - BioLang Learn", "Real analyses in BioLang, Python, R and five more languages, checked against the original tools.", `<main class="home"><h1>Learn bioinformatics</h1>
<p class="lead">Real analyses in BioLang, Python, R, JavaScript, Dart, .NET, Go and C, checked against the original tools. New here? ${first?.ready ? `Start with <a href="tutorials/hello-genomics/index.html">${html(first.facts.title)}</a>, ${first.facts.minutes} minutes.` : `Start with <a href="https://www.biolang.dev/docs/tutorials/hello-genomics.html">a first analysis</a>.`}</p>
<p class="meta">${html(sourcesNote)} See <a href="courses/index.html">the courses</a>.</p>
<p class="search"><label for="search">Search tutorials${shownNotebooks.length ? ", notebooks" : ""} and courses</label><input id="search" type="search" placeholder="Topic, function or tool, such as DESeq2"></p>
${showRow}
${filterButtons([...shownTutorials.map((t) => t.facts.category), ...made.map((c) => [...new Set(c.lessons.map((l) => l.category))].join("|"))], "Topic")}
${coursesSection}
${listed.length ? `<section><h2>Books and practice</h2><ul class="list">${listed.map((l) => row(l, l.type)).join("")}</ul></section>` : ""}
<p id="none" hidden>Nothing found. Try another word, or look in the <a href="https://www.biolang.dev/docs/">documentation</a>.</p></main>`));
// Cloudflare Pages answers an address it has no page for with the home page, unless there is a 404.html.
// Its links start at the root, since it is shown at any depth.
writeFileSync(join(out, "404.html"), page("Not found - BioLang Learn", "There is no page at this address.", `<main><h1>Not found</h1>
<p>There is no page at this address. A lesson that is not yet checked with the published BioLang has no page yet.</p>
<p><a href="/index.html">All courses and lessons</a></p></main>`).replaceAll('="ROOT/', '="/'));
cpSync(join(here, "design"), join(out, "design"), { recursive: true });
for (const f of ["learn.css", "learn.js", "favicon.svg"]) copyFileSync(join(here, f), join(out, f));
console.log(`${shownApps.length} of ${appList.length} app lessons, ${made.flatMap(ready).length} of ${made.flatMap((c) => c.lessons).length} lessons and ${tutorialList.filter((t) => t.ready).length} of ${tutorialList.length} tutorials and ${notebookList.filter((n) => n.ready).length} of ${notebookList.length} notebook lessons with a page, ${listed.length} other entries in ${out}`);
