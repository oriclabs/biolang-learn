// The pages of the notebook lessons: notebooks/index.html, and for each lesson notebooks/<name>/index.html with its
// licence, attribution, data and Studio link, and its notebook (or one page for each of its notebooks), each cell
// with the result of the last run. Called by learn/build.mjs.
import { cpSync, existsSync, mkdirSync } from "node:fs";
import { join } from "node:path";
import { read } from "./lib.mjs";
import { NC_TERMS, NOTEBOOK_LICENCES, SA_TERMS, cells, licenceParts, nonCommercial, notebookLessons, parts, shareAlike, studioLink } from "./notebooks.mjs";

const html = (s) => String(s).replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;").replace(/"/g, "&quot;");
const TOPICS = { biostatistics: "Biostatistics", "data-quality": "Data quality", ecology: "Ecology", epidemiology: "Epidemiology", genomics: "Genomics", "machine-learning": "Machine learning", microbiology: "Microbiology", phylogenetics: "Phylogenetics", "sequence-analysis": "Sequence analysis", transcriptomics: "Transcriptomics", visualization: "Visualization" };
export const topicName = (t) => TOPICS[t] ?? t;

// A relative link that is not a figure goes to the lesson's own file in biolang-lessons.
let sourceBase = "";
const target = (u) => (/^(https?:|mailto:|#|figures\/)/.test(u) || !sourceBase ? u : `${sourceBase}/${u}`);

/** Inline Markdown: code, links, images, bold and italic. */
function inline(text) {
  const keep = [];
  const hold = (s) => `\u0000${keep.push(s) - 1}\u0000`;
  let s = text.replace(/`([^`]+)`/g, (_, c) => hold(`<code>${html(c)}</code>`));
  s = s.replace(/!\[([^\]]*)\]\(([^)\s]+)\)/g, (_, alt, src) => hold(`<img src="${html(src)}" alt="${html(alt)}" loading="lazy">`));
  s = s.replace(/\[([^\]]+)\]\(([^)\s]+)\)/g, (_, t, u) => hold(`<a href="${html(target(u))}">${inline(t)}</a>`));
  s = s.replace(/\bhttps?:\/\/[^\s<>()]+[^\s<>().,;:]/g, (u) => hold(`<a href="${html(u)}">${html(u)}</a>`));
  s = html(s).replace(/\*\*([^*]+)\*\*/g, "<strong>$1</strong>").replace(/(^|[^\w*])\*([^*\s][^*]*?)\*(?!\w)/g, "$1<em>$2</em>").replace(/(^|\W)_([^_\s][^_]*?)_(?!\w)/g, "$1<em>$2</em>");
  return s.replace(/\u0000(\d+)\u0000/g, (_, i) => keep[Number(i)]);
}

/** The Markdown the notebooks use: headings (one level down, under the page's own), quotes, lists, fenced text, paragraphs. */
export function notebookMarkdown(text, shift = 1) {
  const lines = text.replace(/\r\n/g, "\n").split("\n"), out = [];
  for (let i = 0; i < lines.length;) {
    const line = lines[i];
    if (!line.trim()) { i++; continue; }
    let m;
    if ((m = line.match(/^(#{1,6})\s+(.*)$/))) {
      const level = Math.min(6, m[1].length + shift);
      out.push(`<h${level}>${inline(m[2])}</h${level}>`); i++; continue;
    }
    if (/^```/.test(line)) {
      const body = [];
      for (i++; i < lines.length && !/^```\s*$/.test(lines[i]); i++) body.push(lines[i]);
      i++;
      out.push(`<pre><code>${html(body.join("\n"))}</code></pre>`); continue;
    }
    if (/^\s*\|/.test(line) && /^\s*\|?\s*:?-{3,}/.test(lines[i + 1] ?? "")) {
      const row = (l) => l.trim().replace(/^\||\|$/g, "").split("|").map((c) => c.trim());
      const head = row(line), body = [];
      for (i += 2; i < lines.length && /^\s*\|/.test(lines[i]); i++) body.push(row(lines[i]));
      out.push(`<div class="scroll"><table><tr>${head.map((c) => `<th>${inline(c)}</th>`).join("")}</tr>${body.map((r) => `<tr>${r.map((c) => `<td>${inline(c)}</td>`).join("")}</tr>`).join("")}</table></div>`); continue;
    }
    if (line.startsWith(">")) {
      const body = [];
      for (; i < lines.length && lines[i].startsWith(">"); i++) body.push(lines[i].replace(/^> ?/, ""));
      out.push(`<blockquote>${notebookMarkdown(body.join("\n"), shift)}</blockquote>`); continue;
    }
    if ((m = line.match(/^\s*([-*]|\d+\.)\s+/))) {
      const ordered = /\d/.test(m[1]), items = [];
      for (; i < lines.length && lines[i].trim(); i++) {
        const item = lines[i].match(/^\s*([-*]|\d+\.)\s+(.*)$/);
        if (item) items.push(item[2]); else items[items.length - 1] += ` ${lines[i].trim()}`;
      }
      const tag = ordered ? "ol" : "ul";
      out.push(`<${tag}>${items.map((x) => `<li>${inline(x)}</li>`).join("")}</${tag}>`); continue;
    }
    const body = [];
    for (; i < lines.length && lines[i].trim() && !/^(#{1,6}\s|```|>|\s*\||\s*([-*]|\d+\.)\s)/.test(lines[i]); i++) body.push(lines[i].trim());
    out.push(`<p>${inline(body.join(" "))}</p>`);
  }
  return out.join("\n");
}

const cellValue = (v) => (v === null || v === undefined ? "" : typeof v === "number" ? String(v) : String(v));
/** What one cell gave, as Studio shows it. */
function output(cell) {
  if (!cell) return "";
  const parts = [];
  if (cell.stdout) parts.push(`<pre class="out">${html(cell.stdout.replace(/\n$/, ""))}</pre>`);
  if (cell.warnings) parts.push(`<p class="note">Warning: ${html(cell.warnings)}</p>`);
  if (cell.error) parts.push(`<pre class="out">Error: ${html(cell.error)}</pre>`);
  if (cell.figure) parts.push(`<figure class="figures"><img src="${cell.figure}" alt="The figure of cell ${cell.n}" loading="lazy"></figure>`);
  if (cell.table) parts.push(`<div class="scroll"><table><tr>${cell.table.columns.map((c) => `<th>${html(c)}</th>`).join("")}</tr>${
    cell.table.rows.map((r) => `<tr>${r.map((v) => `<td>${html(cellValue(v))}</td>`).join("")}</tr>`).join("")}</table></div>${
    cell.table.nrow > cell.table.rows.length ? `<p class="note">The first ${cell.table.rows.length} of ${cell.table.nrow} rows.</p>` : ""}`);
  if (cell.display !== undefined) parts.push(`<pre class="out">${html(cell.display)}</pre>`);
  return parts.join("\n");
}

/** A notebook with each cell's result. */
function notebookBody(lesson, part, results) {
  const got = results?.parts?.[part.id]?.cells ?? [];
  let n = 0;
  return cells(read(lesson.folder, "lesson", part.entry)).map((c) => {
    if (c.kind === "markdown") return notebookMarkdown(c.text);
    const cell = got[n++];
    return `<pre class="cell"><code>${html(c.code)}</code></pre>\n${output(cell)}`;
  }).join("\n");
}

const licenceLink = (line) => {
  const [main, ...rest] = licenceParts(line);
  return `${NOTEBOOK_LICENCES[main] ? `<a href="${NOTEBOOK_LICENCES[main]}">${html(main)}</a>` : html(main)}${rest.length ? `; ${html(rest.join("; "))}` : ""}`;
};

/** The lesson's licences as given, what they ask, and its attribution. */
export function licenceSection(lesson) {
  const { facts, manifest } = lesson, s = manifest.source ?? {};
  const lines = [facts.licence, s.licence];
  const terms = [lines.some(nonCommercial) && NC_TERMS, lines.some(shareAlike) && SA_TERMS].filter(Boolean);
  return `<section id="licence"><h2>Licence and attribution</h2>
<p>This lesson: ${licenceLink(facts.licence)}. It adapts <a href="${html(s.url)}">${html(s.title ?? s.url)}</a> by ${html(s.copyright)}, under ${licenceLink(s.licence)}. These are the licences the lesson itself gives; it keeps them here.</p>
${terms.map((t) => `<p><strong>${html(t.split(":")[0])}:</strong>${html(t.slice(t.indexOf(":") + 1))}</p>`).join("\n")}
<details open><summary>Attribution, as the lesson gives it</summary>${notebookMarkdown(read(lesson.folder, "lesson", manifest.attribution ?? "ATTRIBUTION.md"), 2)}</details>
</section>`;
}

const size = (bytes) => (bytes < 1e6 ? `${Math.max(1, Math.round(bytes / 1024))} KB` : `${(bytes / 1048576).toFixed(1)} MB`);

/** Writes the notebook pages; gives the lessons with a page, for the home page. */
export function notebookPages({ write, page, out, released, review }) {
  const all = notebookLessons().map((l) => {
    const found = review(l.folder, { strict: true }).wrong;
    if (released && found.length) console.log(`not published: notebooks/${l.name}: ${found.length} problems, such as: ${found[0]}`);
    return { ...l, checked: !found.length, ready: !found.length || !released };
  });
  for (const l of all.filter((x) => x.ready)) {
    sourceBase = `https://github.com/oriclabs/biolang-lessons/blob/${l.facts.source.commit}/${l.facts.source.path}`;
    const results = existsSync(join(l.folder, "results.json")) ? JSON.parse(read(l.folder, "results.json")) : null;
    const ps = parts(l.manifest), run = results?.run;
    for (const dir of ["output", "lesson/figures"]) if (existsSync(join(l.folder, dir))) {
      mkdirSync(join(out, "notebooks", l.name, dir.replace("lesson/", "")), { recursive: true });
      cpSync(join(l.folder, dir), join(out, "notebooks", l.name, dir.replace("lesson/", "")), { recursive: true });
    }
    const ran = run?.state === "RAN" ? `Every result below comes from running the notebook${ps.length > 1 ? "s" : ""} with BioLang ${html(run.version)}${run.build ? ` (${html(run.build)})` : ""} on ${html(run.date)}, cell after cell, as Studio runs ${ps.length > 1 ? "them" : "it"}.` : "";
    const head = `<p class="up"><a href="../index.html">All notebook lessons</a></p>
${l.checked ? "" : `<p class="draft">Not yet checked for publishing: this page is built for review only.</p>`}`;
    const studio = `<p><a class="studio" href="${studioLink(l.facts)}">Open in Studio</a>: runs the lesson in your browser with BioLang Studio, data and all.</p>`;
    const data = l.manifest.datasets?.length ? `<section id="data"><h2>Data</h2><p>Studio downloads these files and checks each one's SHA-256; they are not kept on this site.</p><ul>${
      l.manifest.datasets.map((d) => `<li><a href="${html(d.url)}">${html(d.path)}</a>, ${size(d.bytes ?? 0)}: ${html(d.title ?? "")}${d.citation ? `. ${html(d.citation)}` : ""}. SHA-256 <code>${html(d.sha256)}</code></li>`).join("")}</ul></section>` : "";
    const about = `${studio}<p class="note">${ran} Version ${html(l.facts.version)} of <a href="https://github.com/oriclabs/biolang-lessons/tree/${l.facts.source.commit}/${html(l.facts.source.path)}">oriclabs/${html(l.facts.name)}</a>.</p>`;
    const title = html(l.manifest.title);
    if (ps.length === 1) {
      write(`notebooks/${l.name}/index.html`, page(`${l.manifest.title} - BioLang Learn`, l.manifest.summary, `<main>${head}<h1>${title}</h1>
<p class="lead">${html(l.manifest.summary)}</p>${about}
${licenceSection(l)}
${data}
<section id="notebook"><h2>The notebook</h2>${notebookBody(l, ps[0], results)}</section></main>`));
    } else {
      write(`notebooks/${l.name}/index.html`, page(`${l.manifest.title} - BioLang Learn`, l.manifest.summary, `<main>${head}<h1>${title}</h1>
<p class="lead">${html(l.manifest.summary)}</p>${about}
<ol class="list steps">${ps.map((p) => `<li><a href="${p.id}.html"><b>${html(p.title)}</b><i>${html(p.summary ?? "")}</i></a></li>`).join("")}</ol>
${licenceSection(l)}
${data}</main>`));
      ps.forEach((p, i) => write(`notebooks/${l.name}/${p.id}.html`, page(`${p.title} - ${l.manifest.title} - BioLang Learn`, p.summary ?? l.manifest.summary, `<main><p class="up"><a href="index.html">${title}</a>: notebook ${i + 1} of ${ps.length}</p>
<h1>${html(p.title)}</h1><p class="lead">${html(p.summary ?? "")}</p>${studio}
<p class="note">${licenceParts(l.facts.licence)[0] ? `Licence: ${licenceLink(l.facts.licence)}; the attribution and what the licence asks are on <a href="index.html#licence">the lesson's page</a>.` : ""}</p>
<section id="notebook">${notebookBody(l, p, results)}</section>
<nav class="pager"><p>${i ? `<a href="${ps[i - 1].id}.html">Before: ${html(ps[i - 1].title)}</a>` : ""}</p><p>${i + 1 < ps.length ? `<a href="${ps[i + 1].id}.html">Next: ${html(ps[i + 1].title)}</a>` : ""}</p></nav></main>`)));
    }
  }
  const topics = [...new Set(all.map((l) => l.facts.topic))];
  write("notebooks/index.html", page("Notebook lessons - BioLang Learn", "Lessons from open textbooks and courses, as BioLang notebooks that run in Studio.", `<main><p class="up"><a href="../index.html">Learn home</a></p><h1>Notebook lessons</h1>
<p class="lead">Chapters of open textbooks and courses, written again as BioLang notebooks. Each page shows every cell with its result, and opens in Studio to run it yourself. Each lesson keeps the licence of its source; several allow only non-commercial use.</p>
${topics.map((t) => `<section id="${html(t)}"><h2>${html(topicName(t))}</h2><ul class="list steps">${all.filter((l) => l.facts.topic === t).map((l) => l.ready
    ? `<li><a href="${l.name}/index.html"><b>${html(l.manifest.title)}</b><span>${html(licenceParts(l.facts.licence)[0])}</span><i>${html(l.manifest.summary)}</i></a></li>`
    : `<li class="waiting"><b>${html(l.manifest.title)}</b><span>${html(licenceParts(l.facts.licence)[0])}</span><i>${html(l.manifest.summary)} Not published here yet: it does not pass the check.</i></li>`).join("")}</ul></section>`).join("\n")}</main>`));
  return all;
}
