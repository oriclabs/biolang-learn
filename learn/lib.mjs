// What the runner, the check and the page builder share: reading a lesson, its download, and comparing tables.
import { createHash } from "node:crypto";
import { createReadStream, createWriteStream, existsSync, mkdirSync, readFileSync, readdirSync, renameSync, writeFileSync } from "node:fs";
import { homedir } from "node:os";
import { dirname, join } from "node:path";
import { Readable } from "node:stream";
import { pipeline } from "node:stream/promises";
import { fileURLToPath } from "node:url";
import { createInflateRaw, deflateRawSync, gunzipSync, inflateRawSync, crc32 } from "node:zlib";

export const here = dirname(fileURLToPath(import.meta.url));
export const courses = join(here, "..", "courses");
export const setup = JSON.parse(readFileSync(join(here, "setup.json"), "utf8"));
export const platforms = JSON.parse(readFileSync(join(here, "platforms.json"), "utf8"));
export const categories = JSON.parse(readFileSync(join(here, "categories.json"), "utf8"));
export const read = (...p) => readFileSync(join(...p), "utf8").replace(/\r\n/g, "\n");
// SEARCH: the same formula, but one search for the best value stops further from it. See courses.md for the others.
export const REASONS = ["SEARCH", "METHOD", "DEFAULTS", "VERSION", "RANDOM", "REFERENCE", "DATA"];

/** Every lesson folder, as [course, lesson]. */
export function lessons() {
  const found = [];
  for (const course of readdirSync(courses).sort()) {
    if (!existsSync(join(courses, course, "course.json"))) continue;
    for (const name of readdirSync(join(courses, course)).sort()) if (existsSync(join(courses, course, name, "lesson.json"))) found.push([course, name]);
  }
  return found;
}

export const programs = (facts) => [...facts.implementations, ...facts.references];
export const base = (file) => file.split("/").at(-1);

/** The project files a language needs, beside the program itself. */
export function projectFiles(id, version) {
  const folder = join(here, "projects", id);
  if (!existsSync(folder)) return {};
  return Object.fromEntries(readdirSync(folder).sort().map((f) => [f, read(folder, f).replaceAll("{version}", version)]));
}

/** A checksum of all that decides a program's result, whatever its line endings: if it changes, the result is out of date. */
export function inputs(folder, facts, program) {
  const hash = createHash("sha256");
  const add = (x) => hash.update(typeof x === "string" ? x : JSON.stringify(x ?? null));
  for (const d of facts.datasets) add(d.sha256);
  add(read(folder, program.file));
  for (const [name, text] of Object.entries(projectFiles(program.id, facts.biolang))) add(name + text);
  // What the run is judged by: the version asked for, how it is installed and run, the tables, the printed checks,
  // the figures, and this program's own rules for comparing.
  add({
    biolang: facts.biolang, setup: setup[program.id] ?? null, run: program.run, tables: facts.tables, checks: facts.checks,
    figures: (facts.figures ?? []).map((f) => ({ file: f.file, step: f.step, numbers: f.numbers, references: f.references })),
    differences: program.differences ?? null, without: program.without ?? null, columnNames: program.columnNames ?? null, gives: program.gives ?? null,
    // Files that two programs must write alike, byte for byte.
    ...(facts.sameFiles?.between.includes(program.id) && { sameFiles: facts.sameFiles }),
  });
  return hash.digest("hex").slice(0, 16);
}

/** The same for the exercises: their program, the answers they must give, and the data they read. */
export function exerciseInputs(folder, facts) {
  const hash = createHash("sha256");
  for (const d of facts.datasets) hash.update(d.sha256);
  hash.update(read(folder, facts.exercises.file));
  hash.update(JSON.stringify({ biolang: facts.biolang, answers: facts.exercises.answers }));
  return hash.digest("hex").slice(0, 16);
}

/** The same for the proof: its program, its rules, and the reference whose results it must give. */
export function proofInputs(folder, facts) {
  if (!facts.proof) return null;
  const hash = createHash("sha256"), reference = programs(facts).find((p) => p.id === facts.proof.with);
  hash.update(read(folder, facts.proof.file));
  hash.update(JSON.stringify({ proof: facts.proof, reference: reference ? inputs(folder, facts, reference) : null }));
  return hash.digest("hex").slice(0, 16);
}

/**
 * The command a reader is told to type, as this computer runs it: the first word is the program, which the
 * environment may name (BIOLANG_CLI for bl, PYTHON for python, RSCRIPT for Rscript, DART for dart, and for the
 * DESeq2 references DESEQ2_RSCRIPT and PYDESEQ2_PYTHON, for single cells SINGLECELL_RSCRIPT, SCANPY_PYTHON and SCVI_PYTHON); "./name" is a program in the lesson's folder.
 */
const TOOLS = { bl: ["BIOLANG_CLI"], python: ["PYTHON"], Rscript: ["RSCRIPT"], dart: ["DART"] };
const OWN_TOOLS = { "edger-5": { Rscript: ["EDGER5_RSCRIPT", "RSCRIPT"] }, maftools: { Rscript: ["MAFTOOLS_RSCRIPT", "RSCRIPT"] },
  bioconductor: { Rscript: ["DESEQ2_RSCRIPT", "RSCRIPT"] }, pydeseq2: { python: ["PYDESEQ2_PYTHON"] },
  singlecell: { Rscript: ["SINGLECELL_RSCRIPT", "RSCRIPT"] }, scanpy: { python: ["SCANPY_PYTHON", "PYTHON"] },
  scvi: { python: ["SCVI_PYTHON", "PYTHON"] },
  // Scripts for a shell: on Windows, "bash" alone may be another system's, and the original tools need Linux.
  biotoolx: { bash: ["BIOTOOLX_BASH"] }, bedtools: { bash: ["BEDTOOLS_BASH"] }, originals: { bash: ["ORIGINALS_BASH"] }, bioframe: { python: ["BIOFRAME_PYTHON", "PYTHON"] } };
export function shownCommand(line, id, env, work, win = process.platform === "win32") {
  const [first, ...rest] = line.trim().split(/\s+/);
  if (first.startsWith("./")) return [join(work, first.slice(2) + (win ? ".exe" : "")), ...rest];
  const names = OWN_TOOLS[String(id).split("-")[0]]?.[first] ?? TOOLS[first] ?? [];
  return [names.map((n) => env[n]).find(Boolean) ?? first, ...rest];
}

/** The install commands a project language's Setup shows, one command a line. */
export const installCommands = (id, version) => (setup[id]?.install ?? "").replaceAll("{version}", version).split("\n").filter(Boolean);

/**
 * Data is never kept in the repository: each dataset is downloaded from its own source, as the lesson's Setup tells
 * readers to, and kept in a cache outside it (BIOLANG_LEARN_DATA, or ~/.cache/biolang-learn), named by checksum.
 */
export const dataCache = () => process.env.BIOLANG_LEARN_DATA ?? join(homedir(), ".cache", "biolang-learn");
const sha = (bytes) => createHash("sha256").update(bytes).digest("hex");

async function download(url) {
  for (let tries = 1; ; tries += 1) {
    try {
      const answer = await fetch(url, { redirect: "follow" });
      if (!answer.ok) throw new Error(`${url}: ${answer.status} ${answer.statusText}`);
      return Buffer.from(await answer.arrayBuffer());
    } catch (error) {
      // A server may break off a long download: that is a TypeError of fetch, unlike an answer that says no.
      if (tries === 3 || !(error instanceof TypeError)) throw error.cause ? new Error(`${url}: ${error.cause.message ?? error.message}`) : error;
      await new Promise((go) => setTimeout(go, 2000 * tries));
    }
  }
}

/**
 * One member of a big zip archive without the rest: `piece` says which bytes of the archive hold it. The caller
 * checks the member's own checksum. A server that ignores the range is refused before it sends everything.
 */
export async function downloadPiece(url, { start, bytes, stored = false }) {
  const answer = await fetch(url, { redirect: "follow", headers: { Range: `bytes=${start}-${start + bytes - 1}` } });
  if (answer.status !== 206) {
    await answer.body?.cancel();
    throw new Error(`${url}: the server does not send parts of a file (${answer.status})`);
  }
  const packed = Buffer.from(await answer.arrayBuffer());
  return stored ? packed : inflateRawSync(packed);
}

/** The same, written to a file as it arrives: Node holds no more than 2 GiB in one buffer. */
export async function downloadPieceTo(file, url, { start, bytes, stored = false }) {
  const answer = await fetch(url, { redirect: "follow", headers: { Range: `bytes=${start}-${start + bytes - 1}` } });
  if (answer.status !== 206) {
    await answer.body?.cancel();
    throw new Error(`${url}: the server does not send parts of a file (${answer.status})`);
  }
  await pipeline([Readable.fromWeb(answer.body), ...(stored ? [] : [createInflateRaw()]), createWriteStream(file)]);
}

/** The checksum of a file of any size. */
export async function fileSha(file) {
  const sum = createHash("sha256");
  await pipeline(createReadStream(file, { highWaterMark: 1 << 22 }), sum);
  return sum.digest("hex");
}

/** Keeps bytes in the cache under their checksum, written whole or not at all. */
function cache(sum, bytes) {
  mkdirSync(dataCache(), { recursive: true });
  const file = join(dataCache(), sum), part = `${file}.${process.pid}.part`;
  writeFileSync(part, bytes);
  renameSync(part, file);
}

/** The bytes of one file of a zip archive. */
export function unzipMember(zipBytes, member) {
  const end = zipBytes.lastIndexOf(Buffer.from([0x50, 0x4b, 0x05, 0x06]));
  if (end < 0) throw new Error("not a zip archive");
  let at = zipBytes.readUInt32LE(end + 16);
  for (let n = zipBytes.readUInt16LE(end + 10); n > 0; n--) {
    if (zipBytes.readUInt32LE(at) !== 0x02014b50) throw new Error("a broken zip archive");
    const method = zipBytes.readUInt16LE(at + 10), size = zipBytes.readUInt32LE(at + 20);
    const nameLength = zipBytes.readUInt16LE(at + 28), extra = zipBytes.readUInt16LE(at + 30), comment = zipBytes.readUInt16LE(at + 32);
    const local = zipBytes.readUInt32LE(at + 42), name = zipBytes.toString("utf8", at + 46, at + 46 + nameLength);
    if (name === member) {
      const start = local + 30 + zipBytes.readUInt16LE(local + 26) + zipBytes.readUInt16LE(local + 28);
      const packed = zipBytes.subarray(start, start + size);
      if (method === 0) return Buffer.from(packed);
      if (method === 8) return inflateRawSync(packed);
      throw new Error(`${member} is packed in a way this reader does not know (${method})`);
    }
    at += 46 + nameLength + extra + comment;
  }
  throw new Error(`the archive has no ${member}`);
}

/** The bytes of one ordinary file of a tar archive, gzip-compressed (.tar.gz) or not. */
export function untarMember(tarBytes, member) {
  const tar = tarBytes[0] === 0x1f && tarBytes[1] === 0x8b ? gunzipSync(tarBytes) : tarBytes;
  const text = (at, length) => tar.toString("utf8", at, at + length).replace(/\0[\s\S]*$/, "");
  let longName = null;
  for (let at = 0; at + 512 <= tar.length;) {
    if (tar.subarray(at, at + 512).every((b) => b === 0)) break;
    const size = parseInt(text(at + 124, 12).trim() || "0", 8);
    const type = String.fromCharCode(tar[at + 156] || 0x30);
    const prefix = text(at + 345, 155);
    const name = longName ?? (prefix ? `${prefix}/${text(at, 100)}` : text(at, 100));
    const start = at + 512;
    longName = null;
    if (type === "L") longName = tar.toString("utf8", start, start + size).replace(/\0[\s\S]*$/, "");
    else if ((type === "0" || type === "\0") && name === member) return Buffer.from(tar.subarray(start, start + size));
    at = start + Math.ceil(size / 512) * 512;
  }
  throw new Error(`the archive has no ${member}`);
}

/** One member of an archive, zip unless the dataset says "tar.gz" or "tar". */
export const archiveMember = (bytes, archive) => (["tar.gz", "tar"].includes(archive.format) ? untarMember : unzipMember)(bytes, archive.member);

/** A dataset's bytes: from the cache, or from its source (taken out of its archive when it has one), always checked. */
export async function fetchDataset(d) {
  const file = join(dataCache(), d.sha256);
  if (existsSync(file) && sha(readFileSync(file)) === d.sha256) return readFileSync(file);
  let bytes;
  if (d.archive?.piece) bytes = await downloadPiece(d.url, d.archive.piece);
  else if (d.archive) {
    const kept = join(dataCache(), d.archive.sha256);
    let whole = existsSync(kept) ? readFileSync(kept) : null;
    if (!whole || sha(whole) !== d.archive.sha256) {
      whole = await download(d.url);
      if (sha(whole) !== d.archive.sha256) throw new Error(`${d.url} has checksum ${sha(whole)}, not ${d.archive.sha256}`);
      cache(d.archive.sha256, whole);
    }
    bytes = archiveMember(whole, d.archive);
  } else bytes = await download(d.url);
  if (sha(bytes) !== d.sha256) throw new Error(`${d.path}: the file from ${d.url} has checksum ${sha(bytes)}, not ${d.sha256}`);
  cache(d.sha256, bytes);
  return bytes;
}

/** A dataset's file in the cache, checked; for data too large to hold in memory. */
export async function datasetFile(d) {
  const file = join(dataCache(), d.sha256);
  if (existsSync(file) && await fileSha(file) === d.sha256) return file;
  if (!d.archive?.piece) { await fetchDataset(d); return file; }
  mkdirSync(dataCache(), { recursive: true });
  const part = `${file}.${process.pid}.part`;
  await downloadPieceTo(part, d.url, d.archive.piece);
  const got = await fileSha(part);
  if (got !== d.sha256) throw new Error(`${d.path}: the file from ${d.url} has checksum ${got}, not ${d.sha256}`);
  renameSync(part, file);
  return file;
}

/** Where readers get a dataset, in one line of plain text. */
export const dataHow = (d) => d.archive
  ? `download ${d.url} once, unpack it, and copy ${d.archive.member} to ${d.path}`
  : `download ${d.url} and save it as ${d.path}`;

/** The files of the lesson's download: the programs of every language and how to get the data, which it does not hold. */
export function bundle(folder, facts, version = facts.biolang) {
  const files = {};
  const put = (name, content) => {
    if (files[name] !== undefined) throw new Error(`two files of the download are called ${name}`);
    files[name] = content;
  };
  for (const p of programs(facts)) {
    put(base(p.file), read(folder, p.file));
    for (const [name, text] of Object.entries(projectFiles(p.id, version))) put(name, text);
  }
  const plain = (s) => s.replace(/<[^>]+>/g, "").replaceAll("{version}", version);
  put("README.txt", `${facts.title}\n${facts.summary}\n\nFirst get the data into a folder data/ here:\n${
    facts.datasets.map((d) => `  ${d.path}: ${dataHow(d)}`).join("\n")}\n\nOpen a terminal in this folder. Each program reads data/ and writes its tables here.\n\n${
    programs(facts).map((p) => {
      const s = setup[p.id];
      return [`${p.name} (${base(p.file)})`, `  Needs: ${s.needs}.`, ...(s.text ? [`  First: ${plain(s.text)}`] : []),
        ...(s.install ? [`  Install:`, ...plain(s.install).split("\n").map((l) => `    ${l}`)] : []), `  Run: ${p.run}`].join("\n");
    }).join("\n\n")}\n\nBased on "${facts.source.title}" by ${facts.source.authors}, ${facts.source.licence}.\n${facts.source.url}\n`);
  put("ATTRIBUTION.md", read(folder, "ATTRIBUTION.md"));
  return files;
}

/** A zip of `files` inside one folder. The same files always give the same zip. */
export function zip(folder, files) {
  const parts = [], list = [];
  let at = 0;
  for (const [name, content] of Object.entries(files)) {
    const path = Buffer.from(`${folder}/${name}`), raw = Buffer.from(content), packed = deflateRawSync(raw, { level: 9 });
    const about = Buffer.alloc(26);
    about.writeUInt16LE(20, 0); about.writeUInt16LE(0x0800, 2); about.writeUInt16LE(8, 4); about.writeUInt16LE(0, 6); about.writeUInt16LE(0x5c21, 8);
    about.writeUInt32LE(crc32(raw), 10); about.writeUInt32LE(packed.length, 14); about.writeUInt32LE(raw.length, 18); about.writeUInt16LE(path.length, 22);
    parts.push(Buffer.from("PK\x03\x04", "latin1"), about, path, packed);
    const tail = Buffer.alloc(14);
    tail.writeUInt32LE(at, 10);
    list.push(Buffer.from("PK\x01\x02\x14\x00", "latin1"), about, tail, path);
    at += 30 + path.length + packed.length;
  }
  const index = Buffer.concat(list), end = Buffer.alloc(22), count = Object.keys(files).length;
  end.write("PK\x05\x06", 0, "latin1"); end.writeUInt16LE(count, 8); end.writeUInt16LE(count, 10); end.writeUInt32LE(index.length, 12); end.writeUInt32LE(at, 16);
  return Buffer.concat([...parts, index, end]);
}

/** A CSV file as Map(key of the row -> record). Missing values are null and numbers are numbers. */
export function parseCsv(text, names = {}) {
  const rows = [];
  let row = [], cell = "", quoted = false;
  for (let i = 0; i < text.length; i += 1) {
    const c = text[i];
    if (quoted) {
      if (c !== '"') cell += c;
      else if (text[i + 1] === '"') { cell += c; i += 1; } else quoted = false;
    } else if (c === '"') quoted = true;
    else if (c === ",") { row.push(cell); cell = ""; }
    else if (c === "\n") { row.push(cell); rows.push(row); row = []; cell = ""; }
    else if (c !== "\r") cell += c;
  }
  if (cell !== "" || row.length) rows.push([...row, cell]);
  const header = rows.shift().map((h) => names[h] ?? h);
  const table = new Map();
  for (const r of rows) {
    if (r.length !== header.length) throw new Error(`a row has ${r.length} cells, the header ${header.length}: ${r.slice(0, 3)}`);
    if (table.has(r[0])) throw new Error(`two rows are called ${r[0]}`);
    table.set(r[0], Object.fromEntries(header.slice(1).map((h, i) => [h, value(r[i + 1])])));
  }
  return { columns: header.slice(1), rows: table };
}
const value = (s) => (/^(|na|nan|nil|null|none)$/i.test(s) ? null : s.trim() !== "" && Number.isFinite(Number(s)) ? Number(s) : s.toLowerCase());

/**
 * When are two numbers the same? Fixed here for every lesson, before anything is compared.
 * - sdk: the SDKs share one engine, built by different compilers. Their math libraries can round exp and log
 *   differently in the last bit, so nine digits, and for a p-value eight (it grows with the square of the statistic).
 * - number: three digits. Two programs that search for the same best fit stop at slightly different places.
 * - p: a p-value's size (its power of ten) to 0.01, which is 2% of the value.
 */
export const SAME = {
  sdk: (a, b) => Math.abs(a - b) <= 1e-9 * Math.max(Math.abs(a), Math.abs(b)) + 1e-10,
  sdkP: (a, b) => Math.abs(a - b) <= 1e-8 * Math.max(Math.abs(a), Math.abs(b)),
  number: (a, b) => Math.abs(a - b) <= 1e-3 * Math.max(Math.abs(a), Math.abs(b)) + 1e-6,
  p: (a, b) => Math.abs(Math.log10(Math.max(a, 1e-300)) - Math.log10(Math.max(b, 1e-300))) <= 0.01,
};
const kind = (column) => (/^(pvalue|padj|fdr|qvalue)$/.test(column) ? "p" : "number");

/** Compares one column, row by row. A value that only one side has counts as different. */
export function compareColumn(ours, theirs, column, rule = kind(column)) {
  if (rule === "sdk" && kind(column) === "p") rule = "sdkP";
  for (const [who, t] of [["ours", ours], ["theirs", theirs]]) if (!t.columns.includes(column)) throw new Error(`${who} has no column ${column}`);
  let same = 0, worst = null;
  const gaps = [];
  const keys = new Set([...ours.rows.keys(), ...theirs.rows.keys()]);
  for (const key of keys) {
    const a = ours.rows.get(key)?.[column], b = theirs.rows.get(key)?.[column];
    const numbers = typeof a === "number" && typeof b === "number";
    if (numbers) gaps.push(a === b ? 0 : Math.abs(a - b) / Math.max(Math.abs(a), Math.abs(b)));
    if (numbers ? SAME[rule](a, b) : a === b && a !== undefined) { same += 1; continue; }
    const size = numbers ? Math.abs(a - b) / (Math.abs(a) + Math.abs(b)) : 2;
    if (!worst || size > worst.size) worst = { row: key, ours: a ?? null, theirs: b ?? null, size };
  }
  if (worst) delete worst.size;
  gaps.sort((a, b) => a - b);
  return { rows: keys.size, same, share: keys.size ? same / keys.size : 0, typical: gaps[gaps.length >> 1] ?? null, ...(worst && { worst }) };
}

/** Compares which rows are significant: the names, not only how many. */
export function compareList(ours, theirs, column = "padj", below = 0.05) {
  const pick = (t) => new Set([...t.rows].filter(([, r]) => r[column] !== null && r[column] < below).map(([key]) => key));
  const a = pick(ours), b = pick(theirs), shared = [...a].filter((k) => b.has(k)).length, all = a.size + b.size - shared;
  return { ours: a.size, theirs: b.size, shared, rows: all, same: shared, share: all ? shared / all : 1 };
}

/**
 * One state for each compared thing. `accepted` are the differences the lesson explains: without one a difference is
 * an error, as is an explanation for something that is the same, or a difference larger than the explanation allows.
 */
export function judge(found, accepted) {
  const errors = [], used = new Set();
  const rows = found.map((f) => {
    if (f.same === f.rows) return { ...f, state: "MATCH" };
    const why = accepted.find((d) => d.tables.includes(f.table) && d.columns.includes(f.column));
    const what = `${f.table} ${f.column}: ${(100 * f.share).toFixed(2)}% the same`;
    if (!why) { errors.push(`${what}, with no reason${f.worst ? ` (${f.worst.row}: ${f.worst.ours} and ${f.worst.theirs})` : ""}`); return { ...f, state: "DIFFERENT", reason: "UNKNOWN" }; }
    used.add(`${accepted.indexOf(why)} ${f.table} ${f.column}`);
    if (f.share < why.least) errors.push(`${what}, but its reason allows no less than ${100 * why.least}%`);
    return { ...f, state: "DIFFERENT", reason: why.reason };
  });
  accepted.forEach((d, i) => {
    for (const t of d.tables) for (const c of d.columns) if (!used.has(`${i} ${t} ${c}`)) errors.push(`${t} ${c}: has the reason ${d.reason}, but it is the same or was not compared. Remove the reason`);
  });
  return { rows, errors };
}

/** A table with adjusted p-values is also compared by its list: the rows below 0.05. */
export const listed = (t) => t.columns.includes("padj");

/** All columns of all tables of a lesson, for one other program. */
export function compareTables(facts, ours, theirs, { exact = false, without = [] } = {}) {
  const found = [];
  for (const t of facts.tables) {
    if (without.includes(t.file)) continue;
    if (!theirs[t.file]) throw new Error(`${t.file} was not written`);
    const a = ours[t.file], b = theirs[t.file];
    for (const column of exact ? a.columns : t.columns) found.push({ table: t.file, column, ...compareColumn(a, b, column, exact ? "sdk" : undefined) });
    if (listed(t)) found.push({ table: t.file, column: "list", ...compareList(a, b) });
  }
  return found;
}
