// Runs the notebooks of a notebook lesson as Studio does, cell after cell in one session, and writes results.json and
// output/ (the figures the cells draw):
//   node learn/run-notebook.mjs notebooks/<name> [...]
// Each notebook runs in a new folder with its data, downloaded from its source and checked, through `bl mcp`, whose
// eval tool keeps one session and gives each cell's value as Studio shows it, what it printed, its warnings, and a
// figure as PNG. BIOLANG_CLI is the bl to use; BIOLANG_BUILD names a build that is not a release.
// Exit code 1: a cell failed, or a notebook did not run.
import { spawn, spawnSync } from "node:child_process";
import { existsSync, mkdirSync, mkdtempSync, rmSync, writeFileSync } from "node:fs";
import { arch, platform, tmpdir } from "node:os";
import { dirname, join, resolve } from "node:path";
import { fetchDataset, read } from "./lib.mjs";
import { codeCells, notebookInputs, parts } from "./notebooks.mjs";

const env = { ...process.env, DO_NOT_TRACK: "1", BIOLANG_NO_UPDATE_CHECK: "1" };
const bl = env.BIOLANG_CLI ?? "bl";
const today = new Date().toISOString().slice(0, 10), system = `${platform()} ${arch()}`;
const version = spawnSync(bl, ["--version"], { encoding: "utf8", env }).stdout?.trim().split(/\s+/).at(-1);
if (!version) throw new Error(`${bl} did not say its version`);

/** One `bl mcp` session in a folder: call(code) gives the eval tool's answer. */
function session(work) {
  const child = spawn(bl, ["mcp"], { cwd: work, env, stdio: ["pipe", "pipe", "ignore"] });
  let buffer = "", waiting = new Map(), id = 0;
  child.stdout.setEncoding("utf8");
  child.stdout.on("data", (chunk) => {
    buffer += chunk;
    for (let at; (at = buffer.indexOf("\n")) >= 0;) {
      const line = buffer.slice(0, at); buffer = buffer.slice(at + 1);
      if (!line.trim()) continue;
      const message = JSON.parse(line);
      waiting.get(message.id)?.(message); waiting.delete(message.id);
    }
  });
  const send = (method, params) => new Promise((done, failed) => {
    const n = ++id;
    const timer = setTimeout(() => failed(new Error(`no answer in 10 minutes to ${method}`)), 600_000);
    waiting.set(n, (m) => { clearTimeout(timer); done(m); });
    child.stdin.write(`${JSON.stringify({ jsonrpc: "2.0", id: n, method, params })}\n`);
  });
  return {
    start: async () => {
      await send("initialize", { protocolVersion: "2024-11-05", capabilities: {}, clientInfo: { name: "biolang-learn", version: "1" } });
      child.stdin.write(`${JSON.stringify({ jsonrpc: "2.0", method: "notifications/initialized" })}\n`);
    },
    call: (code) => send("tools/call", { name: "eval", arguments: { code } }),
    // The folder can be removed only once bl has let go of it.
    stop: () => new Promise((done) => {
      if (child.exitCode !== null || child.signalCode) return done();
      child.once("exit", () => done());
      child.stdin.end();
      setTimeout(() => child.kill(), 5000).unref();
    }),
  };
}

/** One cell's result as the page shows it. */
function result(answer, n, part, figures) {
  if (answer.error) return { n, error: answer.error.message ?? JSON.stringify(answer.error) };
  const content = answer.result?.content ?? [];
  const text = content.find((c) => c.type === "text")?.text ?? "";
  let said;
  try { said = JSON.parse(text); } catch { said = { error: text }; }
  if (answer.result?.isError || said.error) return { n, error: String(said.error ?? text).slice(0, 4000), stdout: said.stdout || undefined };
  const cell = { n, type: said.type };
  if (said.stdout) cell.stdout = said.stdout.replace(/\r\n/g, "\n");
  if (said.warnings) cell.warnings = said.warnings.replace(/\r\n/g, "\n");
  const image = content.find((c) => c.type === "image");
  if (image) {
    cell.figure = `output/${part}-${n}.png`;
    figures[cell.figure] = Buffer.from(image.data, "base64");
  } else if (said.type === "Table" && said.value?.columns) {
    cell.table = { columns: said.value.columns, rows: said.value.rows.slice(0, 20).map((r) => said.value.columns.map((c) => r[c] ?? null)), nrow: said.value.nrow };
  } else if (said.type !== "Nil") cell.display = said.display;
  return cell;
}

let failed = false;
for (const arg of process.argv.slice(2)) {
  const folder = resolve(arg), manifest = JSON.parse(read(folder, "lesson", "lesson.json"));
  const results = { schema: 1, run: { state: "RAN", date: today, version, ...(env.BIOLANG_BUILD && { build: env.BIOLANG_BUILD }), system }, parts: {}, problems: [] };
  // A file whose source no longer gives the bytes the lesson names stops the lesson, as it stops Studio's Prepare.
  const data = {};
  for (const d of manifest.datasets ?? []) {
    try { data[d.path] = await fetchDataset(d); } catch (error) { results.problems.push(`data: ${error.message}`); }
  }
  if (results.problems.length) {
    results.run = { state: "NOT_RUN", date: today, why: "its data could not be had" };
    writeFileSync(join(folder, "results.json"), `${JSON.stringify(results, null, 2)}\n`);
    rmSync(join(folder, "output"), { recursive: true, force: true });
    console.log(`${manifest.id}: not run:\n  ${results.problems.join("\n  ")}`);
    failed = true;
    continue;
  }
  const figures = {};
  for (const part of parts(manifest)) {
    const work = mkdtempSync(join(tmpdir(), "notebook-"));
    const began = performance.now();
    const s = session(work);
    try {
      for (const [name, bytes] of Object.entries(data)) {
        mkdirSync(dirname(join(work, name)), { recursive: true });
        writeFileSync(join(work, name), bytes);
      }
      await s.start();
      const done = [];
      for (const [i, c] of codeCells(read(folder, "lesson", part.entry)).entries()) {
        const cell = result(await s.call(c.code), i + 1, part.id, figures);
        if (cell.error) results.problems.push(`${part.id}: cell ${i + 1} failed: ${cell.error.split("\n")[0]}`);
        done.push(cell);
      }
      results.parts[part.id] = { inputs: notebookInputs(folder, manifest, part), seconds: Math.round((performance.now() - began) / 100) / 10, cells: done };
    } catch (error) {
      results.parts[part.id] = { state: "ERROR", why: error.message.slice(0, 2000) };
      results.problems.push(`${part.id}: did not run: ${error.message.split("\n")[0]}`);
    } finally {
      await s.stop();
      rmSync(work, { recursive: true, force: true, maxRetries: 5, retryDelay: 200 });
    }
  }
  rmSync(join(folder, "output"), { recursive: true, force: true });
  for (const [name, bytes] of Object.entries(figures)) {
    mkdirSync(dirname(join(folder, name)), { recursive: true });
    writeFileSync(join(folder, name), bytes);
  }
  writeFileSync(join(folder, "results.json"), `${JSON.stringify(results, null, 2)}\n`);
  const cellsRun = Object.values(results.parts).reduce((n, p) => n + (p.cells?.length ?? 0), 0);
  console.log(`${manifest.id}: ${Object.keys(results.parts).length} notebook(s), ${cellsRun} cells, ${Object.keys(figures).length} figures${results.problems.length ? `, ${results.problems.length} problems:\n  ${results.problems.join("\n  ")}` : ""}`);
  if (results.problems.length) failed = true;
}
process.exit(failed ? 1 : 0);
