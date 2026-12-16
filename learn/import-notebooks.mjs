// Copies the Studio lessons of oriclabs/biolang-lessons into notebooks/, unchanged, with where they come from:
//   node learn/import-notebooks.mjs <biolang-lessons checkout> <biolang-registry checkout>
// Both checkouts must be clean. Each lesson the registry lists gets notebooks/<name>/notebook.json and lesson/, a
// copy of its manifest, notebooks, attribution, source map, validation and the figures its text shows. Its data is
// not copied: readers and the runner download it from its source. Run learn/run-notebook.mjs afterwards.
import { spawnSync } from "node:child_process";
import { createHash } from "node:crypto";
import { mkdirSync, readdirSync, rmSync, writeFileSync } from "node:fs";
import { dirname, join, resolve } from "node:path";
import { read } from "./lib.mjs";
import { fileSha, notebooksFolder, parts } from "./notebooks.mjs";

const [lessonsRepo, registryRepo] = process.argv.slice(2).map((p) => resolve(p));
if (!lessonsRepo || !registryRepo) throw new Error("usage: node learn/import-notebooks.mjs <biolang-lessons> <biolang-registry>");
const git = (repo, ...args) => {
  const r = spawnSync("git", ["-c", `safe.directory=${repo.replaceAll("\\", "/")}`, "-C", repo, ...args], { encoding: "utf8" });
  if (r.status !== 0) throw new Error(`git ${args.join(" ")} in ${repo}: ${r.stderr}`);
  return r.stdout.trim();
};
for (const repo of [lessonsRepo, registryRepo]) if (git(repo, "status", "--porcelain")) throw new Error(`${repo} has changes: use a clean checkout`);
const lessonsCommit = git(lessonsRepo, "rev-parse", "HEAD"), registryCommit = git(registryRepo, "rev-parse", "HEAD");
const RAW = /^https:\/\/raw\.githubusercontent\.com\/oriclabs\/biolang-lessons\/([^/]+)\/lessons\/(.+)\/lesson\.json$/;
/** A file of biolang-lessons at a commit, as bytes: the registry may pin a lesson to a commit before main's. */
const show = (ref, path) => {
  const r = spawnSync("git", ["-c", `safe.directory=${lessonsRepo.replaceAll("\\", "/")}`, "-C", lessonsRepo, "show", `${ref}:${path}`], { maxBuffer: 1 << 28 });
  if (r.status !== 0) throw new Error(`${path} at ${ref}: ${r.stderr}`);
  return r.stdout;
};
const sha = (bytes) => createHash("sha256").update(bytes).digest("hex");

const entries = readdirSync(join(registryRepo, "entries", "lessons")).filter((n) => n.endsWith(".json")).sort();
let n = 0;
for (const file of entries) {
  const entry = JSON.parse(read(registryRepo, "entries", "lessons", file));
  const m = entry.manifest.match(RAW);
  if (!m) throw new Error(`${file}: its manifest is not in biolang-lessons`);
  const ref = m[1] === "main" ? lessonsCommit : git(lessonsRepo, "rev-parse", m[1]), path = m[2], at = `lessons/${path}`;
  const manifestBytes = show(ref, `${at}/lesson.json`);
  if (sha(manifestBytes) !== entry.manifestSha256) throw new Error(`${file}: lesson.json at ${ref.slice(0, 7)} is not the version the registry lists`);
  const manifest = JSON.parse(manifestBytes.toString("utf8"));
  const to = join(notebooksFolder, entry.name), lesson = join(to, "lesson");
  rmSync(lesson, { recursive: true, force: true });
  const figures = git(lessonsRepo, "ls-tree", "-r", "--name-only", ref, `${at}/figures`).split("\n").filter(Boolean).map((f) => f.slice(at.length + 1));
  const files = [...new Set(["lesson.json", manifest.attribution ?? "ATTRIBUTION.md", manifest.sourceMap ?? "SOURCE_MAP.md", manifest.validation ?? "validation.json",
    ...(git(lessonsRepo, "ls-tree", "--name-only", ref, `${at}/README.md`) ? ["README.md"] : []), ...parts(manifest).map((p) => p.entry), ...figures])];
  for (const f of files) {
    mkdirSync(dirname(join(lesson, f)), { recursive: true });
    writeFileSync(join(lesson, f), show(ref, `${at}/${f}`));
  }
  const facts = {
    schema: 1, name: entry.name, topic: path.split("/")[0], version: entry.version, licence: entry.licence,
    source: { repository: "https://github.com/oriclabs/biolang-lessons", commit: ref, path: at },
    registry: { repository: "https://github.com/oriclabs/biolang-registry", commit: registryCommit, entry: `entries/lessons/${file}` },
    // Each copied file and its checksum: the check refuses a copy that was changed here.
    files: Object.fromEntries(files.sort().map((f) => [f, fileSha(lesson, f)])),
  };
  writeFileSync(join(to, "notebook.json"), `${JSON.stringify(facts, null, 2)}\n`);
  n++;
}
console.log(`${n} notebook lessons from biolang-lessons ${lessonsCommit.slice(0, 7)} and biolang-registry ${registryCommit.slice(0, 7)}`);
