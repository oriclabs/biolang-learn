// Brings a run of biolang-samples' "Mobile apps" or "Web apps" workflow into the app lessons: for each app and system, its
// screen-<name>.png become apps/<app>/screens/<system>-<name>.png and its results.json apps/<app>/results/<system>.json,
// and the lesson's source commit becomes the one the run built, so the code links show the code that ran.
//
//   node learn/import-app-run.mjs <run id>         downloads the run's artifacts with gh
//   node learn/import-app-run.mjs --from <folder>  a folder of phone-<app>-<system>/ folders already downloaded,
//                                                   with --commit <sha> for the commit they were built from
import { execFileSync } from "node:child_process";
import { copyFileSync, existsSync, mkdirSync, mkdtempSync, readdirSync, writeFileSync } from "node:fs";
import { tmpdir } from "node:os";
import { join } from "node:path";
import { apps, artifactOf, systemsOf } from "./apps.mjs";
import { read } from "./lib.mjs";

const args = process.argv.slice(2), flag = (name) => (args.includes(name) ? args[args.indexOf(name) + 1] : undefined);
const repo = "oriclabs/biolang-samples";
let from = flag("--from"), commit = flag("--commit");
if (!from) {
  const run = args.find((a) => /^\d+$/.test(a));
  if (!run) throw new Error("usage: node learn/import-app-run.mjs <run id> | --from <folder> --commit <sha>");
  commit = JSON.parse(execFileSync("gh", ["run", "view", run, "-R", repo, "--json", "headSha"], { encoding: "utf8" })).headSha;
  from = mkdtempSync(join(tmpdir(), "app-run-"));
  execFileSync("gh", ["run", "download", run, "-R", repo, "-p", "phone-*", "-p", "web-*", "-D", from], { stdio: "inherit" });
}
if (!/^[0-9a-f]{40}$/.test(commit ?? "")) throw new Error("no whole commit for the run: give --commit <sha>");

for (const a of apps()) {
  let brought = 0;
  for (const [system] of systemsOf(a.facts)) {
    const dir = join(from, artifactOf(a.facts, system));
    if (!existsSync(dir)) { console.log(`apps/${a.name}: the run has no ${artifactOf(a.facts, system)}`); continue; }
    if (existsSync(join(dir, "results.json"))) {
      mkdirSync(join(a.folder, "results"), { recursive: true });
      copyFileSync(join(dir, "results.json"), join(a.folder, "results", `${system}.json`));
      brought++;
    }
    const shots = new Set(readdirSync(dir));
    for (const s of a.facts.screens) {
      if (!shots.has(`screen-${s.name}.png`)) { console.log(`apps/${a.name}: no picture of ${s.name} on ${system}`); continue; }
      mkdirSync(join(a.folder, "screens"), { recursive: true });
      copyFileSync(join(dir, `screen-${s.name}.png`), join(a.folder, "screens", `${system}-${s.name}.png`));
      brought++;
    }
  }
  if (brought) {
    const facts = JSON.parse(read(a.folder, "app.json"));
    facts.source.commit = commit;
    writeFileSync(join(a.folder, "app.json"), `${JSON.stringify(facts, null, 2)}\n`);
  }
  console.log(`apps/${a.name}: ${brought} files from the run, code at ${commit.slice(0, 7)}`);
}
console.log("Then: node learn/check.mjs");
