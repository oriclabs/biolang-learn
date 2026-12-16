// The downloads of a lesson or tutorial: one for each language (and each reference tool), and one with them
// all, a folder each. A language's folder runs as it is: the program and its project files, a README with
// only its own steps, the program that gets the data (get_data), data/README.txt with the direct links for
// getting it by hand, and out/ when the program saves files there.

import { fetcher } from "./fetchers.mjs";
import { zip } from "./lib.mjs";

const base = (file) => file.split("/").at(-1);

/** The name a program is shown under: "Python", or "DESeq2 (R)" for a reference tool. */
export const programName = (p) => (p.tool ? `${p.tool} (${p.name})` : p.name);

const byHand = (d) => (d.archive
  ? `download ${d.url}\n    unpack ${d.archive.member} from it, and save that as ${d.path}`
  : `download ${d.url}\n    and save it as ${d.path}`);

/**
 * The files of one program's folder.
 * p: the program; code: its text; project: its project files; how: {needs, text, install, check} as Setup
 * shows it; out: whether it saves files in out/; facts: the lesson's or tutorial's facts.
 */
export function languageFiles({ p, code, project, how, out, facts, version, source, attribution }) {
  const files = { [base(p.file)]: code, ...project };
  const get = fetcher(p.file, facts.datasets);
  if (get) {
    Object.assign(files, get.files);
    // The lesson's .NET project would compile the fetcher's Program.cs as a second entry point. The line
    // changes nothing without a get_data folder, which is how every recorded run built it.
    const csproj = Object.keys(files).find((n) => n.endsWith(".csproj") && !n.startsWith("get_data/"));
    if (csproj) files[csproj] = files[csproj].replace("</Project>", "  <ItemGroup>\n    <Compile Remove=\"get_data/**\" />\n  </ItemGroup>\n</Project>");
    files["data/README.txt"] = `The data ${facts.title} reads goes in this folder.\n\nGet it with the program in the folder above this one:\n  ${get.build ? `${get.build}\n  ` : ""}${get.run}\nIt checks every file's SHA-256 and skips the ones already here.\n\nOr get each file by hand:\n${
      facts.datasets.map((d) => `  ${d.path}\n    ${byHand(d)}\n    SHA-256 ${d.sha256}\n    source: ${d.page}`).join("\n")}\n`;
  }
  if (out) files["out/README.txt"] = "The program saves its files here.\n";
  const plain = (s) => s.replace(/<[^>]+>/g, "").replaceAll("{version}", version);
  const steps = [
    `1. Install: ${how.needs}.`,
    ...(how.text ? [`   ${plain(how.text)}`] : []),
    ...(how.install ? plain(how.install).split("\n").map((l) => `     ${l}`) : []),
    ...(get ? [`2. Get the data (see data/README.txt):`, ...(get.build ? [`     ${get.build}`] : []), `     ${get.run}`] : []),
    `${get ? 3 : 2}. Run it: ${p.run}`,
  ];
  files["README.txt"] = `${facts.title}, in ${programName(p)}\n${facts.summary}\n\nOpen a terminal in this folder.\n\n${steps.join("\n")}\n${out ? "\nThe program saves its files in out/.\n" : ""}\n${source}\n`;
  files["ATTRIBUTION.md"] = attribution;
  return files;
}

/**
 * Every download of a page: `${name}-${id}.zip` for each program, and `${name}.zip` with them all.
 * folders: [{p, files}] from languageFiles. Gives [{file, bytes, p}] for the page, and the zips to write.
 */
export function packDownloads(name, folders) {
  const zips = {};
  const one = folders.map(({ p, files }) => {
    const file = `${name}-${p.id}.zip`;
    zips[file] = zip(`${name}-${p.id}`, files);
    return { file, bytes: zips[file].length, p };
  });
  const all = {};
  for (const { p, files } of folders) for (const [n, text] of Object.entries(files)) all[`${p.id}/${n}`] = text;
  zips[`${name}.zip`] = zip(name, all);
  return { one, all: { file: `${name}.zip`, bytes: zips[`${name}.zip`].length }, zips };
}
