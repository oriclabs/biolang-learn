// The programs that get a lesson's or tutorial's data: one for each language, generated from its datasets, so
// they never drift from the page. Each downloads every file the lesson reads into data/, checks its SHA-256,
// and on any failure prints the direct link and where to save the file, then goes on with the rest.
//
// - A file already in data/ with the right checksum is left alone, so running it again is safe.
// - A download goes to <name>.part first and becomes <name> only once checked: an interrupted run leaves
//   nothing that looks finished.
// - An archive (zip, or tar or tar.gz with archive.format) is downloaded once for all the files the lesson takes from it, checked, unpacked into a
//   folder of its own, and each wanted member is checked before it is moved into data/.
//
// BioLang uses its own download, verify_checksum, unzip and untar. Python, R, JavaScript, Go and .NET use only their
// standard libraries, so they run before the SDK is installed, and the reference tools' readers use them too.
// Dart has neither SHA-256 nor unzip in its standard library, so it uses the BioLang Dart SDK; C has no HTTP
// at all, so it runs the BioLang fetcher's source through the C library.

/** The datasets as downloads: one per URL, with the files the lesson takes from it. */
export function downloads(datasets) {
  return [...Map.groupBy(datasets, (d) => d.url).values()].map((group) => ({
    url: group[0].url,
    page: group[0].page,
    archive: Boolean(group[0].archive),
    tar: /^tar/.test(group[0].archive?.format ?? ""),
    sha256: group[0].archive ? group[0].archive.sha256 : group[0].sha256,
    bytes: group[0].archive ? group[0].archive.bytes : group[0].bytes,
    files: group.map((d) => ({ path: d.path, sha256: d.sha256, member: d.archive?.member ?? "" })),
  }));
}

const json = (x) => JSON.stringify(x);
/** One line for data/ and one for each folder in it that a file goes to. */
const folders = (list, line) =>
  [...new Set(["data", ...list.flatMap((d) => d.files.map((f) => f.path.slice(0, f.path.lastIndexOf("/"))))])].map(line).join("\n");
const HEAD = "Gets the data this program reads into data/, checking each file's SHA-256.";
const plural = (list) => (list.length === 1 ? "file" : "files");

const biolang = (list) => `# ${HEAD}
# Run it from this folder: bl run get_data.bl. Running it again skips the files already here.
let downloads = ${json(list)}

let good = |path, sha| file_exists(path) && verify_checksum(path, sha)
let by_hand = |d, f| if d.archive {
  "  Get it by hand: download " + d.url + "\\n  unpack " + f.member + " from it, and save that as " + f.path
} else {
  "  Get it by hand: download " + d.url + "\\n  and save it as " + f.path
}

${folders(list, (f) => `mkdir("${f}")`)}
let failed = 0
for d in downloads {
  let missing = d.files |> filter(|f| !good(f.path, f.sha256))
  for f in d.files |> filter(|f| good(f.path, f.sha256)) {
    print("ok  " + f.path + " (already here)\\n")
  }
  if len(missing) > 0 {
    let part = if !d.archive { missing[0].path + ".part" } else if d.tar { "data/.download.tar" } else { "data/.download.zip" }
    let got = try_call(|| download(d.url, part))
    let checked = got.ok && verify_checksum(part, d.sha256)
    if !checked {
      if file_exists(part) { remove(part) }
      for f in missing {
        print("FAILED  " + f.path + ": " + (if got.ok { "the download's checksum is wrong" } else { str(got.error) }) + "\\n" + by_hand(d, f) + "\\n")
        failed = failed + 1
      }
    } else if !d.archive {
      if file_exists(missing[0].path) { remove(missing[0].path) }
      rename_file(part, missing[0].path)
      print("ok  " + missing[0].path + "\\n")
    } else {
      for f in missing {
        let unpacked = "data/.unpacked"
        if file_exists(unpacked) { remove_dir(unpacked, true) }
        let out = try_call(|| if d.tar { untar(part, unpacked, f.member) } else { unzip(part, unpacked, f.member) })
        let name = unpacked + "/" + basename(f.member)
        if out.ok && good(name, f.sha256) {
          if file_exists(f.path) { remove(f.path) }
          rename_file(name, f.path)
          print("ok  " + f.path + "\\n")
        } else {
          print("FAILED  " + f.path + ": not found in the archive, or its checksum is wrong\\n" + by_hand(d, f) + "\\n")
          failed = failed + 1
        }
        if file_exists(unpacked) { remove_dir(unpacked, true) }
      }
      remove(part)
    }
  }
}
if failed > 0 {
  print(str(failed) + " ${"file"}(s) could not be fetched; get them by hand as shown above.\\n")
  exit(1)
}
`;

const python = (list) => `"""${HEAD}

Run it from this folder: python get_data.py. Only Python's standard library is needed.
Running it again skips the files already here.
"""
import hashlib
import json
import os
import shutil
import sys
import tarfile
import urllib.request
import zipfile

DOWNLOADS = json.loads(r'''${json(list)}''')


def sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def good(path, sha):
    return os.path.isfile(path) and sha256(path) == sha


def by_hand(d, f):
    if d["archive"]:
        return f"  Get it by hand: download {d['url']}\\n  unpack {f['member']} from it, and save that as {f['path']}"
    return f"  Get it by hand: download {d['url']}\\n  and save it as {f['path']}"


${folders(list, (f) => `os.makedirs("${f}", exist_ok=True)`)}
failed = 0
for d in DOWNLOADS:
    missing = [f for f in d["files"] if not good(f["path"], f["sha256"])]
    for f in d["files"]:
        if f not in missing:
            print(f"ok  {f['path']} (already here)")
    if not missing:
        continue
    part = (("data/.download.tar" if d["tar"] else "data/.download.zip") if d["archive"]
            else missing[0]["path"] + ".part")
    try:
        request = urllib.request.Request(d["url"], headers={"User-Agent": "biolang-learn"})
        with urllib.request.urlopen(request) as answer, open(part, "wb") as out:
            shutil.copyfileobj(answer, out)
        problem = None if sha256(part) == d["sha256"] else "the download's checksum is wrong"
    except Exception as error:  # a network or disk error: say it, and go on with the rest
        problem = str(error)
    if problem:
        if os.path.exists(part):
            os.remove(part)
        for f in missing:
            print(f"FAILED  {f['path']}: {problem}\\n{by_hand(d, f)}")
            failed += 1
        continue
    if not d["archive"]:
        os.replace(part, missing[0]["path"])
        print(f"ok  {missing[0]['path']}")
        continue
    with (tarfile.open(part) if d["tar"] else zipfile.ZipFile(part)) as archive:
        for f in missing:
            try:
                member = archive.extractfile(f["member"]) if d["tar"] else archive.open(f["member"])
                if member is None:
                    raise ValueError("it is not a file in the archive")
                with member, open(f["path"] + ".part", "wb") as out:
                    shutil.copyfileobj(member, out)
                if sha256(f["path"] + ".part") != f["sha256"]:
                    raise ValueError("its checksum is wrong")
                os.replace(f["path"] + ".part", f["path"])
                print(f"ok  {f['path']}")
            except Exception as error:
                if os.path.exists(f["path"] + ".part"):
                    os.remove(f["path"] + ".part")
                print(f"FAILED  {f['path']}: {error}\\n{by_hand(d, f)}")
                failed += 1
    os.remove(part)
if failed:
    sys.exit(f"{failed} file(s) could not be fetched; get them by hand as shown above.")
`;

const rString = (s) => JSON.stringify(s);
const rList = (list) => `list(\n${list.map((d) => `  list(url = ${rString(d.url)}, archive = ${d.archive ? "TRUE" : "FALSE"}, tar = ${d.tar ? "TRUE" : "FALSE"}, sha256 = ${rString(d.sha256)}, files = list(\n${
  d.files.map((f) => `    list(path = ${rString(f.path)}, sha256 = ${rString(f.sha256)}, member = ${rString(f.member)})`).join(",\n")}))`).join(",\n")}\n)`;

const r = (list) => `# ${HEAD}
# Run it from this folder: Rscript get_data.R. Only base R is needed (R 4.5 or later checks the
# checksums itself; an older R says it could not). Running it again skips the files already here.
downloads <- ${rList(list)}

checksum <- function(path) {
  if (exists("sha256sum", envir = asNamespace("tools"))) unname(tools::sha256sum(path)) else NA
}
good <- function(path, sha) file.exists(path) && identical(checksum(path), sha)
# A file that is already there with the wrong contents is removed first: on Windows file.rename does not replace
# one, it only warns and returns FALSE. If renaming fails (another drive), the file is copied.
place <- function(from, to) {
  unlink(to)
  if (!file.rename(from, to) && !(file.copy(from, to, overwrite = TRUE) && file.remove(from))) stop("cannot save ", to)
}
by_hand <- function(d, f) {
  if (d$archive) sprintf("  Get it by hand: download %s\\n  unpack %s from it, and save that as %s", d$url, f$member, f$path)
  else sprintf("  Get it by hand: download %s\\n  and save it as %s", d$url, f$path)
}
if (!exists("sha256sum", envir = asNamespace("tools"))) {
  message("note: this R has no tools::sha256sum (R 4.5 or later), so the files are fetched but not checked.")
  good <- function(path, sha) file.exists(path)
  checksum <- function(path) NA
}

options(timeout = max(600, getOption("timeout")))
${folders(list, (f) => `dir.create("${f}", showWarnings = FALSE)`)}
failed <- 0
for (d in downloads) {
  here <- vapply(d$files, function(f) good(f$path, f$sha256), logical(1))
  for (f in d$files[here]) cat(sprintf("ok  %s (already here)\\n", f$path))
  missing <- d$files[!here]
  if (length(missing) == 0) next
  part <- if (!d$archive) paste0(missing[[1]]$path, ".part") else if (d$tar) "data/.download.tar" else "data/.download.zip"
  problem <- tryCatch({
    download.file(d$url, part, mode = "wb", quiet = TRUE)
    sum <- checksum(part)
    if (!is.na(sum) && !identical(sum, d$sha256)) "the download's checksum is wrong" else NULL
  }, error = function(e) conditionMessage(e), warning = function(w) conditionMessage(w))
  if (!is.null(problem)) {
    unlink(part)
    for (f in missing) cat(sprintf("FAILED  %s: %s\\n%s\\n", f$path, problem, by_hand(d, f)))
    failed <- failed + length(missing)
    next
  }
  if (!d$archive) {
    place(part, missing[[1]]$path)
    cat(sprintf("ok  %s\\n", missing[[1]]$path))
    next
  }
  for (f in missing) {
    unpacked <- file.path("data", ".unpacked")
    unlink(unpacked, recursive = TRUE)
    # untar keeps the member's folders; unzip is told to drop them.
    taken <- tryCatch(if (d$tar) {
      if (utils::untar(part, files = f$member, exdir = unpacked, tar = "internal") == 0) f$member else character()
    } else utils::unzip(part, files = f$member, exdir = unpacked, junkpaths = TRUE), error = function(e) character())
    name <- file.path(unpacked, if (d$tar) f$member else basename(f$member))
    sum <- if (file.exists(name)) checksum(name) else ""
    if (length(taken) == 1 && (is.na(sum) || identical(sum, f$sha256))) {
      place(name, f$path)
      cat(sprintf("ok  %s\\n", f$path))
    } else {
      cat(sprintf("FAILED  %s: not found in the archive, or its checksum is wrong\\n%s\\n", f$path, by_hand(d, f)))
      failed <- failed + 1
    }
    unlink(unpacked, recursive = TRUE)
  }
  unlink(part)
}
if (failed > 0) {
  message(sprintf("%d file(s) could not be fetched; get them by hand as shown above.", failed))
  quit(status = 1)
}
`;

const javascript = (list) => `// ${HEAD}
// Run it from this folder: node get_data.mjs. It needs Node.js 18 or later and nothing else,
// so it runs before npm install. Running it again skips the files already here.
import { createHash } from "node:crypto";
import { existsSync, mkdirSync, readFileSync, renameSync, rmSync, writeFileSync } from "node:fs";
import { gunzipSync, inflateRawSync } from "node:zlib";

const downloads = ${JSON.stringify(list, null, 2)};

const sha256 = (bytes) => createHash("sha256").update(bytes).digest("hex");
const good = (path, sha) => existsSync(path) && sha256(readFileSync(path)) === sha;
const byHand = (d, f) => d.archive
  ? \`  Get it by hand: download \${d.url}\\n  unpack \${f.member} from it, and save that as \${f.path}\`
  : \`  Get it by hand: download \${d.url}\\n  and save it as \${f.path}\`;

/** One member of a zip archive, by its central directory. */
function unzipMember(zip, member) {
  const end = zip.lastIndexOf(Buffer.from([0x50, 0x4b, 0x05, 0x06]));
  if (end < 0) throw new Error("not a zip archive");
  let at = zip.readUInt32LE(end + 16);
  for (let n = zip.readUInt16LE(end + 10); n > 0; n -= 1) {
    const method = zip.readUInt16LE(at + 10), packed = zip.readUInt32LE(at + 20);
    const nameLength = zip.readUInt16LE(at + 28), extra = zip.readUInt16LE(at + 30), comment = zip.readUInt16LE(at + 32);
    const local = zip.readUInt32LE(at + 42), name = zip.toString("utf8", at + 46, at + 46 + nameLength);
    if (name === member) {
      const start = local + 30 + zip.readUInt16LE(local + 26) + zip.readUInt16LE(local + 28);
      const data = zip.subarray(start, start + packed);
      if (method === 0) return Buffer.from(data);
      if (method === 8) return inflateRawSync(data);
      throw new Error(\`compression method \${method} is not supported\`);
    }
    at += 46 + nameLength + extra + comment;
  }
  throw new Error("not found in the archive");
}

/** One ordinary file of a tar archive, packed by gzip or not. */
function untarMember(packed, member) {
  const tar = packed[0] === 0x1f && packed[1] === 0x8b ? gunzipSync(packed) : packed;
  const text = (at, length) => tar.toString("utf8", at, at + length).replace(/\\0[\\s\\S]*$/, "");
  let longName = null;
  for (let at = 0; at + 512 <= tar.length;) {
    if (tar.subarray(at, at + 512).every((b) => b === 0)) break;
    const size = parseInt(text(at + 124, 12).trim() || "0", 8), type = String.fromCharCode(tar[at + 156] || 0x30);
    const prefix = text(at + 345, 155), name = longName ?? (prefix ? \`\${prefix}/\${text(at, 100)}\` : text(at, 100));
    const start = at + 512;
    longName = null;
    if (type === "L") longName = tar.toString("utf8", start, start + size).replace(/\\0[\\s\\S]*$/, "");
    else if (type === "0" && name === member) return Buffer.from(tar.subarray(start, start + size));
    at = start + Math.ceil(size / 512) * 512;
  }
  throw new Error("not found in the archive");
}

${folders(list, (f) => `mkdirSync("${f}", { recursive: true });`)}
let failed = 0;
for (const d of downloads) {
  const missing = d.files.filter((f) => !good(f.path, f.sha256));
  for (const f of d.files) if (!missing.includes(f)) console.log(\`ok  \${f.path} (already here)\`);
  if (!missing.length) continue;
  let bytes;
  try {
    const answer = await fetch(d.url, { headers: { "User-Agent": "biolang-learn" } });
    if (!answer.ok) throw new Error(\`HTTP \${answer.status}\`);
    bytes = Buffer.from(await answer.arrayBuffer());
    if (sha256(bytes) !== d.sha256) throw new Error("the download's checksum is wrong");
  } catch (error) {
    for (const f of missing) console.log(\`FAILED  \${f.path}: \${error.message}\\n\${byHand(d, f)}\`);
    failed += missing.length;
    continue;
  }
  for (const f of missing) {
    try {
      const content = !d.archive ? bytes : d.tar ? untarMember(bytes, f.member) : unzipMember(bytes, f.member);
      if (sha256(content) !== f.sha256) throw new Error("its checksum is wrong");
      writeFileSync(\`\${f.path}.part\`, content);
      renameSync(\`\${f.path}.part\`, f.path);
      console.log(\`ok  \${f.path}\`);
    } catch (error) {
      rmSync(\`\${f.path}.part\`, { force: true });
      console.log(\`FAILED  \${f.path}: \${error.message}\\n\${byHand(d, f)}\`);
      failed += 1;
    }
  }
}
if (failed) {
  console.error(\`\${failed} file(s) could not be fetched; get them by hand as shown above.\`);
  process.exit(1);
}
`;

const goString = (s) => JSON.stringify(s);
const go = (list) => `// ${HEAD}
// Run it from the lesson's folder: go run ./get_data. Only Go's standard library is needed.
// Running it again skips the files already here.
package main

import (
	"archive/tar"
	"archive/zip"
	"bytes"
	"compress/gzip"
	"crypto/sha256"
	"encoding/hex"
	"fmt"
	"io"
	"net/http"
	"os"
)

type file struct{ path, sha256, member string }

type source struct {
	url, sha256      string
	archive, tarball bool
	files            []file
}

var downloads = []source{
${list.map((d) => `	{url: ${goString(d.url)}, sha256: ${goString(d.sha256)}, archive: ${d.archive}, tarball: ${d.tar}, files: []file{
${d.files.map((f) => `		{path: ${goString(f.path)}, sha256: ${goString(f.sha256)}, member: ${goString(f.member)}},`).join("\n")}
	}},`).join("\n")}
}

func digest(b []byte) string { sum := sha256.Sum256(b); return hex.EncodeToString(sum[:]) }

func good(path, sha string) bool {
	b, err := os.ReadFile(path)
	return err == nil && digest(b) == sha
}

func byHand(d source, f file) string {
	if d.archive {
		return fmt.Sprintf("  Get it by hand: download %s\\n  unpack %s from it, and save that as %s", d.url, f.member, f.path)
	}
	return fmt.Sprintf("  Get it by hand: download %s\\n  and save it as %s", d.url, f.path)
}

func fetch(url string) ([]byte, error) {
	request, err := http.NewRequest("GET", url, nil)
	if err != nil {
		return nil, err
	}
	request.Header.Set("User-Agent", "biolang-learn")
	answer, err := http.DefaultClient.Do(request)
	if err != nil {
		return nil, err
	}
	defer answer.Body.Close()
	if answer.StatusCode != http.StatusOK {
		return nil, fmt.Errorf("HTTP %d", answer.StatusCode)
	}
	return io.ReadAll(answer.Body)
}

func member(archive []byte, name string) ([]byte, error) {
	reader, err := zip.NewReader(bytes.NewReader(archive), int64(len(archive)))
	if err != nil {
		return nil, err
	}
	for _, f := range reader.File {
		if f.Name == name {
			opened, err := f.Open()
			if err != nil {
				return nil, err
			}
			defer opened.Close()
			return io.ReadAll(opened)
		}
	}
	return nil, fmt.Errorf("not found in the archive")
}

func untarMember(archive []byte, name string) ([]byte, error) {
	var unpacked io.Reader = bytes.NewReader(archive)
	if bytes.HasPrefix(archive, []byte{0x1f, 0x8b}) {
		var err error
		if unpacked, err = gzip.NewReader(unpacked); err != nil {
			return nil, err
		}
	}
	reader := tar.NewReader(unpacked)
	for {
		header, err := reader.Next()
		if err == io.EOF {
			break
		}
		if err != nil {
			return nil, err
		}
		if (header.Typeflag == tar.TypeReg || header.Typeflag == 0) && header.Name == name {
			return io.ReadAll(reader)
		}
	}
	return nil, fmt.Errorf("not found in the archive")
}

func main() {
${folders(list, (f) => `	if err := os.MkdirAll("${f}", 0o755); err != nil {
		fmt.Println("FAILED  cannot make the folder ${f}:", err)
		os.Exit(1)
	}`)}
	failed := 0
	for _, d := range downloads {
		var missing []file
		for _, f := range d.files {
			if good(f.path, f.sha256) {
				fmt.Printf("ok  %s (already here)\\n", f.path)
			} else {
				missing = append(missing, f)
			}
		}
		if len(missing) == 0 {
			continue
		}
		body, err := fetch(d.url)
		if err == nil && digest(body) != d.sha256 {
			err = fmt.Errorf("the download's checksum is wrong")
		}
		if err != nil {
			for _, f := range missing {
				fmt.Printf("FAILED  %s: %v\\n%s\\n", f.path, err, byHand(d, f))
			}
			failed += len(missing)
			continue
		}
		for _, f := range missing {
			content := body
			if d.archive && d.tarball {
				content, err = untarMember(body, f.member)
			} else if d.archive {
				content, err = member(body, f.member)
			}
			if err == nil && digest(content) != f.sha256 {
				err = fmt.Errorf("its checksum is wrong")
			}
			if err == nil {
				if err = os.WriteFile(f.path+".part", content, 0o644); err == nil {
					err = os.Rename(f.path+".part", f.path)
				}
			}
			if err != nil {
				os.Remove(f.path + ".part")
				fmt.Printf("FAILED  %s: %v\\n%s\\n", f.path, err, byHand(d, f))
				failed++
				continue
			}
			fmt.Printf("ok  %s\\n", f.path)
		}
	}
	if failed > 0 {
		fmt.Fprintf(os.Stderr, "%d file(s) could not be fetched; get them by hand as shown above.\\n", failed)
		os.Exit(1)
	}
}
`;

const csString = (s) => JSON.stringify(s);
const dotnet = (list) => `// ${HEAD}
// Run it from the lesson's folder: dotnet run --project get_data. Only .NET's own library is needed.
// Running it again skips the files already here.
using System.Formats.Tar;
using System.IO.Compression;
using System.Security.Cryptography;

var downloads = new Source[]
{
${list.map((d) => `    new(${csString(d.url)}, ${csString(d.sha256)}, ${d.archive ? "true" : "false"}, ${d.tar ? "true" : "false"}, new File[]
    {
${d.files.map((f) => `        new(${csString(f.path)}, ${csString(f.sha256)}, ${csString(f.member)}),`).join("\n")}
    }),`).join("\n")}
};

static string Digest(byte[] bytes) => Convert.ToHexString(SHA256.HashData(bytes)).ToLowerInvariant();
static bool Good(string path, string sha) => System.IO.File.Exists(path) && Digest(System.IO.File.ReadAllBytes(path)) == sha;
static string ByHand(Source d, File f) => d.Archive
    ? $"  Get it by hand: download {d.Url}\\n  unpack {f.Member} from it, and save that as {f.Path}"
    : $"  Get it by hand: download {d.Url}\\n  and save it as {f.Path}";

${folders(list, (f) => `Directory.CreateDirectory("${f}");`)}
using var http = new HttpClient { Timeout = TimeSpan.FromMinutes(30) };
http.DefaultRequestHeaders.UserAgent.ParseAdd("biolang-learn");
var failed = 0;
foreach (var d in downloads)
{
    var missing = d.Files.Where(f => !Good(f.Path, f.Sha256)).ToList();
    foreach (var f in d.Files.Except(missing)) Console.WriteLine($"ok  {f.Path} (already here)");
    if (missing.Count == 0) continue;
    byte[] body;
    try
    {
        body = await http.GetByteArrayAsync(d.Url);
        if (Digest(body) != d.Sha256) throw new InvalidDataException("the download's checksum is wrong");
    }
    catch (Exception error)
    {
        foreach (var f in missing) Console.WriteLine($"FAILED  {f.Path}: {error.Message}\\n{ByHand(d, f)}");
        failed += missing.Count;
        continue;
    }
    foreach (var f in missing)
    {
        try
        {
            var content = body;
            if (d.Archive && d.Tar)
            {
                using Stream unpacked = body is [0x1f, 0x8b, ..] ? new GZipStream(new MemoryStream(body), CompressionMode.Decompress) : new MemoryStream(body);
                using var tar = new TarReader(unpacked);
                byte[]? found = null;
                for (var entry = tar.GetNextEntry(); entry is not null && found is null; entry = tar.GetNextEntry())
                {
                    if (entry.Name != f.Member || entry.DataStream is null) continue;
                    if (entry.EntryType != TarEntryType.RegularFile && entry.EntryType != TarEntryType.V7RegularFile) continue;
                    using var copy = new MemoryStream();
                    entry.DataStream.CopyTo(copy);
                    found = copy.ToArray();
                }
                content = found ?? throw new InvalidDataException("not found in the archive");
            }
            else if (d.Archive)
            {
                using var zip = new ZipArchive(new MemoryStream(body));
                var entry = zip.GetEntry(f.Member) ?? throw new InvalidDataException("not found in the archive");
                using var stream = entry.Open();
                using var copy = new MemoryStream();
                stream.CopyTo(copy);
                content = copy.ToArray();
            }
            if (Digest(content) != f.Sha256) throw new InvalidDataException("its checksum is wrong");
            System.IO.File.WriteAllBytes(f.Path + ".part", content);
            System.IO.File.Move(f.Path + ".part", f.Path, overwrite: true);
            Console.WriteLine($"ok  {f.Path}");
        }
        catch (Exception error)
        {
            System.IO.File.Delete(f.Path + ".part");
            Console.WriteLine($"FAILED  {f.Path}: {error.Message}\\n{ByHand(d, f)}");
            failed++;
        }
    }
}
if (failed > 0)
{
    Console.Error.WriteLine($"{failed} file(s) could not be fetched; get them by hand as shown above.");
    return 1;
}
return 0;

record File(string Path, string Sha256, string Member);
record Source(string Url, string Sha256, bool Archive, bool Tar, File[] Files);
`;

const dotnetProject = `<Project Sdk="Microsoft.NET.Sdk">
  <!-- Gets the lesson's data. Run from the lesson's folder: dotnet run, with the project get_data. -->
  <PropertyGroup>
    <OutputType>Exe</OutputType>
    <TargetFramework>net8.0</TargetFramework>
    <RollForward>Major</RollForward>
    <ImplicitUsings>enable</ImplicitUsings>
    <Nullable>enable</Nullable>
  </PropertyGroup>
</Project>
`;

const dart = (list) => `// ${HEAD}
// Run it from this folder, after dart pub get: dart run get_data.dart. Dart's own library has no SHA-256 or
// unzip, so this uses BioLang's download, verify_checksum, unzip and untar. Running it again skips the files already here.
import 'dart:io';

import 'package:biolang/biolang.dart';

const downloads = ${JSON.stringify(list, null, 2).replaceAll("$", "\\$")};

void main() {
  final bl = BioLang.open().session();
  bool good(String path, String sha) => File(path).existsSync() && bl.verifyChecksum(path, sha);
  String byHand(Map d, Map f) => d['archive'] == true
      ? '  Get it by hand: download \${d['url']}\\n  unpack \${f['member']} from it, and save that as \${f['path']}'
      : '  Get it by hand: download \${d['url']}\\n  and save it as \${f['path']}';

${folders(list, (f) => `  Directory('${f}').createSync(recursive: true);`)}
  var failed = 0;
  for (final d in downloads) {
    final files = (d['files'] as List).cast<Map>();
    final missing = files.where((f) => !good(f['path'] as String, f['sha256'] as String)).toList();
    for (final f in files.where((f) => !missing.contains(f))) print('ok  \${f['path']} (already here)');
    if (missing.isEmpty) continue;
    final part = d['archive'] != true
        ? '\${missing.first['path']}.part'
        : d['tar'] == true ? 'data/.download.tar' : 'data/.download.zip';
    String? problem;
    try {
      bl.download(d['url'], part);
      if (!bl.verifyChecksum(part, d['sha256'])) problem = "the download's checksum is wrong";
    } catch (error) {
      problem = '\$error';
    }
    if (problem != null) {
      if (File(part).existsSync()) File(part).deleteSync();
      for (final f in missing) print('FAILED  \${f['path']}: \$problem\\n\${byHand(d, f)}');
      failed += missing.length;
      continue;
    }
    if (d['archive'] != true) {
      File(part).renameSync(missing.first['path'] as String);
      print('ok  \${missing.first['path']}');
      continue;
    }
    for (final f in missing) {
      final unpacked = Directory('data/.unpacked');
      if (unpacked.existsSync()) unpacked.deleteSync(recursive: true);
      final name = '\${unpacked.path}/\${(f['member'] as String).split('/').last}';
      try {
        if (d['tar'] == true) {
          bl.untar(part, unpacked.path, f['member']);
        } else {
          bl.unzip(part, unpacked.path, f['member']);
        }
      } catch (_) {/* reported below */}
      if (good(name, f['sha256'] as String)) {
        File(name).renameSync(f['path'] as String);
        print('ok  \${f['path']}');
      } else {
        print('FAILED  \${f['path']}: not found in the archive, or its checksum is wrong\\n\${byHand(d, f)}');
        failed++;
      }
      if (unpacked.existsSync()) unpacked.deleteSync(recursive: true);
    }
    File(part).deleteSync();
  }
  if (failed > 0) {
    stderr.writeln('\$failed file(s) could not be fetched; get them by hand as shown above.');
    exit(1);
  }
}
`;

const cString = (text) => text.split("\n").map((line) => `    "${line.replaceAll("\\", "\\\\").replaceAll('"', '\\"')}\\n"`).join("\n");
const c = (list) => `/*
 * ${HEAD}
 * C's standard library has no HTTP, SHA-256 or unzip, so this runs the BioLang fetcher (get_data.bl, the
 * same program) through the BioLang C library, rather than spelling each step out as calls.
 * Build it from the lesson's folder: cmake -S get_data -B get_data/build, then cmake --build get_data/build;
 * run it from the lesson's folder: ./get_data (get_data.exe on Windows). It skips the files already here.
 */
#include <stdio.h>
#include <string.h>

#include "biolang.h"

static const char *fetcher =
${cString(biolang(list))};

static void show(void *context, const char *text) {
    (void)context;
    fputs(text, stdout);
    fflush(stdout);
}

int main(void) {
    uint64_t session = bl_session_open();
    if (!session) {
        fprintf(stderr, "could not start BioLang\\n");
        return 1;
    }
    bl_session_set_output(session, show, NULL);
    char *result = bl_eval(session, fetcher);
    /* The result is {"ok": true, ...} or {"ok": false, "error": ...}. */
    int ok = result && (strstr(result, "\\"ok\\":true") || strstr(result, "\\"ok\\": true"));
    if (!ok && result) fprintf(stderr, "%s\\n", result);
    bl_string_free(result);
    bl_session_close(session);
    return ok ? 0 : 1;
}
`;

const cProject = `# Builds get_data.c: run from the lesson's folder, cmake -S get_data -B get_data/build and
# cmake --build get_data/build. BIOLANG_C_DIR is the unpacked C library, as for the lesson.
cmake_minimum_required(VERSION 3.16)
project(get_data C)
set(CMAKE_C_STANDARD 99)
set(BIOLANG_C_DIR "$ENV{BIOLANG_C_DIR}" CACHE PATH "the unpacked biolang-c-<platform> folder")
if(NOT EXISTS "\${BIOLANG_C_DIR}/include/biolang.h")
  message(FATAL_ERROR "set BIOLANG_C_DIR to the unpacked biolang-c-<platform> folder")
endif()
if(WIN32)
  set(library "\${BIOLANG_C_DIR}/lib/biolang.dll")
  set(link "\${library}")
  if(MSVC)
    set(link "\${BIOLANG_C_DIR}/lib/biolang.lib")
  endif()
elseif(APPLE)
  set(library "\${BIOLANG_C_DIR}/lib/libbiolang.dylib")
  set(link "\${library}")
  set(CMAKE_BUILD_RPATH "@loader_path")
else()
  set(library "\${BIOLANG_C_DIR}/lib/libbiolang.so")
  set(link "\${library}")
  set(CMAKE_BUILD_RPATH "$ORIGIN")
endif()
# The program lands in the lesson's folder, beside the data/ folder it fills.
foreach(config "" _DEBUG _RELEASE _RELWITHDEBINFO _MINSIZEREL)
  set(CMAKE_RUNTIME_OUTPUT_DIRECTORY\${config} "\${CMAKE_SOURCE_DIR}/..")
endforeach()
add_executable(get_data get_data.c)
target_include_directories(get_data PRIVATE "\${BIOLANG_C_DIR}/include")
target_link_libraries(get_data PRIVATE \${link})
if(MSVC)
  target_compile_definitions(get_data PRIVATE _CRT_SECURE_NO_WARNINGS)
endif()
add_custom_command(TARGET get_data POST_BUILD
  COMMAND \${CMAKE_COMMAND} -E copy_if_different "\${library}" "\${CMAKE_SOURCE_DIR}/..")
`;

/**
 * The fetcher for a program, by the language its file is in: its files (name to text), the command that runs
 * it from the lesson's folder, and how it is built first, if it is. Empty when the lesson reads no data.
 */
export function fetcher(file, datasets) {
  const list = downloads(datasets);
  if (!list.length) return null;
  const ext = file.slice(file.lastIndexOf(".") + 1);
  switch (ext) {
    case "bl": return { files: { "get_data.bl": biolang(list) }, run: "bl run get_data.bl" };
    case "py": return { files: { "get_data.py": python(list) }, run: "python get_data.py" };
    case "R": return { files: { "get_data.R": r(list) }, run: "Rscript get_data.R" };
    case "mjs": return { files: { "get_data.mjs": javascript(list) }, run: "node get_data.mjs" };
    case "go": return { files: { "get_data/main.go": go(list) }, run: "go run ./get_data" };
    case "cs": return { files: { "get_data/get_data.csproj": dotnetProject, "get_data/Program.cs": dotnet(list) }, run: "dotnet run --project get_data" };
    case "dart": return { files: { "get_data.dart": dart(list) }, run: "dart run get_data.dart" };
    case "c": return { files: { "get_data/CMakeLists.txt": cProject, "get_data/get_data.c": c(list) }, build: "cmake -S get_data -B get_data/build && cmake --build get_data/build", run: "./get_data" };
    default: return null;
  }
}

export const fetcherSummary = (datasets) => `${downloads(datasets).length} download${downloads(datasets).length === 1 ? "" : "s"} for ${datasets.length} ${plural(datasets)}`;
