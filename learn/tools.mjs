// How each language is made ready, run and asked its version: shared by the lesson runner and the tutorial runner.
import { spawnSync } from "node:child_process";
import { existsSync, mkdirSync, mkdtempSync, rmSync, writeFileSync } from "node:fs";
import { platform, tmpdir } from "node:os";
import { dirname, join } from "node:path";
import { fileURLToPath } from "node:url";
import { installCommands, read, shownCommand } from "./lib.mjs";

/** A program that is not installed, or a setting that is not given: the run is NOT_RUN, not failed. */
export class Missing extends Error {}

/**
 * The tools for one run. `env` is the environment the programs get; `version` the BioLang version of the packages
 * to install. Gives `command` (runs a program and gives its output), `how` (for each language: prepare, version)
 * and `shown` (the command a page shows, as it runs here).
 */
export function tools(env, version) {
const tool = (name, usual) => env[name] ?? usual;
const win = platform() === "win32", exe = win ? ".exe" : "";
function command(work, program, ...rest) {
  // npm is a script on Windows, as is FastQC when it is run from a .bat or .cmd file: scripts need a shell. Their
  // arguments here have no spaces.
  const script = win && (program === "npm" || /\.(bat|cmd)$/i.test(program));
  const ran = spawnSync(script && /\s/.test(program) ? `"${program}"` : program, rest, { cwd: work, env, encoding: "utf8", timeout: 7_200_000, maxBuffer: 1 << 28, shell: script });
  if (ran.error?.code === "ENOENT") throw new Missing(`${program} is not installed`);
  if (ran.error) throw ran.error;
  if (ran.status !== 0) throw new Error(`${program} ${rest.join(" ")}\n${ran.stdout}\n${ran.stderr}`.trim());
  return ran.stdout.replace(/\r\n/g, "\n").trim();
}
const need = (name, why) => { if (!env[name]) throw new Missing(`${name} is not set: ${why}`); return env[name]; };
const run = (work, argv) => command(work, ...argv);
/** Runs the install commands that the language's Setup shows, as shown; `extra` adds arguments to one of them. */
const install = (id, work, extra = () => []) => {
  for (const line of installCommands(id, version)) run(work, [...shownCommand(line, id, env, work, win), ...extra(line)]);
};
/** A small program, in a folder of its own, that asks the loaded library for the engine's version. */
const probe = (files, steps) => {
  const work = mkdtempSync(join(tmpdir(), "version-"));
  try {
    for (const [name, text] of Object.entries(files)) writeFileSync(join(work, name), text);
    let said = "";
    for (const s of steps) said = command(work, ...s(work));
    return said.trim().split(/\s+/).at(-1);
  } finally {
    rmSync(work, { recursive: true, force: true, maxRetries: 5, retryDelay: 200 });
  }
};
const C_PROBE = `cmake_minimum_required(VERSION 3.16)
project(probe C)
set(D "$ENV{BIOLANG_C_DIR}")
if(WIN32)
  set(library "\${D}/lib/biolang.dll")
  set(link "\${library}")
  if(MSVC)
    set(link "\${D}/lib/biolang.lib")
  endif()
elseif(APPLE)
  set(library "\${D}/lib/libbiolang.dylib")
  set(link "\${library}")
  set(CMAKE_BUILD_RPATH "@loader_path")
else()
  set(library "\${D}/lib/libbiolang.so")
  set(link "\${library}")
  set(CMAKE_BUILD_RPATH "$ORIGIN")
endif()
foreach(config "" _DEBUG _RELEASE _RELWITHDEBINFO _MINSIZEREL)
  set(CMAKE_RUNTIME_OUTPUT_DIRECTORY\${config} "\${CMAKE_BINARY_DIR}")
endforeach()
add_executable(probe probe.c)
target_include_directories(probe PRIVATE "\${D}/include")
target_link_libraries(probe PRIVATE \${link})
add_custom_command(TARGET probe POST_BUILD COMMAND \${CMAKE_COMMAND} -E copy_if_different "\${library}" "\${CMAKE_BINARY_DIR}")
`;
const python = (p, pkg) => ({ version: () => command(".", p, "-c", `import ${pkg}; print(${pkg}.__version__)`) });
const r = (p, pkg) => ({ version: () => command(".", p, "-e", `cat(as.character(packageVersion('${pkg}')))`) });
/**
 * How each language is made ready and asked its version. Every program runs with the command its page shows
 * (`run` in lesson.json), after the install commands of its Setup. For BioLang and the SDKs, the version is the
 * engine's, as the loaded library reports it; for the other tools, their package's.
 */
const how = {
  biolang: { version: () => command(".", tool("BIOLANG_CLI", "bl"), "--version") },
  python: { version: () => command(".", tool("PYTHON", "python"), "-c", "import biolang; print(biolang.version())") },
  r: { version: () => command(".", tool("RSCRIPT", "Rscript"), "-e", "cat(biolang::bl_version())") },
  javascript: {
    // A build that is not published comes as a .tgz, installed beside the package.json.
    prepare: (w) => install("javascript", w, (line) => (line === "npm install" ? ["--no-audit", "--no-fund", ...(env.BIOLANG_NPM ? [env.BIOLANG_NPM.replaceAll("\\", "/")] : [])] : [])),
    version: (w) => {
      writeFileSync(join(w, "version-probe.mjs"), 'import { BioLang } from "biolang";\nconst bl = await BioLang.create();\nconsole.log(bl.runtimeVersion() ?? "unknown");\n');
      return command(w, "node", "version-probe.mjs");
    },
  },
  dart: {
    prepare: (w) => {
      if (env.BIOLANG_DART) {
        writeFileSync(join(w, "pubspec_overrides.yaml"), `dependency_overrides:\n  biolang:\n    path: ${env.BIOLANG_DART}\n`);
        const library = need("BIOLANG_LIBRARY", "the library for the Dart package under test").replaceAll("\\", "/");
        writeFileSync(join(w, "pubspec.yaml"), `${read(w, "pubspec.yaml")}hooks:\n  user_defines:\n    biolang:\n      prebuilt: ${library}\n`);
      }
      install("dart", w);
    },
    version: (w) => {
      writeFileSync(join(w, "version_probe.dart"), "import 'package:biolang/biolang.dart';\n\nvoid main() => print(BioLang.open().version);\n");
      return command(w, tool("DART", "dart"), "run", "version_probe.dart").replace(/^(Running build hooks\.\.\.)+/, "");
    },
  },
  dotnet: {
    prepare: (w) => {
      // nuget.org, and a local build of the package when one is tested: no other feed of this computer's own settings,
      // which may ask for a sign-in (what the page's `dotnet new nugetconfig` advice is for).
      writeFileSync(join(w, "NuGet.config"), `<configuration><packageSources><clear />${env.BIOLANG_NUGET ? `<add key="local" value="${env.BIOLANG_NUGET}" />` : ""}<add key="nuget.org" value="https://api.nuget.org/v3/index.json" /></packageSources></configuration>`);
      install("dotnet", w);
    },
    // Its own project, beside the lesson's: one project cannot hold two programs.
    version: (w) => probe({
      "probe.csproj": read(w, "lesson.csproj"), "Program.cs": "System.Console.WriteLine(BioLang.Session.EngineVersion);\n",
      ...(existsSync(join(w, "NuGet.config")) && { "NuGet.config": read(w, "NuGet.config") }),
    }, [() => ["dotnet", "run"]]),
  },
  go: {
    prepare: (w) => {
      need("BIOLANG_LIBRARY", "the BioLang library file");
      if (env.BIOLANG_GO) command(w, "go", "mod", "edit", `-replace=github.com/oriclabs/biolang/sdk/go=${env.BIOLANG_GO}`);
      install("go", w);
    },
    version: (w) => {
      mkdirSync(join(w, "versionprobe"), { recursive: true });
      writeFileSync(join(w, "versionprobe", "main.go"), 'package main\n\nimport (\n\t"fmt"\n\t"os"\n\n\tbiolang "github.com/oriclabs/biolang/sdk/go"\n)\n\nfunc main() {\n\tlibrary, err := biolang.Open(os.Getenv("BIOLANG_LIBRARY"))\n\tif err != nil {\n\t\tpanic(err)\n\t}\n\tfmt.Println(library.Version())\n}\n');
      return command(w, "go", "run", "./versionprobe");
    },
  },
  c: {
    prepare: (w) => {
      need("BIOLANG_C_DIR", "the unpacked C library");
      // CMAKE_ARGS (separated by ";") picks the generator on this computer, such as "-G;MinGW Makefiles".
      install("c", w, (line) => (/^cmake -S/.test(line) && env.CMAKE_ARGS ? env.CMAKE_ARGS.split(";") : []));
    },
    version: () => probe({ "CMakeLists.txt": C_PROBE, "probe.c": '#include <stdio.h>\n#include "biolang.h"\nint main(void) { puts(bl_version()); return 0; }\n' }, [
      () => ["cmake", "-S", ".", "-B", "build", "-DCMAKE_BUILD_TYPE=Release", ...(env.CMAKE_ARGS ? env.CMAKE_ARGS.split(";") : [])],
      () => ["cmake", "--build", "build", "--config", "Release"],
      (w) => [join(w, "build", `probe${exe}`)],
    ]),
  },
  bioconductor: r(tool("DESEQ2_RSCRIPT", tool("RSCRIPT", "Rscript")), "DESeq2"),
  pydeseq2: python(tool("PYDESEQ2_PYTHON", "python"), "pydeseq2"),
  ggplot2: r(tool("RSCRIPT", "Rscript"), "ggplot2"),
  lme4: r(tool("RSCRIPT", "Rscript"), "lme4"),
  "edger-5": r(tool("EDGER5_RSCRIPT", tool("RSCRIPT", "Rscript")), "edgeR"),
  maftools: r(tool("MAFTOOLS_RSCRIPT", tool("RSCRIPT", "Rscript")), "maftools"),
  "high-dimensional": r(tool("RSCRIPT", "Rscript"), "glmnet"),
  "yeast-bioconductor": r(tool("RSCRIPT", "Rscript"), "limma"),
  dplyr: r(tool("RSCRIPT", "Rscript"), "dplyr"),
  "rio-dbi": r(tool("RSCRIPT", "Rscript"), "rio"),
  cleanepi: r(tool("RSCRIPT", "Rscript"), "cleanepi"),
  linelist: r(tool("RSCRIPT", "Rscript"), "linelist"),
  incidence2: r(tool("RSCRIPT", "Rscript"), "incidence2"),
  "base-r": r(tool("RSCRIPT", "Rscript"), "base"),
  readxl: r(tool("RSCRIPT", "Rscript"), "readxl"),
  lubridate: r(tool("RSCRIPT", "Rscript"), "lubridate"),
  "ggplot2-patchwork": r(tool("RSCRIPT", "Rscript"), "patchwork"),
  summarizedexperiment: r(tool("RSCRIPT", "Rscript"), "SummarizedExperiment"),
  tximeta: r(tool("RSCRIPT", "Rscript"), "tximeta"),
  "bioc-annotation": r(tool("RSCRIPT", "Rscript"), "hgu95av2.db"),
  "pydeseq2-design": python(tool("PYDESEQ2_PYTHON", "python"), "pydeseq2"),
  "bioconductor-design": r(tool("DESEQ2_RSCRIPT", tool("RSCRIPT", "Rscript")), "ExploreModelMatrix"),
  "pydeseq2-gsea": python(tool("PYDESEQ2_PYTHON", "python"), "pydeseq2"),
  "bioconductor-gsea": r(tool("DESEQ2_RSCRIPT", tool("RSCRIPT", "Rscript")), "clusterProfiler"),
  "pydeseq2-over": python(tool("PYDESEQ2_PYTHON", "python"), "pydeseq2"),
  "bioconductor-over": r(tool("DESEQ2_RSCRIPT", tool("RSCRIPT", "Rscript")), "clusterProfiler"),
  "pydeseq2-genesets": python(tool("PYDESEQ2_PYTHON", "python"), "pydeseq2"),
  "bioconductor-genesets": r(tool("DESEQ2_RSCRIPT", tool("RSCRIPT", "Rscript")), "clusterProfiler"),
  tidyverse: r(tool("RSCRIPT", "Rscript"), "dplyr"),
  "plain-python": { version: () => command(".", tool("PYTHON", "python"), "-c", "import platform; print(platform.python_version())") },
  pandas: python(tool("PYTHON", "python"), "pandas"),
  "pandas-rdata": python(tool("PYTHON", "python"), "rdata"),
  // The course's tools run in pinned images; the version is the library that reads what they write.
  "containers-r": r(tool("RSCRIPT", "Rscript"), "dplyr"),
  "containers-pandas": python(tool("PYTHON", "python"), "pandas"),
  "pandas-excel": python(tool("PYTHON", "python"), "openpyxl"),
  "numpy-scipy": python(tool("PYTHON", "python"), "scipy"),
  "pandas-scipy": python(tool("PYTHON", "python"), "scipy"),
  "pandas-scipy-rdata": python(tool("PYTHON", "python"), "rdata"),
  "pandas-statsmodels": python(tool("PYTHON", "python"), "statsmodels"),
  "pydeseq2-rdata": python(tool("PYDESEQ2_PYTHON", "python"), "pydeseq2"),
  "bioconductor-exploratory": r(tool("DESEQ2_RSCRIPT", tool("RSCRIPT", "Rscript")), "DESeq2"),
  "pydeseq2-glmpca": python(tool("PYDESEQ2_PYTHON", "python"), "pydeseq2"),
  "bioconductor-results": r(tool("DESEQ2_RSCRIPT", tool("RSCRIPT", "Rscript")), "apeglm"),
  "bioconductor-patterns": r(tool("DESEQ2_RSCRIPT", tool("RSCRIPT", "Rscript")), "DEGreport"),
  "bioconductor-identifiers": r(tool("RSCRIPT", "Rscript"), "rtracklayer"),
  "bioconductor-plotting": r(tool("DESEQ2_RSCRIPT", tool("RSCRIPT", "Rscript")), "apeglm"),
  "bioconductor-limma": r(tool("RSCRIPT", "Rscript"), "limma"),
  "bioconductor-annotating": r(tool("DESEQ2_RSCRIPT", tool("RSCRIPT", "Rscript")), "Gviz"),
  "bioconductor-batch": r(tool("DESEQ2_RSCRIPT", tool("RSCRIPT", "Rscript")), "RUVSeq"),
  "pydeseq2-plotting": python(tool("PYDESEQ2_PYTHON", "python"), "pydeseq2"),
  chippeakanno: r(tool("RSCRIPT", "Rscript"), "ChIPpeakAnno"),
  // The course's own tool, run by both references: their version is FastQC's ("FastQC v0.12.1").
  "fastqc-r": { version: () => command(".", tool("FASTQC", "fastqc"), "--version").replace(/^FastQC v/, "") },
  "fastqc-pandas": { version: () => command(".", tool("FASTQC", "fastqc"), "--version").replace(/^FastQC v/, "") },
  // Trimmomatic, then FastQC: their version is Trimmomatic's ("0.39").
  "trimmomatic-r": { version: () => command(".", tool("TRIMMOMATIC", "trimmomatic"), "-version") },
  "trimmomatic-pandas": { version: () => command(".", tool("TRIMMOMATIC", "trimmomatic"), "-version") },
  // bwa, samtools and bcftools run in pinned images; the version is the library that reads their files.
  "variant-calling-r": r(tool("RSCRIPT", "Rscript"), "Rsamtools"),
  "variant-calling-pandas": python(tool("PYTHON", "python"), "pandas"),
  // FastQC on the computer, the rest in pinned images: their version is FastQC's ("FastQC v0.12.1").
  "automation-r": { version: () => command(".", tool("FASTQC", "fastqc"), "--version").replace(/^FastQC v/, "") },
  "automation-pandas": { version: () => command(".", tool("FASTQC", "fastqc"), "--version").replace(/^FastQC v/, "") },
  matplotlib: python(tool("PYTHON", "python"), "matplotlib"),
  clusterprofiler: r(tool("RSCRIPT", "Rscript"), "clusterProfiler"),
  "pydeseq2-functions": python(tool("PYDESEQ2_PYTHON", "python"), "scipy"),
  streme: r(tool("RSCRIPT", "Rscript"), "ChIPseeker"),
  memelite: python(tool("PYTHON", "python"), "memelite"),
  "peak-homework-r": r(tool("RSCRIPT", "Rscript"), "DESeq2"),
  "pydeseq2-homework": python(tool("PYDESEQ2_PYTHON", "python"), "pydeseq2"),
  "peak-homework-2-r": r(tool("RSCRIPT", "Rscript"), "DiffBind"),
  "pydeseq2-homework-2": python(tool("PYDESEQ2_PYTHON", "python"), "pydeseq2"),
  gviz: r(tool("RSCRIPT", "Rscript"), "Gviz"),
  pybigtools: python(tool("PYTHON", "python"), "pybigtools"),
  diffbind: r(tool("RSCRIPT", "Rscript"), "DiffBind"),
  "pydeseq2-diffbind": python(tool("PYDESEQ2_PYTHON", "python"), "pydeseq2"),
  "singlecell-object": r(tool("SINGLECELL_RSCRIPT", tool("RSCRIPT", "Rscript")), "SingleCellExperiment"),
  "seurat": r(tool("SINGLECELL_RSCRIPT", tool("RSCRIPT", "Rscript")), "Seurat"),
  "scikit-learn": python(tool("SCANPY_PYTHON", tool("PYTHON", "python")), "sklearn"),
  "scanpy-counts": python(tool("SCANPY_PYTHON", tool("PYTHON", "python")), "scanpy"),
  "scanpy-variable": python(tool("SCANPY_PYTHON", tool("PYTHON", "python")), "skmisc"),
  "scvi": python(tool("SCVI_PYTHON", tool("SCANPY_PYTHON", tool("PYTHON", "python"))), "scvi"),
  "scanpy-object": python(tool("SCANPY_PYTHON", tool("PYTHON", "python")), "anndata"),
  "singlecell-qc": r(tool("SINGLECELL_RSCRIPT", tool("RSCRIPT", "Rscript")), "scrapper"),
  "scanpy-qc": python(tool("SCANPY_PYTHON", tool("PYTHON", "python")), "scanpy"),
  "singlecell-samples": r(tool("SINGLECELL_RSCRIPT", tool("RSCRIPT", "Rscript")), "edgeR"),
  "scanpy-samples": python(tool("SCANPY_PYTHON", tool("PYTHON", "python")), "pydeseq2"),
  "singlecell-large": r(tool("SINGLECELL_RSCRIPT", tool("RSCRIPT", "Rscript")), "HDF5Array"),
  "scanpy-large": python(tool("SCANPY_PYTHON", tool("PYTHON", "python")), "anndata"),
  "singlecell-atlas": r(tool("SINGLECELL_RSCRIPT", tool("RSCRIPT", "Rscript")), "cellNexus"),
  "scanpy-atlas": python(tool("SCANPY_PYTHON", tool("PYTHON", "python")), "anndata"),
  "singlecell-names": r(tool("SINGLECELL_RSCRIPT", tool("RSCRIPT", "Rscript")), "SingleR"),
  "scanpy-names": python(tool("SCANPY_PYTHON", tool("PYTHON", "python")), "scanpy"),
  "r-contrast": r(tool("RSCRIPT", "Rscript"), "contrast"),
  "rafalib-bioconductor": r(tool("RSCRIPT", "Rscript"), "sva"),
  rafalib: r(tool("RSCRIPT", "Rscript"), "rafalib"),
  chipseeker: r(tool("RSCRIPT", "Rscript"), "ChIPseeker"),
  "annotation-python": python(tool("PYTHON", "python"), "pandas"),
  biotoolx: { version: () => command(".", tool("BIOTOOLX_CLI", "biotoolx"), "--version") },
  originals: { version: () => command(".", tool("ORIGINALS", "samtools"), "--version").split("\n")[0].replace(/^samtools /, "") },
  bedtools: { version: () => command(".", tool("BEDTOOLS", "bedtools"), "--version").replace(/^bedtools v/, "") },
  genomicranges: r(tool("RSCRIPT", "Rscript"), "GenomicRanges"),
  bioframe: python(tool("BIOFRAME_PYTHON", tool("PYTHON", "python")), "bioframe"),
};
/** The command that runs a program: the one its page shows. */
let shown = (p, work) => shownCommand(p.run, p.id, env, work, win);

// The tests play bl, python and Rscript with learn/test-stand-in.mjs, given the rest of the command the page shows.
if (env.LEARN_TEST_STAND_IN) {
  for (const id of ["biolang", "python", "bioconductor"]) how[id] = { version: () => env.LEARN_TEST_VERSION ?? "test" };
  shown = (p, work) => {
    const [program, ...rest] = shownCommand(p.run, p.id, env, work, win);
    if (!existsSync(program)) throw new Missing(`${program} is not installed`);
    return [process.execPath, join(dirname(fileURLToPath(import.meta.url)), "test-stand-in.mjs"), ...rest];
  };
}
return { command, how, shown, tool, win };
}
