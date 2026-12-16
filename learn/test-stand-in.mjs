// For learn/test.mjs: plays bl, python and Rscript. Runs the last file its command line names, as JavaScript,
// so a test sees which command the runner gave.
import { readFileSync } from "node:fs";
import { runInThisContext } from "node:vm";

runInThisContext(readFileSync(process.argv.at(-1), "utf8"));
