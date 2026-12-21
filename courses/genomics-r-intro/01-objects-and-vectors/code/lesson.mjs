// Objects, types and vectors: the first steps of the course, in JavaScript with BioLang.
// No data file: every value is typed in, as the course does.
import { BioLang } from "biolang";

const bl = await BioLang.create();

// Create objects.
// `let` gives a value a name. The course writes `first_value <- 1`.
let first_value = 1;
let human_chr_number = 23;
let gene_name = "pten";
let ensemble_url = "ftp://ftp.ensemblgenomes.org/pub/bacteria/release-39/fasta/bacteria_5_collection/escherichia_coli_b_str_rel606/";
let human_diploid_chr_num = 2 * human_chr_number;
console.log(`human_diploid_chr_num ${human_diploid_chr_num}`);
// A name can be given a new value; the old one is gone.
gene_name = "tp53";
console.log(`gene_name ${gene_name}`);

// Find the type of an object.
// BioLang's typeof() names the type each value has once it is in BioLang.
const chromosome_name = "chr02";
const od_600_value = 0.47;
const chr_position = "1001701";
const spock = true;
console.log(`types ${bl.typeof(chromosome_name)} ${bl.typeof(od_600_value)} ${bl.typeof(chr_position)} ${bl.typeof(spock)}`);

// Do arithmetic.
const golden = (1 + (5 ** 0.5)) / 2;
console.log(`golden ratio ${golden.toFixed(6)}`);
console.log(`human_chr_number times 2 ${human_chr_number * 2}`);
console.log(`rounded ${Math.round(((1 + Math.sqrt(5)) / 2) * 1000) / 1000}`);

// Make vectors.
// R's vector is a JavaScript array: [ ... ] instead of c( ... ).
let snp_genes = ["OXTR", "ACTN3", "AR", "OPRM1"];
console.log(`snp_genes ${snp_genes.length}: ${snp_genes.join(" ")}`);
let snps = ["rs53576", "rs1815739", "rs6152", "rs1799971"];
let snp_chromosomes = ["3", "11", "X", "6"];
let snp_positions = [8762685, 66560624, 67545785, 154039662];

// Pick values by their position.
// JavaScript counts from 0, R from 1: R's snps[3] is snps[2] here.
console.log(`third ${snps[2]}`);
console.log(`first to third ${snps.slice(0, 3).join(" ")}`);
console.log(`first, third and fourth ${[0, 2, 3].map((i) => snps[i]).join(" ")}`);

// Add and remove values.
snp_genes = [...snp_genes, "CYP1A1", "APOA5"];
console.log(`added ${snp_genes.join(" ")}`);
// R's snp_genes[-6] leaves out the sixth value.
snp_genes = snp_genes.slice(0, 5);
console.log(`removed ${snp_genes.join(" ")}`);
// R fills the gap with NA when it puts a value at position 7: JavaScript's missing value is null.
snp_genes = [...snp_genes, null, "APOA5"];
const na = (xs) => xs.map((x) => x ?? "NA").join(" ");
console.log(`with a gap ${na(snp_genes)}`);

// Pick values by a test.
console.log(`above 100 Mb ${snp_positions.filter((p) => p > 100000000).join(" ")}`);
console.log(`tests ${snp_positions.map((p) => p > 100000000).join(" ")}`);
const above = snp_positions.flatMap((p, i) => (p > 100000000 ? [i] : []));
console.log(`position of those ${above.map((i) => i + 1).join(" ")} (counted from 1, as R does)`);
const snp_marker_cutoff = 100000000;
console.log(`above the cutoff ${snp_positions.filter((p) => p > snp_marker_cutoff).join(" ")}`);

// Find missing values and members.
console.log(`missing ${snp_genes.map((g) => g === null).join(" ")}`);
console.log(`in snp_genes ${["ACTN3", "APOA5", "actn3"].map((g) => snp_genes.includes(g)).join(" ")}`);

// Grow the vectors together.
snps = [...snps, "rs662799"];
snp_chromosomes = [...snp_chromosomes, "11"];
snp_positions = [...snp_positions, 116792991];
console.log(`snps ${snps.join(" ")}`);
console.log(`snp_chromosomes ${snp_chromosomes.join(" ")}`);
console.log(`snp_positions ${snp_positions.join(" ")}`);
snp_genes = [...snp_genes.filter((g, i) => i !== 4), null, null];
console.log(`snp_genes ${na(snp_genes)}`);
// R turns a mix of text and numbers into text; a JavaScript array keeps each value's type.
const combined = [snp_genes[0], snps[0], snp_chromosomes[0], snp_positions[0]];
console.log(`combined ${combined.join(" ")}`);

// Keep related vectors together.
// R's named list is a JavaScript object: each field is reached by its name.
const snp_data = { genes: snp_genes, refference_snp: snps, chromosome: snp_chromosomes, position: snp_positions };
console.log(`position ${snp_data.position.join(" ")}`);
console.log(`first position ${snp_data.position[0]}`);
