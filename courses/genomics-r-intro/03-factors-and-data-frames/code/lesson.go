// Factors and data frames: the course's table of variant calls, read, summed up, cut into
// pieces and sorted, and the spreadsheet that describes the samples.
// Three E. coli samples from a long-term evolution experiment, each called against the
// ancestor's genome. One row per variant of a sample.
package main

import (
	"fmt"
	"log"
	"math"
	"os"
	"slices"
	"strconv"
	"strings"

	biolang "github.com/oriclabs/biolang/sdk/go"
)

// must gives the value, or stops the program on an error.
func must[T any](value T, err error) T {
	if err != nil {
		log.Fatal(err)
	}
	return value
}

// Record is one row of a table, by column name.
type Record = map[string]any

// num is a whole number or a fraction, as a float64.
func num(value any) float64 {
	if whole, ok := value.(int64); ok {
		return float64(whole)
	}
	return value.(float64)
}

// text is a value as BioLang prints it: a number as short as it can be, a missing value as NA.
func text(value any) string {
	switch v := value.(type) {
	case nil:
		return "NA"
	case float64:
		return strconv.FormatFloat(v, 'f', -1, 64)
	default:
		return fmt.Sprint(v)
	}
}

// words writes values joined by spaces.
func words[T any](xs []T) string {
	parts := make([]string, len(xs))
	for i, x := range xs {
		parts[i] = text(x)
	}
	return strings.Join(parts, " ")
}

func median(xs []float64) float64 {
	s := slices.Clone(xs)
	slices.Sort(s)
	half := len(s) / 2
	if len(s)%2 == 1 {
		return s[half]
	}
	return (s[half-1] + s[half]) / 2
}

// column gives one column's values as numbers.
func column(rows []Record, name string) []float64 {
	values := make([]float64, len(rows))
	for i, r := range rows {
		values[i] = num(r[name])
	}
	return values
}

// csv writes rows as CSV: a header, then one line per row.
func csv(file string, columns []string, rows []Record) {
	var b strings.Builder
	b.WriteString(strings.Join(columns, ",") + "\n")
	for _, r := range rows {
		cells := make([]string, len(columns))
		for j, c := range columns {
			cells[j] = text(r[c])
		}
		b.WriteString(strings.Join(cells, ",") + "\n")
	}
	if err := os.WriteFile(file, []byte(b.String()), 0o644); err != nil {
		log.Fatal(err)
	}
}

func main() {
	// The BioLang C library: see Setup.
	library := must(biolang.Open(os.Getenv("BIOLANG_LIBRARY")))
	bl := must(library.Session())
	defer bl.Close()

	// Read the table of variant calls.
	table := must(bl.ToTable(must(bl.ReadCsv("data/combined_tidy_vcf.csv"))))
	names := table.Columns
	variants := table.Records()
	fmt.Printf("dim %d %d\n", len(variants), len(names))
	// R's summary() gives each column's smallest, middle, mean and largest value.
	for _, col := range []string{"POS", "QUAL", "DP"} {
		s := column(variants, col)
		sum := 0.0
		for _, x := range s {
			sum += x
		}
		fmt.Printf("%s min %.3f median %.3f mean %.3f max %.3f\n", col, slices.Min(s), median(s), sum/float64(len(s)), slices.Max(s))
	}

	// Keep four columns.
	// R's variants[, c(1:3, 6)] keeps the 1st to 3rd and the 6th column.
	var kept []string
	for _, i := range []int{0, 1, 2, 5} {
		kept = append(kept, names[i])
	}
	var subset []Record
	for _, v := range variants {
		r := Record{}
		for _, c := range kept {
			r[c] = v[c]
		}
		subset = append(subset, r)
	}
	fmt.Printf("subset %s\n", words(kept))
	var alt_alleles []any
	for _, v := range subset {
		alt_alleles = append(alt_alleles, v["ALT"])
	}
	fmt.Printf("first ALT %s\n", words(alt_alleles[:6]))

	// Count the bases the SNPs change to.
	// R makes the one-letter ALTs a factor: its levels are the bases, in alphabetical order.
	var snps []string
	for _, b := range []string{"A", "T", "G", "C"} {
		for _, a := range alt_alleles {
			if a == b {
				snps = append(snps, b)
			}
		}
	}
	var levels []string
	for _, s := range snps {
		if !slices.Contains(levels, s) {
			levels = append(levels, s)
		}
	}
	slices.Sort(levels)
	counts := map[string]int{}
	for _, s := range snps {
		counts[s]++
	}
	var numbers []int
	for _, b := range levels {
		numbers = append(numbers, counts[b])
	}
	fmt.Printf("levels %s counts %s\n", words(levels), words(numbers))
	// plot() of a factor draws one bar for each level.
	var alts []Record
	for _, s := range snps {
		alts = append(alts, Record{"ALT": s})
	}
	bars := func(order []string) any {
		return must(bl.LayeredPlot(must(bl.Table(alts)), map[string]any{
			"x": "ALT", "x_levels": order, "theme": "base", "width": 504, "height": 504,
			"xlabel": "", "ylabel": "", "legend": false, "layers": []any{map[string]any{"geom": "bar"}},
		}))
	}
	must(bl.SaveSvg(bars(levels), "snps.svg"))
	// Levels in the order of their counts, from the rarest base to the commonest.
	ordered := slices.Clone(levels)
	slices.SortStableFunc(ordered, func(a, b string) int { return counts[a] - counts[b] })
	must(bl.SaveSvg(bars(ordered), "snps_ordered.svg"))
	fmt.Printf("ordered levels %s\n", words(ordered))

	// Pick values by row and column.
	// R counts rows and columns from 1, Go from 0: R's variants[2, 4] is row 1, column 3.
	cell := func(r, c int) string { return text(variants[r][names[c]]) }
	fmt.Printf("[1, 1] %s\n", cell(0, 0))
	fmt.Printf("[2, 4] %s\n", cell(1, 3))
	fmt.Printf("[801, 29] %s\n", cell(800, 28))
	var four []any
	for _, v := range variants[:4] {
		four = append(four, v["sample_id"])
	}
	fmt.Printf("first four sample_id %s\n", words(four))
	var ten []string
	for _, v := range variants[:10] {
		ten = append(ten, fmt.Sprintf("%v>%v", v["REF"], v["ALT"]))
	}
	fmt.Printf("first ten REF>ALT %s\n", words(ten))
	var ref_a []Record
	for _, v := range variants {
		if v["REF"] == "A" {
			ref_a = append(ref_a, v)
		}
	}
	var first []any
	for _, v := range ref_a[:6] {
		first = append(first, v["POS"])
	}
	fmt.Printf("REF A rows %d, first positions %s\n", len(ref_a), words(first))
	var SRR2584863_variants []Record
	for _, v := range variants {
		if v["sample_id"] == "SRR2584863" {
			SRR2584863_variants = append(SRR2584863_variants, v)
		}
	}
	fmt.Printf("SRR2584863 dim %d %d\n", len(SRR2584863_variants), len(names))

	// Change a value's type.
	// A list of text stays text until it is turned into numbers; "X" is not a number.
	snp_chromosomes_2 := []string{"3", "11", "X", "6"}
	var as_numbers []any
	for _, c := range snp_chromosomes_2 {
		if x, err := strconv.ParseFloat(c, 64); err == nil {
			as_numbers = append(as_numbers, int64(x))
		} else {
			as_numbers = append(as_numbers, nil)
		}
	}
	fmt.Printf("as numbers %s\n", words(as_numbers))
	var snp_positions_2 []int64
	for _, p := range []string{"8762685", "66560624", "67545785", "154039662"} {
		snp_positions_2 = append(snp_positions_2, must(strconv.ParseInt(p, 10, 64)))
	}
	fmt.Printf("positions as numbers %s\n", words(snp_positions_2))
	// R's as.numeric() of a factor gives each value's level number, counted from 1.
	var codes []int
	for _, s := range snps {
		codes = append(codes, slices.Index(levels, s)+1)
	}
	fmt.Printf("level numbers %s\n", words(codes[:6]))

	// Sort the rows.
	fmt.Printf("max DP %s\n", text(slices.Max(column(variants, "DP"))))
	rising := slices.Clone(variants)
	slices.SortStableFunc(rising, func(a, b Record) int { return int(num(a["DP"]) - num(b["DP"])) })
	fmt.Printf("lowest DP %s\n", words(column(rising[:6], "DP")))
	falling := slices.Clone(variants)
	slices.SortStableFunc(falling, func(a, b Record) int { return int(num(b["DP"]) - num(a["DP"])) })
	fmt.Printf("highest DP %s\n", words(column(falling[:6], "DP")))

	// Rename a column and save.
	renamed := slices.Clone(names)
	renamed[slices.Index(renamed, "sample_id")] = "strain"
	fmt.Printf("first columns %s\n", words(renamed[:3]))
	csv("SRR2584863_variants.csv", []string{"POS", "sample_id", "REF", "ALT", "DP"}, SRR2584863_variants)

	// Read the samples' spreadsheet.
	// BioLang reads the workbook, so Go needs no Excel reader of its own.
	workbook := must(bl.ReadExcel("data/Ecoli_metadata.xlsx"))
	meta_names := workbook.Columns
	Ecoli_metadata := workbook.Records()
	fmt.Printf("metadata dim %d %d\n", len(Ecoli_metadata), len(meta_names))
	cits := map[string]int{}
	var cit []string
	for _, m := range Ecoli_metadata {
		c := m["cit"].(string)
		if cits[c] == 0 {
			cit = append(cit, c)
		}
		cits[c]++
	}
	slices.Sort(cit)
	var cit_counts []int
	for _, c := range cit {
		cit_counts = append(cit_counts, cits[c])
	}
	fmt.Printf("cit levels %s counts %s\n", words(cit), words(cit_counts))
	fmt.Printf("[7, 7] %s\n", text(Ecoli_metadata[6][meta_names[6]]))
	fmt.Printf("median genome_size %s\n", text(median(column(Ecoli_metadata, "genome_size"))))
	var solution []Record
	for _, m := range Ecoli_metadata {
		solution = append(solution, Record{
			"sample_id": m["sample"], "generation": m["generation"], "cit": m["cit"],
			"genome_size_bp": int64(math.Round(num(m["genome_size"]) * 1000000)),
		})
	}
	csv("exercise_solution.csv", []string{"sample_id", "generation", "cit", "genome_size_bp"}, solution)
	fmt.Println("saved SRR2584863_variants.csv exercise_solution.csv snps.svg snps_ordered.svg")
}
