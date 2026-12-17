// Data wrangling: the course's table of variant calls, cut down to the columns and rows a
// question needs, given new columns, counted and summed up by sample, and reshaped.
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

// words writes values joined by sep.
func words[T any](xs []T, sep string) string {
	parts := make([]string, len(xs))
	for i, x := range xs {
		parts[i] = text(x)
	}
	return strings.Join(parts, sep)
}

// where keeps the rows for which test is true.
func where(rows []Record, test func(Record) bool) []Record {
	var kept []Record
	for _, r := range rows {
		if test(r) {
			kept = append(kept, r)
		}
	}
	return kept
}

// pick keeps only the named columns of each row.
func pick(rows []Record, columns []string) []Record {
	kept := make([]Record, len(rows))
	for i, r := range rows {
		kept[i] = Record{}
		for _, c := range columns {
			kept[i][c] = r[c]
		}
	}
	return kept
}

// column gives one column's values.
func column(rows []Record, name string) []any {
	values := make([]any, len(rows))
	for i, r := range rows {
		values[i] = r[name]
	}
	return values
}

// numbers gives one column's values as numbers.
func numbers(rows []Record, name string) []float64 {
	values := make([]float64, len(rows))
	for i, r := range rows {
		values[i] = num(r[name])
	}
	return values
}

func mean(xs []float64) float64 {
	sum := 0.0
	for _, x := range xs {
		sum += x
	}
	return sum / float64(len(xs))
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

// Group is the rows that share a key.
type Group struct {
	Key  string
	Rows []Record
}

// groups puts the rows in groups by key, the groups sorted by their key.
func groups(rows []Record, key func(Record) string) []Group {
	var found []Group
	at := map[string]int{}
	for _, r := range rows {
		k := key(r)
		if _, seen := at[k]; !seen {
			at[k] = len(found)
			found = append(found, Group{Key: k})
		}
		found[at[k]].Rows = append(found[at[k]].Rows, r)
	}
	slices.SortStableFunc(found, func(a, b Group) int { return strings.Compare(a.Key, b.Key) })
	return found
}

// csv writes rows as CSV: a header, then one line per row; a missing value is left empty.
func csv(file string, columns []string, rows []Record) {
	var b strings.Builder
	b.WriteString(strings.Join(columns, ",") + "\n")
	for _, r := range rows {
		cells := make([]string, len(columns))
		for j, c := range columns {
			if r[c] != nil {
				cells[j] = text(r[c])
			}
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

	// Read the table.
	// BioLang reads the CSV file; Go does the wrangling.
	table := must(bl.ToTable(must(bl.ReadCsv("data/combined_tidy_vcf.csv"))))
	names := table.Columns
	variants := table.Records()
	fmt.Printf("rows %d columns %d\n", len(variants), len(names))
	fmt.Printf("columns %s\n", words(names, " "))

	// Pick columns.
	four := []string{"sample_id", "REF", "ALT", "DP"}
	fmt.Printf("four columns %s\n", words(four, " "))
	without := slices.DeleteFunc(slices.Clone(names), func(n string) bool { return n == "CHROM" })
	fmt.Printf("without CHROM %d\n", len(without))
	// dplyr's ends_with() and contains() ignore case: so does this test.
	var ends_b []string
	with_i := []string{"POS"}
	for _, n := range names {
		if strings.HasSuffix(strings.ToUpper(n), "B") {
			ends_b = append(ends_b, n)
		}
		if strings.Contains(strings.ToLower(n), "i") && n != "Indiv" && n != "FILTER" {
			with_i = append(with_i, n)
		}
	}
	fmt.Printf("ending in B %s\n", words(ends_b, " "))
	fmt.Printf("POS and the columns with an i %s\n", words(with_i, " "))

	// Pick rows.
	first := where(variants, func(v Record) bool { return v["sample_id"] == "SRR2584863" })
	count := func(rows []Record, test func(Record) bool) int { return len(where(rows, test)) }
	fmt.Printf("SRR2584863 %d\n", len(first))
	fmt.Printf("REF T or G %d\n", count(variants, func(v Record) bool { return v["REF"] == "T" || v["REF"] == "G" }))
	fmt.Printf("indels %d\n", count(variants, func(v Record) bool { return v["INDEL"].(bool) }))
	fmt.Printf("IDV given %d\n", count(variants, func(v Record) bool { return v["IDV"] != nil }))
	fmt.Printf("QUAL >= 100 %d\n", count(variants, func(v Record) bool { return num(v["QUAL"]) >= 100 }))
	fmt.Printf("SRR2584863 with QUAL >= 100 %d\n", count(first, func(v Record) bool { return num(v["QUAL"]) >= 100 }))
	fmt.Printf("SRR2584863 with MQ >= 50 or QUAL >= 100 %d\n", count(first, func(v Record) bool {
		return num(v["MQ"]) >= 50 || num(v["QUAL"]) >= 100
	}))
	fmt.Printf("SNPs from 1 to 2 Mb with QUAL > 200 %d\n", count(variants, func(v Record) bool {
		return num(v["POS"]) >= 1e6 && num(v["POS"]) <= 2e6 && num(v["QUAL"]) > 200 && !v["INDEL"].(bool)
	}))

	// Chain the steps with pipes.
	// Go calls one function after another where dplyr uses %>%.
	chained := []string{"REF", "ALT", "DP"}
	SRR2584863_variants := pick(where(variants, func(v Record) bool { return v["sample_id"] == "SRR2584863" }), chained)
	fmt.Printf("SRR2584863 rows %d columns %s\n", len(SRR2584863_variants), words(chained, " "))
	// dplyr's slice(1:6) is rows 0 to 5 here; slice(10:25) is rows 9 to 24.
	fmt.Printf("first six DP %s\n", words(column(SRR2584863_variants[0:6], "DP"), " "))
	fmt.Printf("rows 10 to 25 DP %s\n", words(column(SRR2584863_variants[9:25], "DP"), " "))
	deep := pick(where(variants, func(v Record) bool { return v["sample_id"] == "SRR2584863" && num(v["DP"]) >= 10 })[4:11],
		[]string{"sample_id", "DP", "REF", "ALT", "POS"})
	fmt.Printf("deep rows 5 to 11 positions %s\n", words(column(deep, "POS"), " "))

	// Add a column.
	// QUAL is PHRED-scaled: the chance that the site does not vary is 10^(-QUAL/10).
	sure := []string{"sample_id", "POS", "QUAL", "POLPROB"}
	least, lowest := 0, math.Inf(1)
	for i, v := range variants {
		if p := 1 - math.Pow(10, 0-num(v["QUAL"])/10); p < lowest {
			least, lowest = i, p
		}
	}
	fmt.Printf("columns %s; least sure QUAL %s POLPROB %.4f\n", words(sure, " "), text(variants[least]["QUAL"]), lowest)

	// Count and sum up groups.
	per_sample := groups(variants, func(v Record) string { return v["sample_id"].(string) })
	var said []string
	for _, g := range per_sample {
		said = append(said, fmt.Sprintf("%s %d", g.Key, len(g.Rows)))
	}
	fmt.Printf("per sample %s\n", words(said, ", "))
	said = nil
	for _, g := range groups(variants, func(v Record) string { return fmt.Sprint(v["INDEL"]) }) {
		said = append(said, fmt.Sprintf("%s %d", g.Key, len(g.Rows)))
	}
	fmt.Printf("INDEL %s\n", words(said, ", "))
	var depth []Record
	for _, g := range per_sample {
		dp := numbers(g.Rows, "DP")
		s := Record{"sample_id": g.Key, "mean_DP": mean(dp), "median_DP": median(dp), "min_DP": slices.Min(dp), "max_DP": slices.Max(dp)}
		depth = append(depth, s)
		fmt.Printf("%s mean %.2f median %.1f min %s max %s\n", g.Key, s["mean_DP"], s["median_DP"], text(s["min_DP"]), text(s["max_DP"]))
	}
	csv("depth.csv", []string{"sample_id", "mean_DP", "median_DP", "min_DP", "max_DP"}, depth)

	// Reshape the table between long and wide.
	// A group for each sample and chromosome: the key joins the two, and each group's rows give them back.
	var long []Record
	for _, g := range groups(variants, func(v Record) string { return fmt.Sprintf("%s %s", v["sample_id"], v["CHROM"]) }) {
		long = append(long, Record{"sample_id": g.Rows[0]["sample_id"], "CHROM": g.Rows[0]["CHROM"], "mean_DP": mean(numbers(g.Rows, "DP"))})
	}
	samples := []string{"SRR2584863", "SRR2584866", "SRR2589044"}
	var variants_wide []Record
	at := map[any]int{}
	for _, r := range long {
		if _, seen := at[r["CHROM"]]; !seen {
			at[r["CHROM"]] = len(variants_wide)
			variants_wide = append(variants_wide, Record{"CHROM": r["CHROM"]})
		}
		variants_wide[at[r["CHROM"]]][r["sample_id"].(string)] = r["mean_DP"]
	}
	wide := append([]string{"CHROM"}, samples...)
	fmt.Printf("wide %s\n", words(wide, " "))
	csv("variants_wide.csv", wide, variants_wide)
	var back []string
	for _, w := range variants_wide {
		for _, s := range samples {
			back = append(back, fmt.Sprintf("%s %.2f", s, w[s]))
		}
	}
	fmt.Printf("long again %d rows: %s\n", len(back), words(back, ", "))
	fmt.Println("saved depth.csv variants_wide.csv")
}
