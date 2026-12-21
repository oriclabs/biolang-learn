// Starting with data: an RNA-seq table of mouse genes, read and looked at, then factors,
// tables of mixed types, matrices, dates and lists, as the course's episode works through them.
// Expression of 1,474 genes in 22 samples of mouse cerebellum and spinal cord, after
// influenza infection (Blackmore and others, 2017). One row per gene and sample.
package main

import (
	"fmt"
	"log"
	"math"
	"os"
	"slices"
	"strings"
	"time"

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

// words writes values joined by spaces.
func words[T any](xs []T) string {
	parts := make([]string, len(xs))
	for i, x := range xs {
		parts[i] = fmt.Sprint(x)
	}
	return strings.Join(parts, " ")
}

// seq gives the whole numbers from `from` up to, not including, `to`.
func seq(from, to int) []int {
	var out []int
	for i := from; i < to; i++ {
		out = append(out, i)
	}
	return out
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

// distinct counts the different values of a column.
func distinct(rows []Record, name string) int {
	seen := map[any]bool{}
	for _, r := range rows {
		seen[r[name]] = true
	}
	return len(seen)
}

// csv writes rows as CSV: a header, then one line per row.
func csv(file string, columns []string, rows []Record) {
	var b strings.Builder
	b.WriteString(strings.Join(columns, ",") + "\n")
	for _, r := range rows {
		cells := make([]string, len(columns))
		for j, c := range columns {
			cells[j] = fmt.Sprint(r[c])
		}
		b.WriteString(strings.Join(cells, ",") + "\n")
	}
	if err := os.WriteFile(file, []byte(b.String()), 0o644); err != nil {
		log.Fatal(err)
	}
}

// ymd reads year-month-day text, as lubridate's ymd() does; dmy reads day-month-year.
func ymd(text string) time.Time {
	var y, m, d int
	must(fmt.Sscanf(text, "%d-%d-%d", &y, &m, &d))
	return time.Date(y, time.Month(m), d, 0, 0, 0, 0, time.UTC)
}

func dmy(text string) time.Time {
	var y, m, d int
	must(fmt.Sscanf(text, "%d-%d-%d", &d, &m, &y))
	return time.Date(y, time.Month(m), d, 0, 0, 0, 0, time.UTC)
}

func iso(t time.Time) string { return t.Format("2006-01-02") }

func main() {
	// The BioLang C library: see Setup.
	library := must(biolang.Open(os.Getenv("BIOLANG_LIBRARY")))
	bl := must(library.Session())
	defer bl.Close()

	// Read the table.
	// BioLang reads the CSV file; Go holds it as a slice of records.
	table := must(bl.ToTable(must(bl.ReadCsv("data/rnaseq.csv"))))
	names := table.Columns
	rna := table.Records()
	fmt.Printf("dim %d %d\n", len(rna), len(names))
	var genes []any
	for _, r := range rna[:6] {
		genes = append(genes, r["gene"])
	}
	fmt.Printf("first genes %s\n", words(genes))

	// Look at its columns.
	fmt.Printf("columns %s\n", words(names))
	fmt.Printf("%d genes, %d samples\n", distinct(rna, "gene"), distinct(rna, "sample"))

	// Pick rows and columns.
	// R counts rows and columns from 1, Go from 0: R's rna[1, 6] is row 0, column 5.
	cell := func(r, c int) any { return rna[r][names[c]] }
	fmt.Printf("[1, 1] %v; [1, 6] %v\n", cell(0, 0), cell(0, 5))
	fmt.Printf("first three of column 7 %v %v %v\n", cell(0, 6), cell(1, 6), cell(2, 6))
	n_rows := len(rna)
	row_text := func(r int) string { return fmt.Sprintf("%v %v %v", cell(r, 0), cell(r, 1), cell(r, 2)) }
	fmt.Printf("row 200 %s\n", row_text(199))
	fmt.Printf("last row %s\n", row_text(n_rows-1))
	// R's rna[n_rows / 2, ] takes row 16214: R drops the half of 16214.5.
	fmt.Printf("middle row %s\n", row_text(n_rows/2-1))
	rna_head := rna[:6]
	fmt.Printf("without the first column %d columns; head %d rows\n", len(names[1:]), len(rna_head))
	csv("rna_head.csv", []string{"gene", "sample", "expression", "sex", "infection", "time"}, rna_head)

	// Make factors.
	// R's factor keeps categories with a fixed order of levels; here a list of levels does.
	sex := []string{"male", "female", "female", "male", "female"}
	levels := slices.Clone(sex)
	slices.Sort(levels)
	levels = slices.Compact(levels)
	fmt.Printf("levels %s (%d)\n", words(levels), len(levels))
	levels = []string{"male", "female"}
	var counts []string
	for _, l := range levels {
		counts = append(counts, fmt.Sprintf("%s %d", l, len(slices.DeleteFunc(slices.Clone(sex), func(s string) bool { return s != l }))))
	}
	fmt.Printf("counts %s\n", strings.Join(counts, ", "))
	bars := func(values, order []string) any {
		var rows []Record
		for _, v := range values {
			rows = append(rows, Record{"sex": v})
		}
		return must(bl.LayeredPlot(must(bl.Table(rows)), map[string]any{
			"x": "sex", "x_levels": order, "theme": "base", "width": 504, "height": 504,
			"xlabel": "", "ylabel": "", "legend": false, "layers": []any{map[string]any{"geom": "bar"}},
		}))
	}
	must(bl.SaveSvg(bars(sex, levels), "sex.svg"))
	// New names for the levels: male becomes M, female F.
	var renamed []string
	for _, s := range sex {
		if s == "male" {
			renamed = append(renamed, "M")
		} else {
			renamed = append(renamed, "F")
		}
	}
	fmt.Printf("renamed %s\n", words(renamed))
	must(bl.SaveSvg(bars(renamed, []string{"M", "F"}), "sex_mf.svg"))

	// Mix types in a table.
	// BioLang's typeof() names each value's type once it is in BioLang.
	country_climate := map[string][]any{
		"country":             {"Canada", "Panama", "South Africa", "Australia"},
		"climate":             {"cold", "hot", "temperate", "hot/temperate"},
		"temperature":         {"10", "30", "18", "15"},
		"northern_hemisphere": {"TRUE", "TRUE", "FALSE", "FALSE"},
		"has_kangaroo":        {0, 0, 0, 1},
	}
	fmt.Printf("country_climate %d rows; temperature is %s, has_kangaroo is %s\n", len(country_climate["country"]),
		must(bl.Typeof(country_climate["temperature"][0])), must(bl.Typeof(country_climate["has_kangaroo"][0])))

	// Make a matrix.
	// R fills matrix(1:9, ncol = 3) column by column: 1, 2, 3 go down the first column.
	var m [3][3]int
	var rows []string
	for r := range 3 {
		for c := range 3 {
			m[r][c] = 1 + r + 3*c
		}
		rows = append(rows, words(m[r][:]))
	}
	fmt.Printf("matrix rows %s\n", strings.Join(rows, " / "))
	must(bl.SetSeed(123))
	draws := must(bl.Rnorm(3000))
	big := make([][3]float64, 1000)
	for r := range big {
		for c := range 3 {
			big[r][c] = draws[r+1000*c].(float64)
		}
	}
	fmt.Printf("random matrix %d %d\n", len(big), len(big[0]))

	// Work with dates.
	fmt.Printf("my_date %s\n", iso(ymd("2015-01-01")))
	var x []Record
	for _, v := range [][4]int{
		{1996, 2, 24, 4}, {1992, 3, 8, 5}, {1987, 3, 1, 1}, {1986, 10, 5, 9}, {2000, 1, 8, 3},
		{1990, 8, 17, 8}, {2002, 3, 13, 10}, {1994, 4, 10, 2}, {1997, 5, 11, 6}, {1985, 5, 24, 7},
	} {
		x = append(x, Record{"year": v[0], "month": v[1], "day": v[2], "value": v[3]})
	}
	var pasted, dates []string
	for _, r := range x {
		p := fmt.Sprintf("%v-%v-%v", r["year"], r["month"], r["day"])
		pasted = append(pasted, p)
		r["date"] = iso(ymd(p))
		dates = append(dates, r["date"].(string))
	}
	fmt.Printf("pasted %s\n", words(pasted))
	fmt.Printf("dates %s\n", words(dates))
	sorted_dates := slices.Clone(dates)
	slices.Sort(sorted_dates)
	// The median date lies halfway between the 5th and 6th: count the days from the earliest.
	earliest := ymd(sorted_dates[0])
	var days []float64
	for _, d := range sorted_dates {
		days = append(days, ymd(d).Sub(earliest).Hours()/24)
	}
	middle := iso(earliest.AddDate(0, 0, int(math.Floor(median(days)))))
	fmt.Printf("earliest %s median %s latest %s\n", sorted_dates[0], middle, sorted_dates[9])
	same := true
	for _, r := range x {
		same = same && iso(dmy(fmt.Sprintf("%v-%v-%v", r["day"], r["month"], r["year"]))) == r["date"]
	}
	fmt.Printf("day first gives the same %v\n", same)
	csv("dates.csv", []string{"year", "month", "day", "value", "date"}, x)

	// Keep different things in a list.
	// A list can hold values of any kind: numbers, letters, a table and another list.
	var letters []string
	for i := range 26 {
		letters = append(letters, string(rune('a'+i)))
	}
	l := []any{seq(1, 11), letters, x, []int{1, 2, 3}}
	fmt.Printf("list of %d; first %s; letters %d; table rows %d\n", len(l), words(l[0].([]int)), len(l[1].([]string)), len(l[2].([]Record)))

	// Save the table.
	csv("my_rna.csv", []string{"gene", "sample", "expression"}, rna[:6])
	fmt.Println("saved rna_head.csv dates.csv my_rna.csv sex.svg sex_mf.svg")
}
