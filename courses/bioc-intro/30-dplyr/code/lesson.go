// Manipulating and analysing data: the RNA-seq table of mouse genes, cut down to the columns
// and rows wanted, summarised by group, pivoted wide and long, and joined to gene descriptions,
// as the course's dplyr and tidyr episode does it.
// Expression of 1,474 genes in 22 samples of mouse cerebellum and spinal cord, after
// influenza infection (Blackmore and others, 2017). One row per gene and sample.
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

// Table is rows with their column names in order (a Go map has no order of its own).
type Table struct {
	Columns []string
	Rows    []Record
}

// num is a whole number or a fraction, as a float64.
func num(value any) float64 {
	if whole, ok := value.(int64); ok {
		return float64(whole)
	}
	return value.(float64)
}

// text is a value as BioLang writes it: a number as short as it can be, a missing value empty.
func text(value any) string {
	switch v := value.(type) {
	case nil:
		return ""
	case float64:
		return strconv.FormatFloat(v, 'g', -1, 64)
	default:
		return fmt.Sprint(v)
	}
}

func words[T any](xs []T, sep string) string {
	parts := make([]string, len(xs))
	for i, x := range xs {
		parts[i] = text(x)
	}
	return strings.Join(parts, sep)
}

func sum(xs []float64) float64 {
	total := 0.0
	for _, x := range xs {
		total += x
	}
	return total
}

func mean(xs []float64) float64 { return sum(xs) / float64(len(xs)) }

func median(xs []float64) float64 {
	s := slices.Clone(xs)
	slices.Sort(s)
	half := len(s) / 2
	if len(s)%2 == 1 {
		return s[half]
	}
	return (s[half-1] + s[half]) / 2
}

func expression(rows []Record) []float64 {
	values := make([]float64, len(rows))
	for i, r := range rows {
		values[i] = num(r["expression"])
	}
	return values
}

func where(rows []Record, test func(Record) bool) []Record {
	var kept []Record
	for _, r := range rows {
		if test(r) {
			kept = append(kept, r)
		}
	}
	return kept
}

// pick keeps only the named columns.
func pick(rows []Record, columns ...string) Table {
	t := Table{Columns: columns}
	for _, r := range rows {
		o := Record{}
		for _, c := range columns {
			o[c] = r[c]
		}
		t.Rows = append(t.Rows, o)
	}
	return t
}

// Group is the rows that share a key.
type Group struct {
	Key  string
	Rows []Record
}

// groups sort as text, byte by byte, as dplyr's group_by() does.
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

// largestFirst sorts by a column, largest first; ties keep their order.
func largestFirst(rows []Record, column string) []Record {
	sorted := slices.Clone(rows)
	slices.SortStableFunc(sorted, func(a, b Record) int {
		x, y := num(a[column]), num(b[column])
		if x > y {
			return -1
		} else if x < y {
			return 1
		}
		return 0
	})
	return sorted
}

// wider is pivot_wider: one row per index value, one column per name, both in order of appearance.
func wider(rows []Record, namesFrom, valuesFrom, index string) Table {
	t := Table{Columns: []string{index}}
	at := map[any]int{}
	for _, r := range rows {
		if name := text(r[namesFrom]); !slices.Contains(t.Columns, name) {
			t.Columns = append(t.Columns, name)
		}
	}
	for _, r := range rows {
		if _, seen := at[r[index]]; !seen {
			at[r[index]] = len(t.Rows)
			o := Record{index: r[index]}
			for _, c := range t.Columns[1:] {
				o[c] = nil
			}
			t.Rows = append(t.Rows, o)
		}
		t.Rows[at[r[index]]][text(r[namesFrom])] = r[valuesFrom]
	}
	return t
}

// longer is pivot_longer: each row's columns in turn, row by row.
func longer(t Table, columns []string, namesTo, valuesTo string) Table {
	out := Table{}
	for _, c := range t.Columns {
		if !slices.Contains(columns, c) {
			out.Columns = append(out.Columns, c)
		}
	}
	keep := slices.Clone(out.Columns)
	out.Columns = append(out.Columns, namesTo, valuesTo)
	for _, r := range t.Rows {
		for _, c := range columns {
			o := Record{namesTo: c, valuesTo: r[c]}
			for _, k := range keep {
				o[k] = r[k]
			}
			out.Rows = append(out.Rows, o)
		}
	}
	return out
}

// outerJoin keeps every row of both tables: first the left's, then the right's that found no partner.
func outerJoin(left, right Table, by string) Table {
	out := Table{Columns: slices.Clone(left.Columns)}
	for _, c := range right.Columns {
		if !slices.Contains(out.Columns, c) {
			out.Columns = append(out.Columns, c)
		}
	}
	find := func(rows []Record, key any) Record {
		for _, r := range rows {
			if r[by] == key {
				return r
			}
		}
		return nil
	}
	for _, l := range left.Rows {
		o := Record{}
		for _, c := range out.Columns {
			o[c] = l[c]
		}
		if match := find(right.Rows, l[by]); match != nil {
			for _, c := range right.Columns {
				o[c] = match[c]
			}
		}
		out.Rows = append(out.Rows, o)
	}
	for _, r := range right.Rows {
		if find(left.Rows, r[by]) == nil {
			o := Record{}
			for _, c := range out.Columns {
				o[c] = r[c]
			}
			out.Rows = append(out.Rows, o)
		}
	}
	return out
}

// csv writes rows as CSV: a header, then one line per row; a missing value is left empty.
func csv(file string, columns []string, rows []Record) {
	var b strings.Builder
	b.WriteString(strings.Join(columns, ",") + "\n")
	for _, r := range rows {
		cells := make([]string, len(columns))
		for j, c := range columns {
			cells[j] = text(r[c])
			if strings.ContainsAny(cells[j], ",\"\n") {
				cells[j] = `"` + strings.ReplaceAll(cells[j], `"`, `""`) + `"`
			}
		}
		b.WriteString(strings.Join(cells, ",") + "\n")
	}
	if err := os.WriteFile(file, []byte(b.String()), 0o644); err != nil {
		log.Fatal(err)
	}
}

// read reads a CSV file with BioLang.
func read(bl *biolang.Session, path string) Table {
	t := must(bl.ToTable(must(bl.ReadCsv(path))))
	return Table{Columns: t.Columns, Rows: t.Records()}
}

func main() {
	// The BioLang C library: see Setup.
	library := must(biolang.Open(os.Getenv("BIOLANG_LIBRARY")))
	bl := must(library.Session())
	defer bl.Close()
	is := func(column, value string) func(Record) bool { return func(r Record) bool { return r[column] == value } }

	// Read the table.
	// BioLang reads the CSV file; Go does the rest.
	table := read(bl, "data/rnaseq.csv")
	names, rna := table.Columns, table.Rows
	fmt.Printf("rna %d rows, %d columns\n", len(rna), len(names))

	// Pick columns.
	fmt.Printf("gene, sample, tissue, expression: %d columns\n", len([]string{"gene", "sample", "tissue", "expression"}))
	without := slices.DeleteFunc(slices.Clone(names), func(n string) bool { return n == "tissue" || n == "organism" })
	fmt.Printf("without tissue and organism: %d columns\n", len(without))

	// Pick rows.
	male := where(rna, is("sex", "Male"))
	fmt.Printf("male rows %d\n", len(male))
	fmt.Printf("male and not infected %d\n", len(where(male, is("infection", "NonInfected"))))
	genes := pick(rna, "gene", "hsapiens_homolog_associated_gene_name")
	no_human := where(genes.Rows, func(r Record) bool { return r["hsapiens_homolog_associated_gene_name"] == nil })
	fmt.Printf("no human gene named %d, named %d\n", len(no_human), len(genes.Rows)-len(no_human))

	// Join steps with pipes.
	// Go calls one function on the result of the last, where R uses |> and %>%.
	rna3 := pick(where(rna, is("sex", "Male")), "gene", "sample", "tissue", "expression")
	fmt.Printf("rna3 %d rows, %d columns\n", len(rna3.Rows), len(rna3.Columns))
	high := pick(where(rna, func(r Record) bool {
		return num(r["expression"]) > 50000 && r["sex"] == "Female" && num(r["time"]) == 0
	}), "gene", "sample", "time", "expression", "age")
	var high_genes []any
	for _, r := range high.Rows {
		if !slices.Contains(high_genes, r["gene"]) {
			high_genes = append(high_genes, r["gene"])
		}
	}
	fmt.Printf("above 50000 in females on day 0: %d rows; genes %s\n", len(high.Rows), words(high_genes, " "))

	// Make new columns.
	hours := make([]Record, len(rna))
	for i, r := range rna {
		hours[i] = Record{"time": r["time"], "time_hours": r["time"].(int64) * 24}
		hours[i]["time_mn"] = hours[i]["time_hours"].(int64) * 60
	}
	fmt.Printf("first row: day %v, %v hours, %v minutes\n", hours[0]["time"], hours[0]["time_hours"], hours[0]["time_mn"])
	var sex_genes []Record
	for _, r := range pick(rna, "gene", "chromosome_name", "phenotype_description", "sample", "expression").Rows {
		r["expression"] = math.Log(num(r["expression"]))
		if (r["chromosome_name"] == "X" || r["chromosome_name"] == "Y") && r["phenotype_description"] != nil && r["expression"].(float64) > 5 {
			sex_genes = append(sex_genes, r)
		}
	}
	fmt.Printf("X or Y, described, log expression above 5: %d rows\n", len(sex_genes))

	// Summarise groups.
	// A key made of several columns' values groups the rows by all of them.
	key := func(columns ...string) func(Record) string {
		return func(r Record) string {
			parts := make([]string, len(columns))
			for i, c := range columns {
				parts[i] = text(r[c])
			}
			return strings.Join(parts, " ")
		}
	}
	by_gene := groups(rna, key("gene"))
	fmt.Printf("by gene %d rows; first %s %.2f\n", len(by_gene), by_gene[0].Key, mean(expression(by_gene[0].Rows)))
	by_sample := groups(rna, key("sample"))
	fmt.Printf("by sample %d rows; first %s %.2f\n", len(by_sample), by_sample[0].Key, mean(expression(by_sample[0].Rows)))
	by_three := groups(rna, key("gene", "infection", "time"))
	fmt.Printf("by gene, infection and day %d rows; first %s mean %.2f median %.1f\n", len(by_three), by_three[0].Key,
		mean(expression(by_three[0].Rows)), median(expression(by_three[0].Rows)))
	var dok3 []Record
	var said []string
	for _, g := range groups(where(rna, is("gene", "Dok3")), key("time")) {
		d := Record{"time": g.Rows[0]["time"], "mean": mean(expression(g.Rows))}
		dok3 = append(dok3, d)
		said = append(said, fmt.Sprintf("%v: %.1f", d["time"], d["mean"]))
	}
	fmt.Printf("Dok3 by day %s\n", strings.Join(said, ", "))
	csv("dok3.csv", []string{"time", "mean"}, dok3)

	// Count.
	said = nil
	for _, g := range groups(rna, key("infection")) {
		said = append(said, fmt.Sprintf("%s %d", g.Key, len(g.Rows)))
	}
	fmt.Printf("by infection %s\n", strings.Join(said, ", "))
	var counts []Record
	for _, g := range groups(rna, key("infection", "time")) {
		counts = append(counts, Record{"time": g.Rows[0]["time"], "infection": g.Rows[0]["infection"], "n": int64(len(g.Rows))})
	}
	counts = largestFirst(counts, "n")
	said = nil
	for _, c := range counts {
		said = append(said, fmt.Sprintf("%v %v %v", c["infection"], c["time"], c["n"]))
	}
	fmt.Printf("by infection and day %s\n", strings.Join(said, ", "))
	csv("infection_counts.csv", []string{"time", "infection", "n"}, counts)
	var per_sample []int
	var seq_depth []Record
	for _, g := range by_sample {
		if !slices.Contains(per_sample, len(g.Rows)) {
			per_sample = append(per_sample, len(g.Rows))
		}
		seq_depth = append(seq_depth, Record{"sample": g.Key, "seq_depth": int64(sum(expression(g.Rows)))})
	}
	fmt.Printf("rows per sample %s\n", words(per_sample, " "))
	seq_depth = largestFirst(seq_depth, "seq_depth")
	fmt.Printf("deepest %v %v, shallowest %v %v\n", seq_depth[0]["sample"], seq_depth[0]["seq_depth"], seq_depth[21]["sample"], seq_depth[21]["seq_depth"])
	csv("seq_depth.csv", []string{"sample", "seq_depth"}, seq_depth)
	var biotypes []Record
	for _, g := range groups(where(rna, is("sample", "GSM2545336")), key("gene_biotype")) {
		biotypes = append(biotypes, Record{"gene_biotype": g.Key, "n": int64(len(g.Rows))})
	}
	biotypes = largestFirst(biotypes, "n")
	fmt.Printf("biotypes in GSM2545336 %d; most %v %v\n", len(biotypes), biotypes[0]["gene_biotype"], biotypes[0]["n"])
	csv("biotypes.csv", []string{"gene_biotype", "n"}, biotypes)
	methylation := groups(where(rna, is("phenotype_description", "abnormal DNA methylation")), key("gene", "time"))
	logs := expression(methylation[0].Rows)
	for i := range logs {
		logs[i] = math.Log(logs[i])
	}
	fmt.Printf("abnormal DNA methylation genes by day %d rows; first %s %.3f\n", len(methylation), methylation[0].Key, mean(logs))

	// Pivot wider.
	// wider() turns the samples into columns, one row per gene.
	rna_exp := pick(rna, "gene", "sample", "expression")
	rna_wide := wider(rna_exp.Rows, "sample", "expression", "gene")
	fmt.Printf("rna_wide %d rows, %d columns\n", len(rna_wide.Rows), len(rna_wide.Columns))
	three_genes := []any{"Asl", "Apod", "Cyp2d22"}
	three_samples := []string{"GSM2545336", "GSM2545337", "GSM2545338"}
	rna_with_missing_values := where(rna_exp.Rows, func(r Record) bool {
		return slices.Contains(three_genes, r["gene"]) && slices.Contains(three_samples, r["sample"].(string))
	})
	slices.SortStableFunc(rna_with_missing_values, func(a, b Record) int { return strings.Compare(a["sample"].(string), b["sample"].(string)) })
	rna_with_missing_values = where(rna_with_missing_values, func(r Record) bool {
		return !(r["gene"] == "Cyp2d22" && r["sample"] != "GSM2545338")
	})
	fmt.Printf("with missing values %d rows\n", len(rna_with_missing_values))
	wide_with_nil := wider(rna_with_missing_values, "sample", "expression", "gene")
	missing := 0
	for _, r := range wide_with_nil.Rows {
		for _, s := range three_samples {
			if r[s] == nil {
				missing++
			}
		}
	}
	fmt.Printf("wide %d rows, %d missing\n", len(wide_with_nil.Rows), missing)
	// values_fill = 0 in R: missing cells become 0.
	var filled []Record
	for _, r := range wide_with_nil.Rows {
		o := Record{"gene": r["gene"]}
		for _, s := range three_samples {
			o[s] = r[s]
			if o[s] == nil {
				o[s] = int64(0)
			}
		}
		filled = append(filled, o)
	}
	fmt.Printf("Cyp2d22 filled %v %v %v\n", filled[2][three_samples[0]], filled[2][three_samples[1]], filled[2][three_samples[2]])
	csv("wide_filled.csv", append([]string{"gene"}, three_samples...), filled)

	// Pivot longer.
	samples := rna_wide.Columns[1:]
	rna_long := longer(rna_wide, samples, "sample", "expression")
	fmt.Printf("rna_long %d rows, %d columns\n", len(rna_long.Rows), len(rna_long.Columns))
	back := longer(wide_with_nil, three_samples, "sample", "expression")
	fmt.Printf("missing values back to long %d rows, %d missing\n", len(back.Rows),
		len(where(back.Rows, func(r Record) bool { return r["expression"] == nil })))
	rna1 := wider(pick(rna, "gene", "mouse", "expression").Rows, "mouse", "expression", "gene")
	mice := rna1.Columns[1:]
	fmt.Printf("rna1 %d rows, %d columns; long again %d rows\n", len(rna1.Rows), len(rna1.Columns), len(longer(rna1, mice, "mouse_id", "counts").Rows))
	var sex_means []Record
	for _, g := range groups(where(rna, func(r Record) bool { return r["chromosome_name"] == "Y" || r["chromosome_name"] == "X" }), key("sex", "chromosome_name")) {
		sex_means = append(sex_means, Record{"sex": g.Rows[0]["sex"], "chromosome_name": g.Rows[0]["chromosome_name"], "mean": mean(expression(g.Rows))})
	}
	sex_chromosomes := pick(wider(sex_means, "sex", "mean", "chromosome_name").Rows, "chromosome_name", "Female", "Male")
	on_x, on_y := sex_chromosomes.Rows[0], sex_chromosomes.Rows[1]
	fmt.Printf("mean on X: female %.2f male %.2f; on Y: female %.2f male %.2f\n", on_x["Female"], on_x["Male"], on_y["Female"], on_y["Male"])
	csv("sex_chromosomes.csv", sex_chromosomes.Columns, sex_chromosomes.Rows)
	fmt.Printf("long again %d rows\n", len(longer(sex_chromosomes, []string{"Female", "Male"}, "gender", "mean").Rows))

	// Compare the times.
	var time_means []Record
	for _, g := range groups(rna, key("gene", "time")) {
		time_means = append(time_means, Record{"gene": g.Rows[0]["gene"], "time": fmt.Sprintf("time%v", g.Rows[0]["time"]), "mean_exp": mean(expression(g.Rows))})
	}
	rna_time := wider(time_means, "time", "mean_exp", "gene")
	fmt.Printf("rna_time %d rows, columns %s\n", len(rna_time.Rows), words(rna_time.Columns, " "))
	fold := Table{Columns: append(slices.Clone(rna_time.Columns), "time_8_vs_0", "time_8_vs_4")}
	for _, r := range rna_time.Rows {
		o := Record{}
		for k, v := range r {
			o[k] = v
		}
		o["time_8_vs_0"] = num(r["time8"]) / num(r["time0"])
		o["time_8_vs_4"] = num(r["time8"]) / num(r["time4"])
		fold.Rows = append(fold.Rows, o)
	}
	fmt.Printf("%v: day 8 / day 0 %.3f, day 8 / day 4 %.3f\n", fold.Rows[0]["gene"], fold.Rows[0]["time_8_vs_0"], fold.Rows[0]["time_8_vs_4"])
	fold_long := longer(fold, []string{"time_8_vs_0", "time_8_vs_4"}, "comparisons", "Fold_changes")
	fmt.Printf("fold changes long %d rows\n", len(fold_long.Rows))
	csv("rna_time.csv", fold.Columns, fold.Rows)

	// Join tables.
	rna_mini := Table{Columns: rna_exp.Columns, Rows: rna_exp.Rows[:10]}
	annot1 := read(bl, "data/annot1.csv")
	joined := outerJoin(rna_mini, annot1, "gene")
	fmt.Printf("rna_mini joined to annot1 %d rows, %d columns\n", len(joined.Rows), len(joined.Columns))
	csv("joined.csv", joined.Columns, joined.Rows)
	// annot2 names its gene column external_gene_name: rename it to join on gene.
	annot2 := read(bl, "data/annot2.csv")
	for i, c := range annot2.Columns {
		if c == "external_gene_name" {
			annot2.Columns[i] = "gene"
		}
	}
	for _, r := range annot2.Rows {
		r["gene"] = r["external_gene_name"]
		delete(r, "external_gene_name")
	}
	fmt.Printf("joined to annot2 %d rows\n", len(outerJoin(rna_mini, annot2, "gene").Rows))
	annot3 := read(bl, "data/annot3.csv")
	joined3 := outerJoin(rna_mini, annot3, "gene")
	var only []any
	for _, r := range where(joined3.Rows, func(r Record) bool { return r["sample"] == nil }) {
		only = append(only, r["gene"])
	}
	fmt.Printf("joined to annot3 %d rows; only in annot3: %s\n", len(joined3.Rows), words(only, " "))

	// Save the table.
	csv("rna_wide.csv", rna_wide.Columns, rna_wide.Rows)
	fmt.Println("saved dok3.csv infection_counts.csv seq_depth.csv biotypes.csv wide_filled.csv sex_chromosomes.csv rna_time.csv joined.csv rna_wide.csv")
}
