// Importing and annotating the data: read counts of mouse cerebellum, the samples and the
// genes read from three files, checked against each other and kept together, as the course
// builds its SummarizedExperiment; then genes kept by type and looked up by their Entrez ID.
// Study GSE96870 (Blackmore and others, 2017): 22 samples, female and male mice, before and
// 4 and 8 days after influenza infection.
package main

import (
	"errors"
	"fmt"
	"log"
	"math"
	"os"
	"slices"
	"sort"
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

func mean(xs []float64) float64 {
	s := 0.0
	for _, x := range xs {
		s += x
	}
	return s / float64(len(xs))
}

func median(xs []float64) float64 {
	s := slices.Clone(xs)
	slices.Sort(s)
	h := len(s) / 2
	if len(s)%2 == 1 {
		return s[h]
	}
	return (s[h-1] + s[h]) / 2
}

// quantile is R's quantile, type 7.
func quantile(xs []float64, p float64) float64 {
	s := slices.Clone(xs)
	slices.Sort(s)
	h := float64(len(s)-1) * p
	lo := int(math.Floor(h))
	return s[lo] + (h-float64(lo))*(s[min(lo+1, len(s)-1)]-s[lo])
}

// column is one column of the rows, as text.
func column(rows []Record, name string) []string {
	out := make([]string, len(rows))
	for i, r := range rows {
		out[i] = fmt.Sprint(r[name])
	}
	return out
}

// cell writes a CSV cell: text in quotes when it holds a comma, a quote or a new line; a missing value empty.
func cell(value any) string {
	if value == nil {
		return ""
	}
	s := fmt.Sprint(value)
	if strings.ContainsAny(s, ",\"\n") {
		return `"` + strings.ReplaceAll(s, `"`, `""`) + `"`
	}
	return s
}

// writeCsv writes rows as CSV: a header, then one line per row.
func writeCsv(file string, columns []string, rows []Record) {
	var b strings.Builder
	b.WriteString(strings.Join(columns, ",") + "\n")
	for _, r := range rows {
		cells := make([]string, len(columns))
		for i, c := range columns {
			cells[i] = cell(r[c])
		}
		b.WriteString(strings.Join(cells, ",") + "\n")
	}
	if err := os.WriteFile(file, []byte(b.String()), 0o644); err != nil {
		log.Fatal(err)
	}
}

// Se is the experiment: counts, genes and samples kept together.
type Se struct {
	Assay        []Record
	AssayColumns []string
	RowData      []Record
	ColData      []Record
}

// makeSe, like SummarizedExperiment(), refuses parts that do not belong together.
func makeSe(assay []Record, assayColumns []string, rowData, colData []Record) (Se, error) {
	samples := slices.DeleteFunc(slices.Clone(assayColumns), func(c string) bool { return c == "gene" })
	if !slices.Equal(samples, column(colData, "sample")) {
		return Se{}, fmt.Errorf("the samples of the counts (%d) are not the samples of colData (%d)", len(samples), len(colData))
	}
	if !slices.Equal(column(assay, "gene"), column(rowData, "gene")) {
		return Se{}, errors.New("the genes of the counts are not the genes of rowRanges, in order")
	}
	return Se{assay, assayColumns, rowData, colData}, nil
}

func refused(_ Se, err error) string {
	if err != nil {
		return "refused: " + err.Error()
	}
	return "made"
}

func main() {
	// The BioLang C library: see Setup.
	library := must(biolang.Open(os.Getenv("BIOLANG_LIBRARY")))
	bl := must(library.Session())
	defer bl.Close()

	// Read the counts.
	// One row per gene, one column per sample. BioLang reads the files; Go holds them.
	countsTable := must(bl.ToTable(must(bl.ReadCsv("data/GSE96870_counts_cerebellum.csv"))))
	counts := countsTable.Records()
	countSamples := slices.DeleteFunc(slices.Clone(countsTable.Columns), func(c string) bool { return c == "gene" })
	fmt.Printf("counts %d genes x %d samples\n", len(counts), len(countSamples))

	// Read the sample information.
	coldataTable := must(bl.ToTable(must(bl.ReadCsv("data/GSE96870_coldata_cerebellum.csv"))))
	coldata := coldataTable.Records()
	fmt.Printf("coldata %d samples x %d columns\n", len(coldata), len(coldataTable.Columns)-1)

	// Read the gene information.
	// Where each gene lies, its Entrez ID, product and kind (gbkey).
	rowrangesTable := must(bl.ReadTsv("data/GSE96870_rowranges.tsv"))
	rowranges := rowrangesTable.Records()
	fmt.Printf("rowranges %d genes x %d columns\n", len(rowranges), len(rowrangesTable.Columns)-1)
	tally := map[string]int64{}
	for _, g := range rowranges {
		tally[g["gbkey"].(string)]++
	}
	kindNames := make([]string, 0, len(tally))
	for k := range tally {
		kindNames = append(kindNames, k)
	}
	sort.Strings(kindNames) // byte order
	kinds := make([]Record, len(kindNames))
	parts := make([]string, len(kindNames))
	for i, k := range kindNames {
		kinds[i] = Record{"gbkey": k, "genes": tally[k]}
		parts[i] = fmt.Sprintf("%s %d", k, tally[k])
	}
	fmt.Printf("kinds of gene: %s\n", strings.Join(parts, ", "))

	// Check that the names match.
	// The samples of the counts must be the samples of coldata, in the same order; the genes of
	// the counts the genes of rowranges.
	fmt.Printf("samples in the same order: %t\n", slices.Equal(countSamples, column(coldata, "sample")))
	fmt.Printf("genes in the same order: %t\n", slices.Equal(column(counts, "gene"), column(rowranges, "gene")))
	// If they were not, this puts coldata in the counts' order.
	ordered := make([]Record, len(countSamples))
	for i, s := range countSamples {
		ordered[i] = coldata[slices.IndexFunc(coldata, func(r Record) bool { return r["sample"] == s })]
	}
	coldata = ordered
	fmt.Printf("samples in the same order now: %t\n", slices.Equal(countSamples, column(coldata, "sample")))

	// Put them together.
	se := must(makeSe(counts, countsTable.Columns, rowranges, coldata))
	fmt.Printf("se %d genes x %d samples\n", len(se.Assay), len(se.ColData))
	// Too few samples, or the genes in another order, are refused.
	fmt.Println(refused(makeSe(counts, countsTable.Columns, rowranges, coldata[:3])))
	moved := append(slices.Clone(rowranges[1:]), rowranges[0])
	fmt.Println(refused(makeSe(counts, countsTable.Columns, moved, coldata)))

	// Look inside.
	first := make([]string, 6)
	for i, s := range countSamples[:6] {
		first[i] = fmt.Sprint(se.Assay[0][s])
	}
	fmt.Printf("first gene %v: %s\n", se.Assay[0]["gene"], strings.Join(first, " "))
	// Better sample names, of sex, day and mouse, and groups in the course's order.
	groups := []string{"Female_Day0", "Male_Day0", "Female_Day4", "Male_Day4", "Female_Day8", "Male_Day8"}
	colData := make([]Record, len(se.ColData))
	for i, s := range se.ColData {
		r := Record{}
		for k, v := range s {
			r[k] = v
		}
		r["Label"] = fmt.Sprintf("%v_%v_%v", s["sex"], s["time"], s["mouse"])
		r["Group"] = fmt.Sprintf("%v_%v", s["sex"], s["time"])
		colData[i] = r
	}
	// A stable sort, so samples of one group keep their order.
	sort.SliceStable(colData, func(a, b int) bool {
		return slices.Index(groups, colData[a]["Group"].(string)) < slices.Index(groups, colData[b]["Group"].(string))
	})
	assayColumns := append([]string{"gene"}, column(colData, "sample")...)
	assay := make([]Record, len(se.Assay))
	for i, g := range se.Assay {
		r := Record{}
		for _, c := range assayColumns {
			r[c] = g[c]
		}
		assay[i] = r
	}
	se = Se{assay, assayColumns, se.RowData, colData}
	fmt.Printf("labels in order: %s\n", strings.Join(column(se.ColData, "Label"), " "))

	// Answer the course's questions.
	// How many samples are infected; the mean count of the first 500 genes in the infected and
	// the other samples; how many female samples are infected and from day 8.
	var infected, others []string
	female8 := 0
	for _, s := range se.ColData {
		switch s["infection"] {
		case "InfluenzaA":
			infected = append(infected, s["sample"].(string))
		case "NonInfected":
			others = append(others, s["sample"].(string))
		}
		if s["sex"] == "Female" && s["infection"] == "InfluenzaA" && s["time"] == "Day8" {
			female8++
		}
	}
	fmt.Printf("InfluenzaA %d, NonInfected %d\n", len(infected), len(others))
	first500 := se.Assay[:500]
	rowMeans := func(samples []string) []float64 {
		out := make([]float64, len(first500))
		for i, g := range first500 {
			values := make([]float64, len(samples))
			for j, s := range samples {
				values[j] = num(g[s])
			}
			out[i] = mean(values)
		}
		return out
	}
	summaryOf := func(v []float64) string {
		return fmt.Sprintf("min %.2f q1 %.2f median %.2f mean %.2f q3 %.2f max %.2f",
			slices.Min(v), quantile(v, 0.25), median(v), mean(v), quantile(v, 0.75), slices.Max(v))
	}
	meansInfected := rowMeans(infected)
	meansNoninfected := rowMeans(others)
	fmt.Printf("infected: %s\n", summaryOf(meansInfected))
	fmt.Printf("not infected: %s\n", summaryOf(meansNoninfected))
	fmt.Printf("female, infected, day 8: %d\n", female8)

	// Keep the mRNA genes.
	var keep []int
	for i, g := range se.RowData {
		if g["gbkey"] == "mRNA" {
			keep = append(keep, i)
		}
	}
	fmt.Printf("mRNA genes %d x %d samples\n", len(keep), len(se.ColData))

	// Look up genes.
	// org.Mm.eg.db's mapIds() gives a gene's symbol from its Entrez ID; the course's gene table
	// has both, so it answers the same.
	var symbol []string
	for _, g := range rowranges {
		if fmt.Sprint(g["ENTREZID"]) == "497097" {
			symbol = append(symbol, g["gene"].(string))
		}
	}
	fmt.Printf("Entrez 497097 is %s\n", strings.Join(symbol, " "))
	// The other names of the first six human genes of the hgu95av2 chip, from NCBI Gene: the first,
	// the last and all of them, as mapIds() gives them with multiVals first, last and list.
	keys := []any{"10", "100", "1000", "10000", "100008586", "10001"}
	// The annotation package lists a gene's other names in byte order, then its symbol.
	for _, record := range must(bl.NcbiSummary(keys, "gene")) {
		g := record.(map[string]any)
		var names []string
		for _, a := range strings.Split(g["otheraliases"].(string), ", ") {
			if a != "" {
				names = append(names, a)
			}
		}
		sort.Strings(names)
		names = append(names, g["name"].(string))
		fmt.Printf("  %v: first %s, last %s, all %s\n", g["uid"], names[0], names[len(names)-1], strings.Join(names, " "))
	}

	// Save the results.
	writeCsv("samples.csv", []string{"sample", "Label", "Group", "sex", "time", "infection", "mouse"}, se.ColData)
	writeCsv("gene_types.csv", []string{"gbkey", "genes"}, kinds)
	fmt.Println("saved samples.csv gene_types.csv")
}
