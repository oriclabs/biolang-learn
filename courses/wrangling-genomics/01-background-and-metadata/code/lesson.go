// Background and metadata: what the course's table says about the clones of the Ara-3
// population of the E. coli long-term evolution experiment, one row a clone, and which three
// of them the course goes on to work with.
package main

import (
	"fmt"
	"log"
	"os"
	"slices"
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

func main() {
	// The BioLang C library: see Setup.
	library := must(biolang.Open(os.Getenv("BIOLANG_LIBRARY")))
	bl := must(library.Session())
	defer bl.Close()

	// Read the metadata.
	table := must(bl.ReadCsv("data/Ecoli_metadata_composite.csv")).(biolang.Table)
	meta := table.Records()

	fmt.Printf("rows %d columns %d\n", len(meta), len(table.Columns))
	fmt.Printf("columns %s\n", strings.Join(table.Columns, " "))

	// How many generations are there?
	counts := map[int64]int{}
	var generations []int64
	for _, m := range meta {
		g := m["generation"].(int64)
		if counts[g] == 0 {
			generations = append(generations, g)
		}
		counts[g]++
	}
	slices.Sort(generations)

	fmt.Printf("generations %d, from %d to %d\n", len(generations), generations[0], generations[len(generations)-1])

	// How many clones use citrate, and how many are mutators?
	cit, mutators := 0, 0
	for _, m := range meta {
		if m["cit"] == "plus" {
			cit++
		}
		if m["mutator"] == "plus" {
			mutators++
		}
	}

	fmt.Printf("citrate+ %d\n", cit)
	fmt.Printf("mutators %d\n", mutators)

	// Which three clones does the course work with?
	runs := []any{"SRR2589044", "SRR2584863", "SRR2584866"}
	keep := []string{"run", "strain", "generation", "mutator", "cit", "read_type", "read_length", "sequencing_depth"}
	three := biolang.Table{Columns: keep}
	for _, m := range meta {
		if slices.Contains(runs, m["run"]) {
			row := make([]any, len(keep))
			for i, k := range keep {
				row[i] = m[k]
			}
			three.Rows = append(three.Rows, row)
		}
	}
	slices.SortFunc(three.Rows, func(a, b []any) int { return int(a[2].(int64) - b[2].(int64)) })

	for _, m := range three.Rows {
		fmt.Printf("%v %v generation %v mutator %v %v %v bp depth %v\n", m[0], m[1], m[2], m[3], m[5], m[6], m[7])
	}

	// Save the results.
	counted := biolang.Table{Columns: []string{"generation", "clones"}}
	for _, g := range generations {
		counted.Rows = append(counted.Rows, []any{g, counts[g]})
	}
	must(bl.WriteCsv(counted, "generations.csv"))

	must(bl.WriteCsv(three, "samples.csv"))
}
