// Objects, types and vectors: the first steps of the course, in Go with BioLang.
// No data file: every value is typed in, as the course does.
package main

import (
	"fmt"
	"log"
	"math"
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

// words writes values joined by spaces; a missing value (nil) is NA.
func words[T any](xs []T) string {
	parts := make([]string, len(xs))
	for i, x := range xs {
		if p, ok := any(x).(*string); ok {
			if p == nil {
				parts[i] = "NA"
			} else {
				parts[i] = *p
			}
			continue
		}
		parts[i] = fmt.Sprint(x)
	}
	return strings.Join(parts, " ")
}

// str is a value that can be missing: a pointer to a string, or nil.
func str(s string) *string { return &s }

func main() {
	// The BioLang C library: see Setup.
	library := must(biolang.Open(os.Getenv("BIOLANG_LIBRARY")))
	bl := must(library.Session())
	defer bl.Close()

	// Create objects.
	// `:=` gives a value a name. The course writes `first_value <- 1`.
	first_value := 1
	human_chr_number := 23
	gene_name := "pten"
	ensemble_url := "ftp://ftp.ensemblgenomes.org/pub/bacteria/release-39/fasta/bacteria_5_collection/escherichia_coli_b_str_rel606/"
	// Go stops at a name that is never used: these two are not used again.
	_, _ = first_value, ensemble_url
	human_diploid_chr_num := 2 * human_chr_number
	fmt.Printf("human_diploid_chr_num %d\n", human_diploid_chr_num)
	// A name can be given a new value; the old one is gone.
	gene_name = "tp53"
	fmt.Printf("gene_name %s\n", gene_name)

	// Find the type of an object.
	// BioLang's typeof() names the type each value has once it is in BioLang.
	chromosome_name := "chr02"
	od_600_value := 0.47
	chr_position := "1001701"
	spock := true
	fmt.Printf("types %s %s %s %s\n", must(bl.Typeof(chromosome_name)), must(bl.Typeof(od_600_value)),
		must(bl.Typeof(chr_position)), must(bl.Typeof(spock)))

	// Do arithmetic.
	golden := (1 + math.Pow(5, 0.5)) / 2
	fmt.Printf("golden ratio %.6f\n", golden)
	fmt.Printf("human_chr_number times 2 %d\n", human_chr_number*2)
	fmt.Printf("rounded %v\n", math.Round((1+math.Sqrt(5))/2*1000)/1000)

	// Make vectors.
	// R's vector is a Go slice: []T{ ... } instead of c( ... ).
	snp_genes := []*string{str("OXTR"), str("ACTN3"), str("AR"), str("OPRM1")}
	fmt.Printf("snp_genes %d: %s\n", len(snp_genes), words(snp_genes))
	snps := []string{"rs53576", "rs1815739", "rs6152", "rs1799971"}
	snp_chromosomes := []string{"3", "11", "X", "6"}
	snp_positions := []int{8762685, 66560624, 67545785, 154039662}

	// Pick values by their position.
	// Go counts from 0, R from 1: R's snps[3] is snps[2] here.
	fmt.Printf("third %s\n", snps[2])
	fmt.Printf("first to third %s\n", words(snps[0:3]))
	var picked []string
	for _, i := range []int{0, 2, 3} {
		picked = append(picked, snps[i])
	}
	fmt.Printf("first, third and fourth %s\n", words(picked))

	// Add and remove values.
	snp_genes = append(slices.Clone(snp_genes), str("CYP1A1"), str("APOA5"))
	fmt.Printf("added %s\n", words(snp_genes))
	// R's snp_genes[-6] leaves out the sixth value.
	snp_genes = slices.Clone(snp_genes[0:5])
	fmt.Printf("removed %s\n", words(snp_genes))
	// R fills the gap with NA when it puts a value at position 7: Go's missing value here is nil.
	snp_genes = append(snp_genes, nil, str("APOA5"))
	fmt.Printf("with a gap %s\n", words(snp_genes))

	// Pick values by a test.
	var big, above []int
	var tests []bool
	for i, p := range snp_positions {
		tests = append(tests, p > 100000000)
		if p > 100000000 {
			big = append(big, p)
			above = append(above, i+1)
		}
	}
	fmt.Printf("above 100 Mb %s\n", words(big))
	fmt.Printf("tests %s\n", words(tests))
	fmt.Printf("position of those %s (counted from 1, as R does)\n", words(above))
	snp_marker_cutoff := 100000000
	var cut []int
	for _, p := range snp_positions {
		if p > snp_marker_cutoff {
			cut = append(cut, p)
		}
	}
	fmt.Printf("above the cutoff %s\n", words(cut))

	// Find missing values and members.
	var missing, member []bool
	for _, g := range snp_genes {
		missing = append(missing, g == nil)
	}
	for _, g := range []string{"ACTN3", "APOA5", "actn3"} {
		member = append(member, slices.ContainsFunc(snp_genes, func(s *string) bool { return s != nil && *s == g }))
	}
	fmt.Printf("missing %s\n", words(missing))
	fmt.Printf("in snp_genes %s\n", words(member))

	// Grow the vectors together.
	snps = append(snps, "rs662799")
	snp_chromosomes = append(snp_chromosomes, "11")
	snp_positions = append(snp_positions, 116792991)
	fmt.Printf("snps %s\n", words(snps))
	fmt.Printf("snp_chromosomes %s\n", words(snp_chromosomes))
	fmt.Printf("snp_positions %s\n", words(snp_positions))
	snp_genes = append(slices.Delete(slices.Clone(snp_genes), 4, 5), nil, nil)
	fmt.Printf("snp_genes %s\n", words(snp_genes))
	// R turns a mix of text and numbers into text; a Go slice of any keeps each value's type.
	combined := []any{*snp_genes[0], snps[0], snp_chromosomes[0], snp_positions[0]}
	fmt.Printf("combined %s\n", words(combined))

	// Keep related vectors together.
	// R's named list is a Go struct: each field is reached by its name.
	snp_data := struct {
		genes          []*string
		refference_snp []string
		chromosome     []string
		position       []int
	}{snp_genes, snps, snp_chromosomes, snp_positions}
	fmt.Printf("position %s\n", words(snp_data.position))
	fmt.Printf("first position %d\n", snp_data.position[0])
}
