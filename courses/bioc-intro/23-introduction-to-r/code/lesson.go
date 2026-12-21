// Introduction to R, in Go with BioLang: values, names, functions, vectors, missing
// values, sequences and random numbers, as the course's episode works through them.
// No data file: every value is typed in or drawn at random, as the course does.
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

// words writes values joined by spaces.
func words[T any](xs []T) string {
	parts := make([]string, len(xs))
	for i, x := range xs {
		parts[i] = fmt.Sprint(x)
	}
	return strings.Join(parts, " ")
}

// where keeps the values for which test is true.
func where[T any](xs []T, test func(T) bool) []T {
	var kept []T
	for _, x := range xs {
		if test(x) {
			kept = append(kept, x)
		}
	}
	return kept
}

// apply gives f of each value.
func apply[T, U any](xs []T, f func(T) U) []U {
	out := make([]U, len(xs))
	for i, x := range xs {
		out[i] = f(x)
	}
	return out
}

// seq gives the whole numbers from `from` up to, not including, `to`, `by` apart.
func seq(from, to, by int) []int {
	var out []int
	for i := from; i < to; i += by {
		out = append(out, i)
	}
	return out
}

// repeat gives xs, `times` times over.
func repeat[T any](xs []T, times int) []T {
	var out []T
	for t := 0; t < times; t++ {
		out = append(out, xs...)
	}
	return out
}

func mean(xs []float64) float64 {
	sum := 0.0
	for _, x := range xs {
		sum += x
	}
	return sum / float64(len(xs))
}

// sd is the sample standard deviation, divided by n - 1.
func sd(xs []float64) float64 {
	m, sum := mean(xs), 0.0
	for _, x := range xs {
		sum += (x - m) * (x - m)
	}
	return math.Sqrt(sum / float64(len(xs)-1))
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

// floats gives the numbers of a list BioLang returned.
func floats(list []any) []float64 {
	return apply(list, func(v any) float64 { return v.(float64) })
}

// ints gives the whole numbers of a list BioLang returned.
func ints(list any) []int64 {
	return apply(list.([]any), func(v any) int64 { return v.(int64) })
}

func main() {
	// The BioLang C library: see Setup.
	library := must(biolang.Open(os.Getenv("BIOLANG_LIBRARY")))
	bl := must(library.Session())
	defer bl.Close()

	// Do arithmetic.
	fmt.Printf("3 + 5 = %d\n", 3+5)
	fmt.Printf("12 / 7 = %.6f\n", 12.0/7)

	// Create objects.
	weight_kg := 55.0
	fmt.Printf("weight_kg %v, in pounds %.1f\n", weight_kg, 2.2*weight_kg)
	weight_kg = 57.5
	weight_lb := 2.2 * weight_kg
	fmt.Printf("weight_kg %.1f, weight_lb %.1f\n", weight_kg, weight_lb)
	// The course's quiz: which values do mass and age end with?
	mass := 47.5
	age := 122
	mass = mass * 2.0
	age = age - 20
	mass_index := mass / float64(age)
	fmt.Printf("mass %.1f age %d mass_index %.6f\n", mass, age, mass_index)

	// Call functions.
	fmt.Printf("round(3.14159) %d\n", int(math.Round(3.14159)))
	fmt.Printf("round(3.14159, 2) %v\n", math.Round(3.14159*100)/100)

	// Make vectors.
	weight_g := []int{50, 60, 65, 82}
	molecules := []string{"dna", "rna", "protein"}
	fmt.Printf("weight_g %s (%d values)\n", words(weight_g), len(weight_g))
	fmt.Printf("molecules %s (%d values)\n", words(molecules), len(molecules))
	weight_g = append(append([]int{30}, weight_g...), 90)
	fmt.Printf("weight_g %s\n", words(weight_g))

	// See how types mix.
	// R turns a vector of mixed values into one type; a Go slice of any keeps each value's own.
	// BioLang's typeof() names each value's type once it is in BioLang.
	num_char := []any{1, 2, 3, "a"}
	num_logical := []any{1, 2, 3, true, false}
	char_logical := []any{"a", "b", "c", true}
	tricky := []any{1, 2, 3, "4"}
	names := []string{"num_char", "num_logical", "char_logical", "tricky"}
	for k, values := range [][]any{num_char, num_logical, char_logical, tricky} {
		fmt.Printf("%s types %s\n", names[k], words(apply(values, func(v any) string { return must(bl.Typeof(v)) })))
	}

	// Pick values.
	// Go counts from 0: R's molecules[2] is molecules[1] here.
	molecules = []string{"dna", "rna", "peptide", "protein"}
	at := func(i int) string { return molecules[i] }
	fmt.Printf("second %s; third and second %s\n", molecules[1], words(apply([]int{2, 1}, at)))
	fmt.Printf("more %s\n", words(apply([]int{0, 1, 2, 1, 0, 3}, at)))
	without := func(drop ...int) []string {
		return apply(where(seq(0, len(molecules), 1), func(i int) bool { return !slices.Contains(drop, i) }), at)
	}
	fmt.Printf("all but the first %s; all but the 1st and 3rd %s\n", words(without(0)), words(without(0, 2)))
	weight_g = []int{21, 34, 39, 54, 55}
	keep := []bool{true, false, true, true, false}
	masked := apply(where(seq(0, 5, 1), func(i int) bool { return keep[i] }), func(i int) int { return weight_g[i] })
	fmt.Printf("by a mask %s\n", words(masked))
	fmt.Printf("tests %s\n", words(apply(weight_g, func(w int) bool { return w > 50 })))
	fmt.Printf("above 50 %s\n", words(where(weight_g, func(w int) bool { return w > 50 })))
	fmt.Printf("below 30 or above 50 %s\n", words(where(weight_g, func(w int) bool { return w < 30 || w > 50 })))
	fmt.Printf("at least 30 and 21 %d values\n", len(where(weight_g, func(w int) bool { return w >= 30 && w == 21 })))
	molecules = []string{"dna", "rna", "protein", "peptide"}
	wanted := []string{"rna", "dna", "metabolite", "peptide", "glycerol"}
	isWanted := func(m string) bool { return slices.Contains(wanted, m) }
	fmt.Printf("rna or dna %s\n", words(where(molecules, func(m string) bool { return m == "rna" || m == "dna" })))
	fmt.Printf("in the list %s\n", words(apply(molecules, isWanted)))
	fmt.Printf("those %s\n", words(where(molecules, isWanted)))

	// Compare text.
	// Text is compared letter by letter: "four" comes after "five" as "o" comes after "i".
	fmt.Printf("\"four\" > \"five\" %v\n", "four" > "five")

	// Name the values.
	// R's named vector is a Go map: each value is reached by its name. A map has no order,
	// so the names are kept in a slice of their own.
	x := map[string]int{"A": 1, "B": 5, "C": 3, "D": 5, "E": 10}
	x_names := []string{"A", "B", "C", "D", "E"}
	fmt.Printf("names %s\n", words(x_names))
	fmt.Printf("A and C %d %d\n", x["A"], x["C"])

	// Handle missing values.
	// NaN stands for a missing value here: leave it out before computing, as na.rm = TRUE does.
	NA := math.NaN()
	given := func(h float64) bool { return !math.IsNaN(h) }
	heights := []float64{2, 4, 4, NA, 6}
	present := where(heights, given)
	fmt.Printf("mean %.1f max %v without the missing value\n", mean(present), slices.Max(present))
	heights = []float64{63, 69, 60, 65, NA, 68, 61, 70, 61, 59, 64, 69, 63, 63, NA, 72, 65, 64, 70, 63, 65}
	heights_no_na := where(heights, given)
	fmt.Printf("%d heights, median %.1f, above 67: %d\n", len(heights_no_na), median(heights_no_na),
		len(where(heights_no_na, func(h float64) bool { return h > 67 })))

	// Make sequences.
	fmt.Printf("three zeros %s; two false %s\n", words(repeat([]int{0}, 3)), words(repeat([]bool{false}, 2)))
	fmt.Printf("rep(-1, 5) %s\n", words(repeat([]int{-1}, 5)))
	fmt.Printf("rep(c(1, 2, 3), 5) %s\n", words(repeat([]int{1, 2, 3}, 5)))
	var each []int
	for _, v := range []int{1, 2, 3} {
		each = append(each, repeat([]int{v}, 5)...)
	}
	fmt.Printf("each 5 times %s\n", words(each))
	fmt.Printf("seq(1, 20, by = 2) %s\n", words(seq(1, 21, 2)))
	fmt.Printf("1:5 %s\n", words(seq(1, 6, 1)))
	// R's seq(1, 20, length.out = 3): three numbers spaced evenly from 1 to 20.
	fmt.Printf("three from 1 to 20 %s\n", words(apply(seq(0, 3, 1), func(i int) string {
		return fmt.Sprintf("%.1f", 1+float64(i)*(20-1)/2)
	})))

	// Draw random numbers.
	// A seed makes the draws the same every run. BioLang's generator is not R's: the numbers
	// differ from the course's, but every language here gets BioLang's.
	must(bl.SetSeed(123))
	first := ints(must(bl.Sample(seq(1, 11, 1), 10)))
	must(bl.SetSeed(123))
	again := ints(must(bl.Sample(seq(1, 11, 1), 10)))
	sorted := slices.Clone(first)
	slices.Sort(sorted)
	all := slices.Equal(sorted, apply(seq(1, 11, 1), func(i int) int64 { return int64(i) }))
	fmt.Printf("the same seed, the same order: %v; all of 1 to 10: %v\n", slices.Equal(first, again), all)
	must(bl.SetSeed(1))
	with_replacement := apply(seq(0, 10, 1), func(int) int64 { return must(bl.RandomInt(1, 5)) })
	inRange := len(where(with_replacement, func(v int64) bool { return v >= 1 && v <= 5 })) == len(with_replacement)
	fmt.Printf("ten draws from 1 to 5, all in range: %v\n", inRange)
	must(bl.SetSeed(1))
	n01 := must(bl.Rnorm(1000))
	n100 := must(bl.Rnorm(1000, 100, 5))
	a, b := floats(n01), floats(n100)
	fmt.Printf("N(0, 1) mean %.2f sd %.2f; N(100, 5) mean %.1f sd %.1f\n", mean(a), sd(a), mean(b), sd(b))
	must(bl.SaveSvg(must(bl.Density(n01, map[string]any{"title": "", "xlab": "N(0, 1)", "theme": "base"})), "normal_0_1.svg"))
	must(bl.SaveSvg(must(bl.Density(n100, map[string]any{"title": "", "xlab": "N(100, 5)", "theme": "base"})), "normal_100_5.svg"))
	fmt.Println("saved normal_0_1.svg normal_100_5.svg")
}
