// BioContainers: run seqkit and samtools from your program, each in its own container, and check what they say
// against BioLang reading the same files, from Go. Needs Docker (or Podman, Singularity or Apptainer).
package main

import (
	"fmt"
	"log"
	"os"
	"slices"
	"strconv"
	"strings"

	biolang "github.com/oriclabs/biolang/sdk/go"
)

// must gives back the value, or stops the program on an error.
func must[T any](value T, err error) T {
	if err != nil {
		log.Fatal(err)
	}
	return value
}

func main() {
	// BIOLANG_LIBRARY is the path of the C library you downloaded.
	lib := must(biolang.Open(os.Getenv("BIOLANG_LIBRARY")))
	s := must(lib.Session())
	defer s.Close()

	// Step 1: find a container runtime
	runtime := must(s.ContainerAvailable())
	if runtime["runtime"] == nil {
		log.Fatal("No container runtime found: install Docker, Podman, Singularity or Apptainer, and start it.")
	}
	fmt.Printf("runtime: %v\n", runtime["runtime"])

	// Step 2: find the tools, and the versions this tutorial uses
	pinned := map[string]string{"seqkit": "2.14.0--hb192632_0", "samtools": "1.25--h9dcdb79_0"}
	for _, name := range []string{"seqkit", "samtools"} {
		info := must(s.BiocontainersInfo(name))
		var listed []string
		for _, v := range must(s.BiocontainersVersions(name)) {
			listed = append(listed, v.(map[string]any)["version"].(string))
		}
		found := "missing"
		if slices.Contains(listed, pinned[name]) {
			found = "listed"
		}
		// The description is Markdown; its line starting "> " says what the tool does.
		var what string
		for _, line := range strings.Split(info["description"].(string), "\n") {
			if strings.HasPrefix(line, "> ") {
				what = strings.TrimPrefix(line, "> ")
				break
			}
		}
		fmt.Printf("%v: %s\n", info["name"], what)
		fmt.Printf("  version %s: %s\n", pinned[name], found)
	}

	// Step 3: pull the images
	seqkit := must(s.ToolPull("seqkit", pinned["seqkit"]))["image"].(string)
	samtools := must(s.ToolPull("samtools", pinned["samtools"]))["image"].(string)
	fmt.Println(seqkit)
	fmt.Println(samtools)

	// Step 4: run seqkit on the reads
	run := must(s.ContainerRun(seqkit, "seqkit stats -T -a data/test_1.fastq.gz"))
	lines := strings.Split(strings.TrimSpace(run["stdout"].(string)), "\n")
	head, row := strings.Split(lines[0], "\t"), strings.Split(lines[1], "\t")
	field := func(name string) string { return row[slices.Index(head, name)] }
	number := func(name string) int64 { return must(strconv.ParseInt(field(name), 10, 64)) }
	fmt.Printf("seqkit: %s reads, %s bases, lengths %s to %s, GC %s%%\n",
		field("num_seqs"), field("sum_len"), field("min_len"), field("max_len"), field("GC(%)"))

	// Step 5: check it against BioLang
	stats := must(s.ReadStats("data/test_1.fastq.gz"))
	length := stats["length"].(map[string]any)
	gc := must(s.Round(stats["gc_content"].(float64)*100, 2)).(float64)
	fmt.Printf("read directly: %v reads, %v bases, lengths %v to %v, GC %v%%\n",
		stats["total_reads"], stats["total_bases"], length["min"], length["max"], gc)
	same := number("num_seqs") == stats["total_reads"] && number("sum_len") == stats["total_bases"] &&
		number("min_len") == length["min"] && number("max_len") == length["max"] &&
		must(strconv.ParseFloat(field("GC(%)"), 64)) == gc
	fmt.Printf("the same: %v\n", same)

	// Step 6: run samtools on the alignments, and check it too
	flags := strings.Split(must(s.ContainerRun(samtools, "samtools flagstat data/test.paired_end.sorted.bam"))["stdout"].(string), "\n")
	count := func(what string) int64 {
		i := slices.IndexFunc(flags, func(line string) bool { return strings.Contains(line, what) })
		return must(strconv.ParseInt(strings.Split(flags[i], " ")[0], 10, 64))
	}
	ours := must(s.Flagstat(must(s.ReadBam("data/test.paired_end.sorted.bam"))))
	fmt.Printf("samtools: %d reads, %d mapped, %d properly paired\n", count(" in total"), count(" mapped ("), count(" properly paired"))
	fmt.Printf("read directly: %v reads, %v mapped, %v properly paired\n", ours["total"], ours["mapped"], ours["proper_pair"])
	same = count(" in total") == ours["total"] && count(" mapped (") == ours["mapped"] && count(" properly paired") == ours["proper_pair"]
	fmt.Printf("the same: %v\n", same)

	// Step 7: save what the tools found
	// A Go map has no order, so the table is written with its columns named in order.
	table := biolang.Table{Columns: []string{"tool", "measure", "value"}, Rows: [][]any{
		{"seqkit", "reads", number("num_seqs")},
		{"seqkit", "bases", number("sum_len")},
		{"samtools", "reads", count(" in total")},
		{"samtools", "mapped", count(" mapped (")},
		{"samtools", "properly paired", count(" properly paired")},
	}}
	must(s.WriteCsv(table, "out/go-tools.csv"))
	fmt.Printf("saved %d rows\n", must(s.Nrow(must(s.ReadCsv("out/go-tools.csv")))))
}
