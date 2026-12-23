# Which motifs do the enhancers share?

**The question.** H3K27ac marks thousands of enhancers in the normal cortex. Which short patterns of letters do their sequences
have in common, and which proteins bind such patterns?

**Why it matters.** The histone mark says that an enhancer is active, not what made it so. Proteins called transcription factors
do that, and each prefers its own pattern, a **motif**. A motif that is common in the enhancers hints at the proteins at work.

**The goal.** Collect the sequences of the enhancers, find motifs in them that chance does not explain, and compare these with the
motifs of known proteins. Then judge the motif that the course chose.

## What you will learn

- Turn peaks into sequences.
- Find motifs that are more common than in shuffled sequences.
- Read a sequence logo.
- Compare a motif with those of known proteins.
- Tell whether a motif is there at all from what it looks like.

## Data

| File | What it holds |
|---|---|
| `WT_H3K27ac_ChIPseq_REP1_peaks.narrowPeak` and two more | the peaks of the three normal (WT) samples |
| `TxDb.Mmusculus.UCSC.mm10.knownGene_3.10.0.tar.gz` | where the genes of the mouse lie, 25 MB |
| `chr1.fa.gz`, `chr2.fa.gz`, `chr3.fa.gz` | the sequences of three mouse chromosomes, 173 MB in all |
| `HOCOMOCOv11_core_MOUSE_mono_meme_format.meme` | the motifs of 356 mouse proteins, from HOCOMOCO |
| `STREME_Results.html` | the course's own results, 3 MB |

The course looks for motifs with a web page, STREME of the MEME Suite, and compares them with another, Tomtom. BioLang does
both itself. The R program runs STREME and Tomtom themselves.

## Step: Find the regions that at least two replicates share.

The peaks are merged as in the lesson *How many peaks do replicates share?* 77,309 regions are in two replicates or more.

A motif has about ten letters. In a region of 10,000 it is hard to find, so only regions of 1,000 bases or less are kept, 48,786 of them.

## Step: Leave out the promoters.

Regions within 3,000 bases of the start of a gene are dropped, as in the lesson *Where are the peaks?* 39,370 remain. Most of them
are enhancers.

## Step: Read their sequences.

The whole genome is a large download, so this lesson uses chromosomes 1 to 3: 8,251 regions with 4.2 million letters. STREME
itself takes no more than 4 million by default. It leaves out regions at random until it is there.

One trap: a BED file counts positions from 0, R's GRanges from 1. The course's package does not convert the starts, so in R every region looks one base
longer than it is. Written back to a file, the numbers are right again. Its limit of 1,000 bases is really 999, and all programs here use that.

## Step: Look for motifs that shuffled sequences do not have.

Some patterns are common only because their letters are. So every sequence is shuffled, but in such a way that each word of three
letters stays as common as it was. A motif counts if more real sequences have it than shuffled ones.

The search looks at many thousands of patterns and keeps the best, so its own count is too good. That is why a tenth of the
sequences is **held out**: they play no part in the search and only test what it found. The **E-value** is the p-value of that test times
the number of motifs. Below 0.05, a motif is unlikely to be chance.

44 motifs are found and 19 have an E-value below 0.05. Look at the list before you think of proteins:

| Motif | What it is |
|---|---|
| `AAAAAAAAAAAAAAA`, `CACACACACACACAC`, `AGGAAGGAAGGAAGG` | simple repeats, common everywhere in the genome |
| `CCTGCCTCTGCCTCC`, `GCCAGCCTGGTCTAC`, `CCTTTAATCCCAGCA` | probably pieces of mobile elements, copied all over the genome |
| `CCCCCCCCACCCC` | runs of C, which proteins such as MAZ also bind |
| `AACAAAGAA` | the motif of SOX proteins |
| `ACAGATGGC` | an E-box, `CANNTG` |

Shuffled sequences have no repeats, so repeats always stand out. They are real, but they say little about enhancers.

## Step: Compare the motifs with those of known proteins.

Each motif is laid over each of the 356 known ones, in every position and on both strands. The best place gives a p-value: how often
a chance motif would fit as well. Times 356, that is the E-value of the fit.

`ACAGATGGC` is most like NDF1, then NGN2, NDF2 and ATOH1. NDF1 (NeuroD1) and NGN2 (neurogenin 2) turn young cells of the cortex into
neurons.

## Step: Draw the motif above the proteins it fits.

In a **sequence logo** the height of a column says how sure the letter is: 2 bits is always the same letter, 0 is any. All four share
`CAGATG`. OLIG2, which the course names too, has the same core but is less strict, and its fit has an E-value of 0.226. That is no
better than chance.

## Step: Count the words of the E-box.

A check with no search and no statistics: count the regions with each kind of E-box, before and after shuffling.

| Word | Regions | Shuffled | Ratio |
|---|---|---|---|
| `CAGATG` | 3,316 | 2,742 | 1.21 |
| `CAAATG` | 2,937 | 2,375 | 1.24 |
| `CACGTG` | 579 | 439 | 1.32 |
| `CAGCTG` | 2,349 | 2,521 | 0.93 |
| `CAGGTG` | 2,204 | 2,813 | 0.78 |

Each shuffle gives slightly other numbers. In 60 of them `CAGATG` was in 2,842 regions on average, give or take 37. The real 3,316 is a sixth more, and far
beyond chance. It is not a rule of all E-boxes: `CAGGTG` is rarer than expected.

And it is no large effect. A third of the shuffled regions have the word too, so a `CAGATG` in one region proves nothing about that region.

## Step: Find what fits other proteins of the cortex.

The list has more than the E-box. For each protein, this is the found motif that fits best:

| Protein | Motif | E-value of the fit | E-value of the motif |
|---|---|---|---|
| NDF1 | `ACAGATGGC` | 2.3e-5 | 1.6e-6 |
| SOX4 | `AACAAAGAA` | 2.5e-4 | 6.1e-16 |
| RFX2 | `CCATGGCAACC` | 2.0e-8 | 1.5 |
| PO2F2 | `ATGCTAAT` | 0.013 | 0.17 |
| NFIC | `ACTTGGCA` | 0.12 | 1.0 |
| LHX2 | `TAATTACA` | 1.5 | 3.9 |

A finding needs **both** numbers to be small. Only the E-box and the SOX motif pass here. The RFX motif looks exactly like the known one, but on
these three chromosomes it is not surely more common than in shuffled sequences.

A name in the table stands for a family. Proteins of one family bind almost the same letters, so a motif cannot say which of them is
there. PO2F2 is not known from the cortex, but its relatives BRN1 and BRN2 are.

## Step: Ask the same of the course's motif.

The course picks motif 37 of its report, `AGACAGATGG`, and finds NDF1, ATOH1 and OLIG2 among its best matches. We get the same: NDF1 is first with an
E-value of 6.1e-5, ATOH1 third with 5.2e-4. OLIG2 is eighth, with 0.064.

But the course does not mention the other number. **In its own report the motif has an E-value of 0.66.** By that, it is no more common in the
enhancers than in shuffled sequences, and nothing should have been built on it. A motif that looks like a known one is not yet a motif of your
data.

The reason is most likely the input. The report's longest region has 9,304 bases, so it was not made with the regions the course's own code
gives, which stop at 1,000. We tried it: without the limit, chromosomes 1 to 3 have 11,420 regions, 4,756 of them drawn at random fill the 4 million
letters, and the E-value of the E-box rises from 1.6e-6 to 0.076. Do as the course says and the E-box is significant, here and with STREME itself.
The course's conclusion holds. The evidence it shows for it does not.

## Common mistakes

- **Reading only the match.** Check first that the motif is enriched, then what it looks like.
- **Taking the first motif of the list.** The strongest are often repeats.
- **Naming one protein.** A motif points to a family. Which member it is needs other data, such as which genes are expressed.
- **Using long regions.** The motif drowns.
- **Expecting the same list twice.** Shuffling and holding out use random numbers. With three other seeds this program found 22, 25 and 40 motifs,
  not 44. The E-box was among the significant ones each time.

## Your own data

1. Keep short regions, best centred on the peak. For a transcription factor, 100 to 200 bases are enough.
2. Say what the regions are compared with. Shuffled sequences are easy to have. Other regions of the same kind, such as enhancers
   that did not change, ask a sharper question: give them as `against`.
3. Set the seed and write it down. Then try others.
4. Report the E-value of the motif and of the match.

## Exercises

1. In the course's report, how many of the 61 motifs have an E-value below 0.05?
2. One of these is `17-ATGCAAATGA`. Which known protein's motif is it most like, and is it a better choice than motif 37?
