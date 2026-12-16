# Source map

Source: [Data visualization with ggplot2](https://datacarpentry.github.io/R-ecology-lesson/visualizing-ggplot.html), `episodes/visualizing-ggplot.Rmd` at `df7932244795d6341d7a305bfa6d53f7c721181e`. Compared with the published page on 2026-09-06. The notebook remains one page and preserves the previous grouped-summary cells in an appendix.

## Coverage

Setup loads the unchanged cleaned Portal CSV corresponding to `ratdat::complete_old`, reports the full structure/dimensions, and previews the observations. Plotting sections, theme/label changes, all challenge solutions, faceting, and export discussion follow source order. Deliberate syntax errors are explained rather than executed. The open-ended Challenge 4 has no source solution figure and is retained as an exercise.

The figure markers in lesson.bln and tests/figures.json provide a regression-tested inventory:

| Stage | Source R chunk | BioLang figure |
|---|---|---|
| 1 | `bare-plot` | A plot needs more than a dataset |
| 2 | `plot-with-axes` | Map weight and hindfoot length |
| 3 | `scatter-plot` | Add the point layer |
| 4 | `change-alpha` | Reveal overlap with transparency |
| 5 | `change-color` | Set a constant colour |
| 6 | `color-plot-type` | Adding another variable |
| 7 | `modify-points-challenge-answer` | Challenge 1: map shape to sex |
| 8 | `modify-color-challenge-answer` | Challenge 1 continued: map colour to year |
| 9 | `scale-viridis` | Change the discrete palette |
| 10 | `scale-log` | Change the weight scale |
| 11 | `blank-boxplot` | Map a categorical x axis |
| 12 | `boxplot` | Add boxplots |
| 13 | `boxplot-color` | Colour the outlines |
| 14 | `boxplot-fill` | Colour the interiors |
| 15 | `boxplot-label-wrap` | Wrap the category labels |
| 16 | `boxplot-points` | Add the raw observations |
| 17 | `boxplot-jitter` | Spread overlapping observations |
| 18 | `boxplot-outliers` | Avoid drawing outliers twice |
| 19 | `global-color` | Map colour across layers |
| 20 | `geom-color` | Map colour only to the points |
| 21 | `reverse-layers` | Reverse the layer order |
| 22 | `fill-na` | Remove the box fill |
| 23 | `violin-challenge-answer` | Challenge 2: change the geometry |
| 24 | `violin-challenge-answer-2` | Challenge 2 continued: colour and layer order |
| 25 | `unnamed chunk assigning and printing myplot` | Save a reusable plot definition |
| 26 | `theme-bw` | Apply a black-and-white theme |
| 27 | `text-size` | Enlarge the axis titles |
| 28 | `element-blank` | Remove the vertical grid lines |
| 29 | `legend-remove` | Remove the redundant legend |
| 30 | `labels` | Use reader-facing labels |
| 31 | `customizing-challenge-answer` | Challenge 3: title and subtitle |
| 32 | `facet-wrap` | Separate the sexes into panels |

## Plotting fidelity and explicit differences

- All 16,878 source rows and 13 columns are preserved. Scatter layers use the same 13,797 complete weight/hindfoot pairs; box, jitter, and violin layers use the same 14,145 observed hindfoot lengths. There is no synthetic data, imputation, point subsampling, or source-image input.
- The source represents unspecified sex as a blank string. The CSV parser represents its empty entries as `nil`; plotting maps those entries back to a blank category. The shape legend is blank/circle, F/triangle, M/square and retains all 13,797 complete pairs. Facet order is blank, F, M, including all 27 observations in the first, blank-labelled panel. Numerical oracle files call that category `NA` solely to identify the CSV missing entries; this is not its displayed label.
- Figures are generated as square SVGs in BioLang, matching the source's square figure aspect. Axes, log ticks, categorical ordering, colour/fill distinctions, layer ordering, outlier visibility, themes, text, and facets are implemented by the shared `layered_plot` core-runtime builtin. The notebook contains only data/source-style settings and ordered layer specifications; no SVG renderer or ecology-specific drawing function.
- Five-number box summaries use BioLang's type-7 quartiles and observed 1.5-IQR whiskers. All 20 pooled/faceted boxes are checked against base R.
- Violin density uses Gaussian kernels, `bw.nrd0`, 512 points spanning each group's observed minimum/maximum, and shared area scaling with width 0.9 category units. Every observation contributes to the direct kernel sum. R's binned FFT density and BioLang's direct Gaussian sum differ slightly; tests compare all 2,560 grid locations with a stated numerical tolerance, not a pixel-equality claim.
- ggplot2's continuous blue endpoints are interpolated in CIELAB. Discrete hue and viridis palettes follow the source.
- The source leaves `geom_jitter()` unseeded. Its exact random offsets cannot be recovered. BioLang uses fixed, record-ID-derived offsets within the same default displacement bounds, making comparisons reproducible without changing any measured value. The x/y axis range is fixed to the observed limits with 5% expansion; source jitter-dependent limits can differ slightly.
- Text uses a sans-serif font and source-style point sizes; browser/OS font metrics and antialiasing may differ. Long category labels intentionally remain unwrapped except where the source explicitly wraps them.
- The source repeats the violin solution in two challenges; both plotting cells remain. The `labels` example restores the vertical grid, as its actual R code does.
- Studio's existing Export SVG / Save PNG controls export the generated figure. The source's non-executed 8-by-6-inch JPEG command is explained rather than misrepresented as a working browser filesystem operation. Native SVG export is shown as a non-running example.

No published PNGs or precomputed R plot coordinates are loaded by the notebook. The CSVs under tests/ are independent numerical oracles and are not registry datasets or rendering inputs.

## Preserved Working with data appendix

| BioLang section | Upstream source |
|---|---|
| Load survey table | `episodes/working-with-data.Rmd`, cleaned survey CSV |
| Species/sex summary | Filter missing weight; group by species and sex; summarize mean and count |
| Ascending and descending order | `arrange(mean_weight)` and `arrange(desc(mean_weight))` |
| Exact checks | Prior 46-group reference assertions, unchanged |

The appendix remains the previously selected grouped-summary scope. It does not claim to cover that separate chapter's later mutation, time-series, reshaping, or export workflows.

## Reproducing checks

From this lesson's tests directory, run `Rscript reference.R` to regenerate the independent base-R oracles. From the lesson directory, run `node tests/verify-notebook.mjs <Studio runtime directory> [output directory]` to execute all 40 cells, verify all 32 figure outputs and point counts, and compare boxplot/density geometry. An output directory additionally receives generated SVGs for visual review.
