# Attribution and licence

This lesson adapts **Data visualization with ggplot2** and preserves the grouped-summary example from **Working with data**, in *Data Analysis and Visualization in R for Ecologists*, by The Carpentries contributors.

- [Visualization chapter](https://datacarpentry.github.io/R-ecology-lesson/visualizing-ggplot.html)
- [Working with data chapter](https://datacarpentry.github.io/R-ecology-lesson/working-with-data.html)
- [Source repository](https://github.com/datacarpentry/R-ecology-lesson)
- Pinned revision: `df7932244795d6341d7a305bfa6d53f7c721181e`
- Instructional material: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)
- Source example code: MIT; see [upstream licence](https://github.com/datacarpentry/R-ecology-lesson/blob/df7932244795d6341d7a305bfa6d53f7c721181e/LICENSE.md).

OriClabs translated the explanations and computations into BioLang and added numerical checks and browser regression tests. The shared `layered_plot` runtime library generates figures from the source observations at run time; the notebook contains only source settings and ordered layer specifications. No upstream figure files are bundled, embedded, or downloaded by the notebook. Plot titles and labels retain their source wording.

The source CSV is redistributed unchanged and checksum-pinned. It is the upstream cleaned 1977–1989 extract of the Portal Project teaching data; the upstream `episodes/data/generating_CSVs.R` builds the corresponding `complete_old` data. Data provenance and citations are retained in the manifest. See the source repository's author and citation records for full contributor credits.

Changes from R are explicitly identified in SOURCE_MAP.md, including reproducible rather than unseeded jitter, direct Gaussian density evaluation, and SVG/PNG export instead of the source's illustrative JPEG save command.
