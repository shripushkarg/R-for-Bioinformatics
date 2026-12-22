# R for Bioinformatics

Coursework from [BF591 at Boston University](https://bu-bioinfo.github.io/r-for-biological-sciences/), working up from base R to differential expression and Shiny.

| Folder | Topics |
|---|---|
| [`base-r`](base-r) | Vectors, matrices, writing functions |
| [`tidyverse-basics`](tidyverse-basics) | Reading, reshaping and summarizing expression data and metadata |
| [`bioinformatics-basics`](bioinformatics-basics) | Microarray filtering, mapping probes to gene symbols, plotting |
| [`data-science-basics`](data-science-basics) | PCA, biplots, heatmaps |
| [`counts-data`](counts-data) | RNA-seq counts: filtering, library size, CPM and DESeq2 normalization |
| [`diff-expr-part1`](diff-expr-part1) | DESeq2, volcano plots, gene set enrichment with fgsea |
| [`diff-expr-part2`](diff-expr-part2) | Comparing DESeq2, edgeR and limma |
| [`rshiny`](rshiny) | An interactive volcano plot app |

In each folder, `main.R` has the functions, `report.Rmd` uses them, and `test_main.R` checks them. (`rshiny` has `app.R` and `test_app.R`.) The assignment structure and tests were written by the course staff.

To run the tests, open R in a folder and use:

```r
testthat::test_file("test_main.R")
```

For a fuller Shiny app, see [mRNA-Seq-Shiny-Visualization](https://github.com/shripushkarg/mRNA-Seq-Shiny-Visualization).
