
# The `msnwidgetR` R package

<!-- badges: start -->

[![R-CMD-check](https://github.com/grunwaldlab/msnwidgetR/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/grunwaldlab/msnwidgetR/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

`msnwidgetR` creates interactive minimum spanning network (MSN) widgets
in R from aligned FASTA sequences, VCF files, pairwise distance data,
and sample metadata. The widget can be explored in RStudio, saved in
HTML reports, or shared as a self-contained interactive visualization.

The pkgdown documentation site is intended to be published at
[grunwaldlab.github.io/msnwidgetR](https://grunwaldlab.github.io/msnwidgetR/).
The underlying browser widget is maintained in the [`msnwidget`
repository](https://github.com/grunwaldlab/msnwidget).

## Native R inputs

In addition to text and file paths, `data` accepts base R `dist` objects
and named numeric distance matrices. Matrix inputs must be nonempty,
square, finite, nonnegative, exactly symmetric, and have a zero diagonal
with matching unique, nonblank row and column names. If row and column
names contain the same IDs in a different order, columns are reordered
to match the rows. Unlabeled `dist` objects receive deterministic IDs
(`"1"`, `"2"`, and so on); labeled objects preserve their sample IDs.

If the optional `ape` package is installed, an already-aligned
`ape::DNAbin` object can also be supplied. Its sequences must be named,
nonempty, and equal width; names are preserved as sample IDs and cannot
contain whitespace. The adapter does not align or pad sequences. See the
[getting-started
guide](https://grunwaldlab.github.io/msnwidgetR/articles/getting_started.html)
for examples, similarity-matrix descriptors, and metadata.

## Installation

The package can be installed from GitHub:

``` r
install.packages("remotes")
remotes::install_github("grunwaldlab/msnwidgetR")
```

## Quick start

This small synthetic example makes a network from aligned sequences and
adds population metadata. It is intended to demonstrate the interface,
not to represent an epidemiological dataset.

``` r
library(msnwidgetR)

fasta <- paste(c(
  ">sample_a", "ACGTACGT",
  ">sample_b", "ACGTTCGT",
  ">sample_c", "TCGTTCGT",
  ">sample_d", "TCGTACGT"
), collapse = "\n")

metadata <- data.frame(
  id = c("sample_a", "sample_b", "sample_c", "sample_d"),
  population = c("North", "North", "South", "South")
)

msnwidget(
  name = "Illustrative aligned samples",
  data = fasta,
  kind = "fasta",
  metadata = metadata
)
```

The widget opens with interactive data and network controls. For other
input forms—including VCF, distance matrices, base R `dist` objects, and
optional `ape::DNAbin` alignments—see the [getting started
guide](https://grunwaldlab.github.io/msnwidgetR/articles/getting_started.html)
and
[examples](https://grunwaldlab.github.io/msnwidgetR/articles/examples.html).

## License and feedback

MIT. Please report bugs or request features in the [GitHub issue
tracker](https://github.com/grunwaldlab/msnwidgetR/issues).
