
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

`data` accepts one input or a list of independently selectable inputs.
Names on an outer list label the choices; an unnamed list receives
labels such as `Dataset 1`. A plain list nested as an outer element
combines those sources in one view as disconnected components:

``` r
msnwidget(data = list(
  Spring = msn_fasta(">a\nACGT\n>b\nACGA"),
  Autumn = msn_fasta(">c\nACGT\n>d\nACGA")
))

msnwidget(data = list(
  Combined = list(msn_fasta(">a\nACGT"), msn_fasta(">b\nACGA")),
  Separate = msn_fasta(">c\nACGT\n>d\nACGA")
))
```

Metadata for named inputs is a named list matched by key, regardless of
order:

``` r
msnwidget(
  data = list(Spring = spring_fasta, Autumn = autumn_fasta),
  metadata = list(Autumn = autumn_metadata, Spring = spring_metadata)
)
```

Single numeric distance matrices and base `dist` objects are also
accepted. Matrices must be named, square, finite, nonnegative, exactly
symmetric, and have a zero diagonal. Use `msn_matrix()` for similarities
or measure labels. With `ape` installed, aligned `ape::DNAbin` objects
are supported.

For `poppr::genclone`, `msnwidget(data = object)` computes allelic
dissimilarity by default. Use `msn_genclone()` to request Bruvo distance
with repeat lengths named for every locus. See the [getting-started
guide](https://grunwaldlab.github.io/msnwidgetR/articles/getting_started.html)
for metadata, combined sources, and a cited `monpop` example using all
694 isolates.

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
  data = fasta,
  metadata = metadata
)
```

The widget opens with interactive data and network controls. For other
input forms—including VCF, distance matrices, base R `dist` objects, and
optional `ape::DNAbin` alignments—see the [getting started
guide](https://grunwaldlab.github.io/msnwidgetR/articles/getting_started.html)
and
[examples](https://grunwaldlab.github.io/msnwidgetR/articles/examples.html).
Widgets fill the available width. In rendered HTML documentation they
default to `70vh` height; in RStudio’s Viewer they fill the preview
window without padding.

The **Advanced** tab includes per-dataset repulsion strength (`0–500`,
default `180`) and maximum repulsion range (default **Unlimited**; the
slider’s rightmost stop means Unlimited, and finite stops select
`100–1000` layout units). **Refresh layout** creates a new arrangement
of the current view without rebuilding the network. These settings are
remembered when switching datasets and affect the visual layout only;
they do not change genetic distances, edge weights, or network
construction. Range is measured in layout units, not pixels or genetic
distance.

## License and feedback

MIT. Please report bugs or request features in the [GitHub issue
tracker](https://github.com/grunwaldlab/msnwidgetR/issues).
