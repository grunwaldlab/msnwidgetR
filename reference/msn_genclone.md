# Create a typed `poppr::genclone` input for [`msnwidget()`](https://grunwaldlab.github.io/msnwidgetR/reference/msnwidget.md).

Create a typed
[`poppr::genclone`](https://grunwaldlab.github.io/poppr/reference/genclone-class.html)
input for
[`msnwidget()`](https://grunwaldlab.github.io/msnwidgetR/reference/msnwidget.md).

## Usage

``` r
msn_genclone(
  x,
  method = c("allelic_dissimilarity", "bruvo"),
  replen = NULL,
  percent = FALSE
)
```

## Arguments

- x:

  A `genclone` object.

- method:

  `"allelic_dissimilarity"` (default) or `"bruvo"`.

- replen:

  Named repeat lengths, required for Bruvo distance.

- percent:

  Divide allelic dissimilarity by ploidy times loci.

## Value

A typed genclone input.
