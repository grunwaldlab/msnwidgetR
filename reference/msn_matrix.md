# Create a typed pairwise matrix input for [`msnwidget()`](https://grunwaldlab.github.io/msnwidgetR/reference/msnwidget.md).

Create a typed pairwise matrix input for
[`msnwidget()`](https://grunwaldlab.github.io/msnwidgetR/reference/msnwidget.md).

## Usage

``` r
msn_matrix(x, type = c("distance", "similarity"), title = NULL, unit = NULL)
```

## Arguments

- x:

  A named numeric matrix or base `dist`.

- type:

  `"distance"` or `"similarity"`.

- title:

  Optional measure title.

- unit:

  Optional measure unit.

## Value

A typed matrix input.
