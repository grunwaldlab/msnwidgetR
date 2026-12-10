# Getting started with msnwidgetR

`msnwidgetR` makes interactive minimum spanning network (MSN)
visualizations from sequence data or pairwise distances. This guide
introduces the R wrapper; the controls are implemented by the companion
browser widget.

## Make a widget

The package includes a small illustrative VCF and matching metadata
table. For the quickest first view, however, use this inline synthetic
FASTA example:

``` r

fasta <- paste(c(
  ">sample_a", "ACGTACGT",
  ">sample_b", "ACGTTCGT",
  ">sample_c", "TCGTTCGT",
  ">sample_d", "TCGTACGT"
), collapse = "\n")

metadata <- data.frame(
  id = c("sample_a", "sample_b", "sample_c", "sample_d"),
  population = c("North", "North", "South", "South"),
  collection_year = c(2021, 2022, 2023, 2024)
)

msnwidget(
  name = "Illustrative aligned samples",
  data = fasta,
  kind = "fasta",
  metadata = metadata
)
```

The data are synthetic and are only intended to demonstrate the widget.
The network is not evidence of transmission or ancestry. A widget can
also be created without initial data using
[`msnwidget()`](https://grunwaldlab.github.io/msnwidgetR/reference/msnwidget.md);
the user can then load a supported file through the widget’s data
controls.

## Attach metadata

Metadata can be provided as a data frame or a path to a delimited text
file. The widget matches metadata values to sample IDs in the input and
provides controls for selecting metadata fields. Use a clear ID column
and ensure its values match the FASTA headers’ first tokens or the VCF
sample names.

For file-backed input, resolve files included with the installed package
using [`system.file()`](https://rdrr.io/r/base/system.file.html):

``` r

vcf_path <- system.file("extdata", "sample_vcf.vcf", package = "msnwidgetR")
metadata_path <- system.file(
  "extdata", "sample_vcf_metadata.tsv", package = "msnwidgetR"
)

file.exists(vcf_path)
#> [1] TRUE
file.exists(metadata_path)
#> [1] TRUE
```

The bundled VCF and metadata are **illustrative demo files**, not a
documented study dataset. One metadata ID does not match a VCF sample.
To keep this page lightweight, the next example uses a small subset of
the bundled VCF: the first 30 variant records and up to eight samples
that have matching metadata. It does not introduce an unmatched-row
warning:

``` r

vcf_lines <- readLines(vcf_path, warn = FALSE)
header_index <- grep("^#CHROM\t", vcf_lines)[1]
vcf_columns <- strsplit(vcf_lines[header_index], "\t", fixed = TRUE)[[1]]
vcf_sample_ids <- vcf_columns[-seq_len(9)]

vcf_metadata <- read.delim(
  metadata_path,
  check.names = FALSE,
  stringsAsFactors = FALSE
)
vcf_metadata <- vcf_metadata[vcf_metadata$sample_id %in% vcf_sample_ids, ]
selected_ids <- head(vcf_metadata$sample_id, 8)
selected_columns <- c(seq_len(9), 9 + match(selected_ids, vcf_sample_ids))
variant_lines <- which(!grepl("^#", vcf_lines))
selected_variants <- head(variant_lines, 30)
vcf_preview <- c(
  vcf_lines[seq_len(header_index - 1)],
  paste(vcf_columns[selected_columns], collapse = "\t"),
  vapply(selected_variants, function(i) {
    fields <- strsplit(vcf_lines[i], "\t", fixed = TRUE)[[1]]
    paste(fields[selected_columns], collapse = "\t")
  }, character(1))
)
vcf_metadata <- vcf_metadata[match(selected_ids, vcf_metadata$sample_id), ]

msnwidget(
  name = "Illustrative VCF demo",
  data = paste(vcf_preview, collapse = "\n"),
  kind = "vcf",
  metadata = vcf_metadata
)
```

The example intentionally makes no biological claim about the values in
these files. The optional `color_by` column in this demo is interpreted
by the R wrapper as a list of fields available to the widget’s
color/subset controls; it is not itself a sample attribute to plot.

## Use distance data

The wrapper accepts named numeric distance matrices and base R `dist`
objects. These inputs are passed through as distances without
normalization; integer values do not automatically mean mutation counts.
Supply a title and unit in a dataset descriptor when they would help
readers interpret the values.

``` r

distance <- matrix(
  c(0, 2, 5,
    2, 0, 3,
    5, 3, 0),
  nrow = 3,
  dimnames = list(
    c("sample-a", "sample-b", "sample-c"),
    c("sample-a", "sample-b", "sample-c")
  )
)

msnwidget(data = distance)
```

For a labeled distance matrix with explicit annotations:

``` r

msnwidget(data = list(
  name = "Example distance matrix",
  distanceMatrix = list(
    matrix = distance,
    type = "distance",
    title = "Illustrative distance",
    unit = "arbitrary units"
  )
))
```

Base R `dist` inputs are also supported:

``` r

msnwidget(data = stats::as.dist(distance))
```

Numeric distance matrices must be nonempty, square, finite, nonnegative,
exactly symmetric, and have a zero diagonal. Their row and column names
must contain the same unique, nonblank sample IDs; if the IDs are in
different orders, columns are reordered to match rows. A `dist` object’s
labels are preserved when present; if labels are missing, deterministic
IDs (`"1"`, `"2"`, and so on) are generated. These values are not
automatically interpreted as mutation counts or scaled to proportions.

Similarity data should be declared explicitly using a dataset
descriptor. The similarity matrix must use values from 0 to 1 and have a
diagonal of 1:

``` r

similarity <- matrix(
  c(1, 0.8,
    0.8, 1),
  nrow = 2,
  dimnames = list(
    c("sample-a", "sample-b"),
    c("sample-a", "sample-b")
  )
)

msnwidget(data = list(
  name = "Illustrative similarity matrix",
  distanceMatrix = list(
    matrix = similarity,
    type = "similarity",
    title = "Illustrative pairwise similarity",
    unit = "fraction"
  )
))
```

If the optional `ape` package is installed, aligned
[`ape::DNAbin`](https://rdrr.io/pkg/ape/man/DNAbin.html) objects can be
passed directly. `msnwidgetR` does not align or pad these sequences:

``` r

alignment <- ape::read.dna("aligned.fasta", format = "fasta")
msnwidget(data = alignment)
```

The alignment must contain named, nonempty sequences of equal width.
Sample names are preserved as IDs and cannot contain whitespace or
control characters. The adapter does not pad, align, or infer missing
symbols.

## Multiple inputs

Use `datasets` to populate independently selectable datasets in the
widget. Each item is a dataset descriptor:

``` r

msnwidget(datasets = list(
  list(name = "Alignment", fasta = fasta, metadata = metadata),
  list(name = "Distance matrix", distanceMatrix = distance)
))
```

This differs from a list passed to `data`: a collection supplied as
`data` combines its sources into one network with disconnected
components. Choose `datasets` when readers should switch among datasets;
choose combined input when the sources should appear together. Do not
supply `data` and `datasets` at the same time.

## Initial options and saved reports

The `options` argument passes settings to the JavaScript widget. For
example, the sequence measure can be initialized in count mode:

``` r

msnwidget(
  data = fasta,
  kind = "fasta",
  metadata = metadata,
  options = list(
    measure = list(mode = "count", title = "Different bases", unit = "bases")
  )
)
```

Count and proportion modes are different measures; count mode does not
merely change a label. For FASTA inputs, counts represent differing
called bases. Consult the [JavaScript
repository](https://github.com/grunwaldlab/msnwidget) for detailed
scientific conventions and the current control descriptions.

Because the widget uses bundled JavaScript and CSS dependencies, it can
be included in HTML reports and saved with
[`htmlwidgets::saveWidget()`](https://rdrr.io/pkg/htmlwidgets/man/saveWidget.html):

``` r

widget <- msnwidget(data = fasta, kind = "fasta", metadata = metadata)
htmlwidgets::saveWidget(widget, "network.html", selfcontained = TRUE)
```

## Next steps

- See
  [examples](https://grunwaldlab.github.io/msnwidgetR/articles/examples.md)
  for more complete FASTA, VCF, and matrix examples.
- See the [`msnwidget()`
  reference](https://grunwaldlab.github.io/msnwidgetR/reference/msnwidget.md)
  for the function signature and argument details.
- See the [JavaScript
  repository](https://github.com/grunwaldlab/msnwidget) for
  implementation-specific network controls and scientific conventions.
