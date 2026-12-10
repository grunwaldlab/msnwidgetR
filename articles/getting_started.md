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
  data = msn_fasta(fasta),
  metadata = metadata
)
```

The data are synthetic and are only intended to demonstrate the widget.
The network is not evidence of transmission or ancestry. A widget can
also be created without initial data using
[`msnwidget()`](https://grunwaldlab.github.io/msnwidgetR/reference/msnwidget.md);
the user can then load a supported file through the widget’s data
controls. Widgets fill the available width and default to `70vh` height
in rendered HTML. In RStudio’s Viewer, they fill the preview window
without padding.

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
  data = msn_vcf(paste(vcf_preview, collapse = "\n")),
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
Supply a title and unit in a
[`msn_matrix()`](https://grunwaldlab.github.io/msnwidgetR/reference/msn_matrix.md)
input when they would help readers interpret the values.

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

msnwidget(data = msn_matrix(
  distance,
  title = "Illustrative distance",
  unit = "arbitrary units"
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

Similarity data should be declared explicitly using
[`msn_matrix()`](https://grunwaldlab.github.io/msnwidgetR/reference/msn_matrix.md).
The similarity matrix must use values from 0 to 1 and have a diagonal of
1:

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

msnwidget(data = msn_matrix(
  similarity,
  type = "similarity",
  title = "Illustrative pairwise similarity",
  unit = "fraction"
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

## Multiple selectable inputs and combined sources

A plain list passed to `data` creates independently selectable views.
The list names are the display labels. A nested plain list creates one
combined view with disconnected components:

``` r

msnwidget(
  data = list(
    Alignment = msn_fasta(fasta),
    Distances = distance
  ),
  metadata = list(
    Distances = data.frame(id = c("sample-a", "sample-b", "sample-c"),
                           group = c("A", "A", "B")),
    Alignment = metadata
  )
)
```

Metadata names match outer data names, so its list can be in any order.
Missing metadata keys mean no metadata for that view. Unnamed input
lists instead pair with an equally long unnamed metadata list by
position.

Nested input lists are the only way to request a combined view:

``` r

msnwidget(data = list(
  "Combined isolates" = list(
    msn_fasta(">source-a\nACGT"),
    msn_fasta(">source-b\nACGA")
  )
))
```

The combined sources appear in one view as disconnected components. The
widget does not infer distances between samples from different sources.
For combined inputs, metadata may be a single group table or a list of
per-source tables in the same order as the nested inputs. Inner-list
names do not label sources; their order determines source indexing and
source-qualified sample IDs.

## Population-genetic `genclone` input

Objects from `poppr` can be wrapped in
[`msn_genclone()`](https://grunwaldlab.github.io/msnwidgetR/reference/msn_genclone.md).
The default metric is allelic dissimilarity, not a mutation count or
Bruvo distance:

``` r

library(poppr)
data(monpop, package = "poppr")

msnwidget(data = monpop)
```

To use Bruvo distance, provide a repeat length for every locus. The
values below are from the published `monpop` example:

``` r

monpop_replen <- c(
  CHMFc4 = 7, CHMFc5 = 2, CHMFc12 = 4, SEA = 4, SED = 4,
  SEE = 2, SEG = 6, SEI = 3, SEL = 4, SEN = 2,
  SEP = 4, SEQ = 2, SER = 4
)
msnwidget(data = msn_genclone(
  monpop,
  method = "bruvo",
  replen = monpop_replen
))
```

`monpop` is a microsatellite dataset for *Monilinia fructicola* from
Everhart & Scherm (2015), distributed by `poppr`; the examples use the
complete dataset of 694 isolates. The resulting networks are larger than
the synthetic examples above. For general input class behavior, the
wrapper also accepts
[`ape::DNAbin`](https://rdrr.io/pkg/ape/man/DNAbin.html), base `dist`,
and numeric matrices.

Reference: SE Everhart and H Scherm (2015). Fine-scale genetic structure
of *Monilinia fructicola* during brown rot epidemics within individual
peach tree canopies. *Phytopathology* 105:542–549.
<https://doi.org/10.1094/PHYTO-03-14-0088-R>

## Initial options and saved reports

The `options` argument passes settings to the JavaScript widget. For
example, the sequence measure can be initialized in count mode:

``` r

msnwidget(
  data = msn_fasta(fasta),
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

The widget’s **Advanced** tab provides repulsion strength (`0–500`,
default `180`) and maximum repulsion range (default **Unlimited**; the
slider’s rightmost stop means Unlimited, and finite stops select
`100–1000` layout units). **Refresh layout** creates a new arrangement
of the current view without rebuilding the network. These visual layout
settings are remembered independently for each selectable dataset while
the widget is open. They do not change genetic distances, edge weights,
or which samples/edges belong to the network. Finite range is measured
in layout units rather than genetic- distance units or guaranteed screen
pixels.

Because the widget uses bundled JavaScript and CSS dependencies, it can
be included in HTML reports and saved with
[`htmlwidgets::saveWidget()`](https://rdrr.io/pkg/htmlwidgets/man/saveWidget.html):

``` r

widget <- msnwidget(data = msn_fasta(fasta), metadata = metadata)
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
