# Create an interactive minimum spanning network widget

Create an interactive minimum spanning network (MSN) widget from
sequence, variant, or pairwise distance data. The widget is implemented
by the JavaScript package
[`msnwidget`](https://github.com/grunwaldlab/msnwidget) and can be
displayed in RStudio, R Markdown, Quarto, or saved as an HTML document.

## Usage

``` r
msnwidget(
  name = NULL,
  data = NULL,
  kind = NULL,
  metadata = NULL,
  options = NULL,
  datasets = NULL
)
```

## Arguments

- name:

  Optional display name for the dataset shown in the widget.

- data:

  Input text, a file path, a vector of paths, a dataset object, a named
  `dist`, a named numeric distance matrix, or an aligned
  [`ape::DNAbin`](https://rdrr.io/pkg/ape/man/DNAbin.html). Unlabeled
  `dist` objects use the IDs `"1"`, `"2"`, etc. Numeric matrices must be
  named, square, symmetric distance matrices with zero diagonals. Use a
  dataset descriptor with
  `distanceMatrix = list(matrix = x, type = "similarity")` for
  similarity data or to attach matrix title/unit annotations. Native
  distances are passed through without scaling. Multiple paths are
  combined into one disconnected dataset.

- kind:

  Input format for a character `data` value. Supported values are
  `"fasta"`, `"vcf"`, and `"matrix"`. A compatible `"matrix"` or
  `"fasta"` hint may also be used with native objects. For legacy matrix
  payloads, the diagonal determines distance versus similarity when
  `type` is omitted.

- metadata:

  Optional data frame, metadata path, or named list of data
  frames/paths. ID columns are detected in JavaScript by matching cells
  to loaded sample IDs. Metadata rows without matching samples may be
  reported by the widget.

- options:

  A list of widget options, such as network metric and algorithm. The
  generic JavaScript widget also accepts
  `measure = list(mode = "count", title = ..., unit = ...)` (or
  `mode = "proportion"`) for FASTA/VCF sequence networks; this setting
  is passed through unchanged. Consult the JavaScript package
  documentation for supported options and their scientific
  interpretation.

- datasets:

  Optional list of datasets. Each dataset is a named list with a display
  `name`, one supported input field (`fasta`, `vcf`, or
  `distanceMatrix`), and optional `metadata`. Native aligned `DNAbin`
  objects may be supplied in `fasta`; `dist` or numeric matrices may be
  supplied in `distanceMatrix`. Use this argument to provide multiple
  selectable datasets in one widget.

## Value

An `htmlwidget` containing the interactive MSN visualization. It can be
displayed in an interactive R session or embedded in HTML output.

## Details

For a tutorial and runnable examples, see the [getting started
guide](https://grunwaldlab.github.io/msnwidgetR/articles/getting_started.html)
and
[examples](https://grunwaldlab.github.io/msnwidgetR/articles/examples.html).

## Examples

``` r
fasta <- c(">sample-a", "ACGT", ">sample-b", "ACGA")
metadata <- data.frame(id = c("sample-a", "sample-b"), group = c("A", "B"))
msnwidget(
  data = paste(fasta, collapse = "\n"),
  kind = "fasta",
  metadata = metadata
)

{"x":{"dataset":{"fasta":">sample-a\nACGT\n>sample-b\nACGA","metadata":[{"id":"sample-a","group":"A"},{"id":"sample-b","group":"B"}],"name":"Dataset"},"options":[]},"evals":[],"jsHooks":[]}
# Native distance objects and alignments can be supplied directly:
# msnwidget(data = stats::dist(named_features))
# msnwidget(data = ape::read.dna("aligned.fasta", format = "fasta"))
```
