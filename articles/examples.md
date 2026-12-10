# Examples

This gallery uses small synthetic inputs and the package’s bundled
illustrative VCF. These examples demonstrate the R interface and do not
represent a validated epidemiological dataset.

## Aligned FASTA with metadata

Identical aligned sequences may be represented together as a multilocus
genotype (MLG). Metadata can be used to explore sample attributes in the
interactive widget.

``` r

fasta <- paste(c(
  ">sample_a", "ACGTACGT",
  ">sample_b", "ACGTTCGT",
  ">sample_c", "TCGTTCGT",
  ">sample_d", "TCGTACGT"
), collapse = "\n")

metadata <- data.frame(
  sample_id = c("sample_a", "sample_b", "sample_c", "sample_d"),
  population = c("North", "North", "South", "South"),
  collection_year = c(2021, 2022, 2023, 2024)
)

msnwidget(
  name = "Synthetic FASTA example",
  data = fasta,
  kind = "fasta",
  metadata = metadata
)
```

The labels above are synthetic. A visual network or metadata association
by itself does not establish transmission or ancestry.

## VCF demo files

The package includes an illustrative VCF and metadata table. Their
values are provided as a software example, not as a cited study. To keep
this article small, the widget below uses only the first 30 variant
records and up to eight samples with matching metadata. One metadata row
does not correspond to a VCF sample, so it is excluded from the preview.

``` r

vcf_path <- system.file("extdata", "sample_vcf.vcf", package = "msnwidgetR")
metadata_path <- system.file(
  "extdata", "sample_vcf_metadata.tsv", package = "msnwidgetR"
)
vcf_lines <- readLines(vcf_path, warn = FALSE)
header_index <- grep("^#CHROM\t", vcf_lines)[1]
vcf_columns <- strsplit(vcf_lines[header_index], "\t", fixed = TRUE)[[1]]
vcf_sample_ids <- vcf_columns[-seq_len(9)]

metadata <- read.delim(
  metadata_path,
  check.names = FALSE,
  stringsAsFactors = FALSE
)
metadata <- metadata[metadata$sample_id %in% vcf_sample_ids, ]
selected_ids <- head(metadata$sample_id, 8)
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
metadata <- metadata[match(selected_ids, metadata$sample_id), ]

msnwidget(
  name = "Illustrative VCF demo",
  data = paste(vcf_preview, collapse = "\n"),
  kind = "vcf",
  metadata = metadata
)
```

The VCF parser uses genotype calls. Interpret network weights according
to the selected measure and the JavaScript package’s documentation; do
not label arbitrary integer distances as mutation counts.

## Pairwise distance matrix

Here the matrix entries are deliberately called arbitrary illustrative
units. They are passed through as supplied rather than normalized:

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

msnwidget(data = list(
  name = "Illustrative distance matrix",
  distanceMatrix = list(
    matrix = distance,
    type = "distance",
    title = "Illustrative distance",
    unit = "arbitrary units"
  )
))
```

The base R `dist` representation can also be used directly:

``` r

msnwidget(data = stats::as.dist(distance))
```

## Switch between datasets

Use `datasets` when readers should choose among separate networks
through the widget:

``` r

fasta_metadata <- data.frame(
  id = c("sample_a", "sample_b", "sample_c", "sample_d"),
  population = c("North", "North", "South", "South")
)

msnwidget(datasets = list(
  list(name = "FASTA", fasta = fasta, metadata = fasta_metadata),
  list(name = "Distance matrix", distanceMatrix = distance)
))
```

By contrast, a list passed as `data` represents inputs combined into one
dataset with disconnected components. This is useful when combining
sources that should be viewed together, but is not a substitute for
selectable datasets.

## Further reading

- [Getting
  started](https://grunwaldlab.github.io/msnwidgetR/articles/getting_started.md)
  covers installation, supported R inputs, metadata, and saving widgets
  in HTML reports.
- [`msnwidget()`
  reference](https://grunwaldlab.github.io/msnwidgetR/reference/msnwidget.md)
- [JavaScript repository](https://github.com/grunwaldlab/msnwidget) for
  detailed browser controls, network measures, and scientific
  conventions.
