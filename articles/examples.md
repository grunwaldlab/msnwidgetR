# Examples

The first example uses published *Phytophthora rubi*
genotyping-by-sequencing data. The remaining examples demonstrate the R
interface using small synthetic inputs and the package’s bundled
illustrative VCF.

## Published *P. rubi* GBS data

This is the main real-data demo used by the JavaScript widget: 94
isolates, 615 variant sites, and metadata recording each sample’s state.

``` r

prubi_vcf <- system.file("extdata", "prubi_gbs.vcf.gz", package = "msnwidgetR")
prubi_metadata <- read.delim(
  system.file("extdata", "population_data.gbs.txt", package = "msnwidgetR"),
  check.names = FALSE,
  stringsAsFactors = FALSE
)
prubi_metadata$color_by <- "State"

msnwidget(
  data = prubi_vcf,
  metadata = prubi_metadata,
  options = list(
    distanceCutoff = 10,
    colorBy = "State",
    measure = list(
      mode = "count",
      title = "Different genotype calls",
      unit = "genotype calls"
    )
  )
)
```

Tabima, J. F., Coffey, M. D., Zasada, I. A., & Grünwald, N. J. (2018).
Populations of *Phytophthora rubi* show little differentiation and high
rates of migration among states in the western United States. *Molecular
Plant-Microbe Interactions*, 31, 614–622.
[doi:10.1094/MPMI-10-17-0258-R](https://doi.org/10.1094/MPMI-10-17-0258-R).

The widget compares unordered genotype calls at jointly called sites,
with pairwise deletion for missing calls. Count-mode edges represent
differing genotype calls, not mutations, allele-dosage distances, or
[`poppr::bitwise.dist`](https://grunwaldlab.github.io/poppr/reference/bitwise.dist.html).
The original tutorial’s illustrated network filters seven non-biallelic
variants, uses
[`poppr::bitwise.dist`](https://grunwaldlab.github.io/poppr/reference/bitwise.dist.html),
and includes tied edges. This demo uses all 615 variants and the
widget’s default tie policy, so it demonstrates the published data
rather than reproducing the paper’s figure. The byte-preserved source
files and checksums are documented in
`inst/extdata/README-prubi-gbs.md`.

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

msnwidget(data = msn_fasta(fasta), metadata = metadata)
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

msnwidget(data = msn_vcf(paste(vcf_preview, collapse = "\n")),
          metadata = metadata)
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

msnwidget(data = msn_matrix(
  distance,
  title = "Illustrative distance",
  unit = "arbitrary units"
))
```

The base R `dist` representation can also be used directly:

``` r

msnwidget(data = stats::as.dist(distance))
```

## Selectable and combined inputs

Outer list elements are independently selectable. Names become selector
labels and metadata is matched by those names, irrespective of list
order:

``` r

fasta_metadata <- data.frame(
  id = c("sample_a", "sample_b", "sample_c", "sample_d"),
  population = c("North", "North", "South", "South")
)

msnwidget(
  data = list(FASTA = msn_fasta(fasta), Distances = distance),
  metadata = list(Distances = NULL, FASTA = fasta_metadata)
)
```

A nested list is one combined view made of disconnected components:

``` r

msnwidget(data = list(
  "FASTA sources" = list(
    msn_fasta(">source-a\nACGT"),
    msn_fasta(">source-b\nACGA")
  )
))
```

## Population-genetic data

[`poppr::monpop`](https://grunwaldlab.github.io/poppr/reference/monpop.html)
is a published microsatellite dataset for *Monilinia fructicola*. This
example uses all 694 isolates and the default allelic-dissimilarity
metric:

``` r

library(poppr)
data(monpop, package = "poppr")
msnwidget(data = monpop)
```

To request Bruvo distance, supply repeat lengths named for all 13 loci:

``` r

replen <- c(
  CHMFc4 = 7, CHMFc5 = 2, CHMFc12 = 4, SEA = 4, SED = 4,
  SEE = 2, SEG = 6, SEI = 3, SEL = 4, SEN = 2,
  SEP = 4, SEQ = 2, SER = 4
)
msnwidget(data = msn_genclone(monpop, method = "bruvo", replen = replen))
```

The default direct `genclone` conversion is allelic dissimilarity. Bruvo
must be selected explicitly with repeat lengths. See Everhart & Scherm
(2015) for the dataset and the `poppr` documentation for metric
assumptions.

Reference: SE Everhart and H Scherm (2015). Fine-scale genetic structure
of *Monilinia fructicola* during brown rot epidemics within individual
peach tree canopies. *Phytopathology* 105:542–549.
<https://doi.org/10.1094/PHYTO-03-14-0088-R>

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
