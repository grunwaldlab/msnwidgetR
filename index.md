# The `msnwidgetR` R package

`msnwidgetR` creates interactive minimum spanning network (MSN) widgets
from FASTA, VCF, pairwise distances, aligned `DNAbin`, and
population-genetic `genclone` inputs. Lists create selectable datasets;
nested lists combine sources into disconnected components. Metadata can
be matched to named inputs.

## Installation

Install the development version from GitHub:

``` R
install.packages("remotes")
remotes::install_github("grunwaldlab/msnwidgetR")
```

## Explore a published dataset

The first example uses 94 *Phytophthora rubi* isolates and 615 variant
sites from the genotyping-by-sequencing (GBS) study by Tabima et
al. (2018). Samples are colored by state.

``` R
library(msnwidgetR)

prubi_vcf <- system.file(
  "extdata", "prubi_gbs.vcf.gz", package = "msnwidgetR"
)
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

![Phytophthora rubi GBS minimum spanning network, colored by
state](reference/figures/index-unnamed-chunk-2-1.png)

Tabima, J. F., Coffey, M. D., Zasada, I. A., & Grünwald, N. J. (2018).
Populations of *Phytophthora rubi* show little differentiation and high
rates of migration among states in the western United States. *Molecular
Plant-Microbe Interactions*, 31, 614–622.
[doi:10.1094/MPMI-10-17-0258-R](https://doi.org/10.1094/MPMI-10-17-0258-R).

This view uses all 615 VCF records and the widget’s genotype-call
distance; it does not reproduce the paper’s network based on
[`poppr::bitwise.dist`](https://grunwaldlab.github.io/poppr/reference/bitwise.dist.html),
which filters seven non-biallelic variants and includes tied edges. Edge
weights count differing genotype calls, not mutations or allele-dosage
distances. The source files and checksums are documented in
`inst/extdata/README-prubi-gbs.md`.

[**Getting started: inputs, metadata, and
options**](https://grunwaldlab.github.io/msnwidgetR/articles/getting_started.md)

[**Browse more interactive
examples**](https://grunwaldlab.github.io/msnwidgetR/articles/examples.md)

## For JavaScript users

The R package wraps the browser-based widget in the [`msnwidget`
repository](https://github.com/grunwaldlab/msnwidget). The JavaScript
package is not currently documented as an npm installation here; check
its repository for current build and embedding instructions.

## Contributing

Contributions and feedback are welcome. Please visit the [GitHub
repository](https://github.com/grunwaldlab/msnwidgetR) to report issues
or submit pull requests.
