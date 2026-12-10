# The `msnwidgetR` R package

`msnwidgetR` creates interactive minimum spanning network (MSN) widgets
from aligned FASTA, VCF, and pairwise distance data. Add sample metadata
to explore network patterns by sample attributes, and include the widget
in HTML reports.

## Installation

Install the development version from GitHub:

``` R
install.packages("remotes")
remotes::install_github("grunwaldlab/msnwidgetR")
```

## Quick start

Create an interactive network from a small synthetic alignment:

``` R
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

![Example output of the msnwidgetR interactive network
widget](reference/figures/index-unnamed-chunk-2-1.png)

This example uses synthetic data for illustration. It does not imply
transmission, ancestry, or epidemiological relationships among real
samples.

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
