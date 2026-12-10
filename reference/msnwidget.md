# Create an interactive minimum spanning network widget

`data` accepts one supported source or a list of selectable sources. A
nested plain list is one selectable view containing disconnected
sources. Outer list names label selectable views and associate metadata
by name; unnamed lists use `Dataset 1`, `Dataset 2`, etc. See the
[getting started
guide](https://grunwaldlab.github.io/msnwidgetR/articles/getting_started.html).

## Usage

``` r
msnwidget(data = NULL, metadata = NULL, options = list())
```

## Arguments

- data:

  One source or a plain list of selectable sources. A plain list nested
  as an outer element combines those sources in one disconnected view.

- metadata:

  One table/path for a single source, or a list corresponding to the
  outer `data` list. Named data require named metadata matched by key;
  unnamed data require an equally long unnamed metadata list.

- options:

  Browser widget options passed to JavaScript.

## Value

An `htmlwidget` containing the interactive MSN.

## Details

Obvious scalar FASTA/VCF text is inferred by content; use
[`msn_fasta()`](https://grunwaldlab.github.io/msnwidgetR/reference/msn_fasta.md)
or
[`msn_vcf()`](https://grunwaldlab.github.io/msnwidgetR/reference/msn_vcf.md)
when input text is ambiguous or nested among other sources. Supported
sources include FASTA/VCF text or paths, distance JSON paths, numeric
distance matrices, `dist`, aligned
[`ape::DNAbin`](https://rdrr.io/pkg/ape/man/DNAbin.html), and typed
inputs created by
[`msn_fasta()`](https://grunwaldlab.github.io/msnwidgetR/reference/msn_fasta.md),
[`msn_vcf()`](https://grunwaldlab.github.io/msnwidgetR/reference/msn_vcf.md),
[`msn_matrix()`](https://grunwaldlab.github.io/msnwidgetR/reference/msn_matrix.md),
or
[`msn_genclone()`](https://grunwaldlab.github.io/msnwidgetR/reference/msn_genclone.md).
A `genclone` is converted to allelic dissimilarity by default; wrap it
in
[`msn_genclone()`](https://grunwaldlab.github.io/msnwidgetR/reference/msn_genclone.md)
to request Bruvo distance with named locus repeat lengths. In RStudio's
Viewer, widgets fill the available window without padding. In rendered
HTML documents, they fill the available width and default to `70vh`
height.

## Examples

``` r
msnwidget(data = ">a\nACGT\n>b\nACGA")

{"x":{"datasets":[{"fasta":">a\nACGT\n>b\nACGA","name":"Dataset 1"}],"options":[]},"evals":[],"jsHooks":[]}msnwidget(data = list(
  One = msn_fasta(">a\nACGT\n>b\nACGA"),
  Two = msn_vcf("##fileformat=VCFv4.2\n...")
))

{"x":{"datasets":[{"fasta":">a\nACGT\n>b\nACGA","name":"One"},{"vcf":"##fileformat=VCFv4.2\n...","name":"Two"}],"options":[]},"evals":[],"jsHooks":[]}
```
