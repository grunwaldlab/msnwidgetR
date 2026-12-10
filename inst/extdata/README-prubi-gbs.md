# *Phytophthora rubi* GBS demo data

These are the public data used in the main `msnwidget` JavaScript demo.

## Citation

Tabima, J. F., Coffey, M. D., Zasada, I. A., & Grünwald, N. J. (2018).
Populations of *Phytophthora rubi* show little differentiation and high rates
of migration among states in the western United States. *Molecular
Plant-Microbe Interactions*, 31, 614–622.
<https://doi.org/10.1094/MPMI-10-17-0258-R>

The files are also distributed with the lab's
[Population Genetics in R GBS tutorial](https://grunwaldlab.github.io/Population_Genetics_in_R/gbs_analysis.html).

## Files and provenance

- `prubi_gbs.vcf.gz`: 94 samples and 615 variant records. Original source:
  <https://grunwaldlab.github.io/Population_Genetics_in_R/prubi_gbs.vcf.gz>.
  SHA-256: `767893bb588fe121dbcbb1f8016caba707c55df7e3990b025ee38ea93e3af222`.
- `population_data.gbs.txt`: 94 rows with `AccessID`, `Country`, and `State`.
  `AccessID` matches the VCF sample IDs; `State` contains CA, OR, or WA.
  Original source:
  <https://grunwaldlab.github.io/Population_Genetics_in_R/population_data.gbs.txt>.
  SHA-256: `ffaa41fb6bbdfbc05420c69e0c764e503e62e41295ee048f40d88ecfdb663bd4`.

The VCF is preserved byte-for-byte, including its two concatenated gzip
members. R reads it as ordinary VCF text before passing it to the browser
widget.

## Interpretation

The widget compares unordered genotype calls at jointly called sites, with
pairwise deletion for missing calls. Count-mode edge weights are **counts of
differing genotype calls**, not mutation counts, allele-dosage distances, or
`poppr::bitwise.dist` values. The published tutorial's illustrated network
filters out seven non-biallelic variants, uses `poppr::bitwise.dist`, and
includes tied edges. The widget example instead uses all 615 input variants and
the widget's genotype-call distance and default tie policy. It demonstrates the
published data; it does not reproduce the paper's network figure.
