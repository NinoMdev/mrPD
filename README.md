# mrPD

<!-- badges: start -->
[![CRAN status](https://www.r-pkg.org/badges/version/mrPD)](https://CRAN.R-project.org/package=mrPD)
[![R-CMD-check](https://github.com/NinoMdev/mrPD/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/NinoMdev/mrPD/actions/workflows/R-CMD-check.yaml)
[![Lifecycle: experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
<!-- badges: end -->

mrPD computes phylogenetic diversity metrics of communities of mixed taxonomic
resolution, in which some biological entities (BEs) are assigned to species and
others only to a genus, a family or a list of candidate species. Such data
typically come from environmental DNA metabarcoding or from automated
identification.

Each community is first completed with an algorithm based on the most recent
common ancestor (MRCA): the representative species of a partially assigned
taxon is added when no species of the community already belongs to the MRCA
clade of this taxon. Phylogenetic metrics are then computed on the completed
communities.

Standardised effect sizes (SES) are estimated against a null model. The block
of the BEs assigned to species and the block of the partially assigned BEs are
randomised independently, and each null community is completed with the same
MRCA-based algorithm. Repeating this procedure yields a null distribution of
the metric, from which its SES is computed.

<br>

<p align="center">
  <img src="man/figures/mrPD_method.jpg" alt="Overview of the mrPD method" width="85%">
</p>

<p align="center">
  <b>Figure 1. Overview of the mrPD method.</b>
  <em>The observed community matrix (1), in which BEs are assigned to species,
  genus, family or complexes of candidate species, is completed by MRCA
  completion (2) to obtain a completed observed matrix (3), on which the metrics
  are computed. For the SES (4), null communities are built by randomising
  independently the BEs assigned to species and the partially assigned BEs
  (1'), then completed in the same way (2') to obtain completed null community
  matrices (3').</em>
</p>

<br>

## Installation

Install mrPD from CRAN:

``` r
install.packages("mrPD")
```

or the development version from [GitHub](https://github.com/NinoMdev/mrPD):

``` r
# install.packages("remotes")
remotes::install_github("NinoMdev/mrPD")
```

mrPD requires R (>= 4.0.0) and the packages ape, picante, stats and utils,
installed automatically with it. Two functions need suggested packages, which
are not installed with mrPD because of their many dependencies:

* `mrPE()` needs phyloregion and Matrix;
* `mrHill()` needs entropart.

Install them only if you need these functions:

``` r
install.packages(c("phyloregion", "Matrix", "entropart"))
```

## Input data

All the functions take three objects:

* a **community matrix** (communities x BEs), whose column names give the
  assignment of each BE: `Genus_species`, `genus_Genus`, `family_Family`,
  `order_Order`, `complex_Genus_species1_Genus_species2` (list of candidate
  species) or `complex_XX` (complex defined in the taxonomy);
* a **taxonomy**, a data frame with the columns `species`, `genus`, `family`
  and `order`;
* a rooted, ultrametric **phylogenetic tree** of class `phylo`.

See `?mrPD_input_format` for the details and `?mrPD_glossary` for the terms
used in the package.

## Example

The example data set holds 50 simulated communities of Mediterranean fishes
monitored by eDNA metabarcoding.

``` r
library(mrPD)

## Complete the communities.
## Lists of candidate species are turned into complexes of the taxonomy
## (build_taxo() is called internally; calling it first is not needed).
res <- mrca_completion(example_comm, example_taxo, example_phylo)
head(res$counts)   # species and taxa of each community, added or not
res$unused         # BEs that could not be used, with the reason
res$complexes      # complexes created from the lists of candidate species

## Phylogenetic metrics of the completed communities
pd   <- mrPD(example_comm, example_taxo, example_phylo)
mpd  <- mrMPD(example_comm, example_taxo, example_phylo)

## Standardised effect sizes against the null model.
## Use the raw community matrix, not the completed one: the null model
## randomises all the partially assigned BEs, added or not, before completing
## each null community.
set.seed(1)
ses_pd <- mrsesPD(example_comm, example_taxo, example_phylo,
                  n_sim = 99, swap_iterations = 1000)
head(ses_pd)
```

`n_sim = 99` keeps the example fast; use the default (999) or more for an
analysis.

## Functions

| Function | Purpose |
| --- | --- |
| `build_taxo()` | Add the complexes of candidate species to the taxonomy |
| `mrca_completion()` | Complete the communities by MRCA completion |
| `mrPD()`, `mrMPD()`, `mrMNTD()`, `mrPSV()`, `mrVPD()`, `mrPE()`, `mrHill()` | Phylogenetic metrics of the completed communities |
| `mrsesPD()`, `mrsesMPD()`, `mrsesMNTD()` | Standardised effect sizes against the null model |

## Citation

The article introducing mrPD is in preparation. Until then, please cite the
package with `citation("mrPD")`.

## Getting help

Please report bugs and suggestions on
[GitHub](https://github.com/NinoMdev/mrPD/issues).