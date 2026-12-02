
# mrPD

<!-- badges: start -->
<!-- badges: end -->

mrPD computes phylogenetic diversity metrics from community matrices of mixed
taxonomic resolution, in which some biological entities (BEs) are assigned to
species and others only to a taxonomic rank (e.g a genus or a family) or a list
of candidate species.

Each community is first completed with an algorithm based on the most recent
common ancestor (MRCA): the representative species of a partially assigned
taxon is added when no species of the community already belongs to the MRCA
clade of this taxon. Phylogenetic metrics are then computed on the completed
communities.

The standardised effect sizes (SES) are estimated against a null model. The
block of the BEs assigned to species and the block of the partially assigned
BEs are randomised independently, and each null community is completed with
the same MRCA-based algorithm. Repeating this procedure yields a null
distribution of the metric, from which its SES is computed. 

<br>

<p align="center">
  <img src="man/figures/mrPD_method.jpg" alt="Overview of the mrPD method" width="85%">
</p>

<p align="center">
  <b>Figure 1. Overview of the mrPD method.</b>
  <em> Overview of the mrPD workflow. The observed community matrix (1), in which BEs
  are assigned to species, genus, family or complexes of candidate species, is completed
  by MRCA completion (2) to obtain a completed observed matrix (3) on which mrPD is computed.
  For mrsesPD (4), null communities are built by randomising independently the BEs assigned
  to species and the partially assigned BEs (1'), then completed in the same way (2') 
  to obtain null comunity matrices completed (3') </em>
</p>

<br>

## Installation


You can install the development version of mrPD from
[GitHub](https://github.com/NinoMdev/mrPD) with:

``` r
# install.packages("remotes")
remotes::install_github("NinoMdev/mrPD")
```

Or directly from CRAN [recommended, not yet available] :

``` r
install.packages("mrPD")
```

Then load the package with :

``` r
library(mrPD)
```

## Dependencies

mrPD requires R (>= 4.0.0) and the packages ape, picante, stats and utils,
which are installed automatically with mrPD.

Two functions rely on additional packages, which are not installed with mrPD:

* `mrPE()` requires phyloregion and Matrix;
* `mrHill()` requires entropart.

These packages have many dependencies of their own, which can make their
installation difficult on some systems. They are therefore optional: all the
other functions of mrPD work without them. If you need `mrPE()` or `mrHill()`,
install them with:

``` r
install.packages(c("phyloregion", "Matrix", "entropart"))
```
## Example

The example below shows how to:

* adapt the taxonomy when some BEs are assigned to lists of candidate species
  rather than to a single taxon (`build_taxo()`);
* complete the communities with the MRCA completion algorithm
  (`mrca_completion()`);
* compute phylogenetic metrics on communities of mixed taxonomic resolution
  (`mrPD()`, `mrMPD()`, ...);
* compute their standardised effect sizes (SES) against a null model
  (`mrsesPD()`, `mrsesMPD()`, `mrsesMNTD()`).

``` r
library(mrPD)
## adding complexes to taxonomy : 
completed_taxo <- build_taxo(example_comm,example_taxo)   
## completing community matrix. mrca_completion automatically use build_taxo on the taxonomy :
## building it before is not required 
completed_matrix <- mrca_completion(example_comm,example_taxo,example_phylo,ultrametric_tol = 10e-6) 

## computing raw metrics :
## no need to build taxo or complete community before, it is done inside the function. 
test_mrPD <- mrPD(example_comm,example_taxo,example_phylo,ultrametric_tol = 10e-6)

## computing ses metrics : 
## WARNING: use the raw community matrix as 'commu_mat', not the completed one.
## The null model randomises all the partially assigned BEs, whether or not they
## were added by the completion, before completing each null community.
## It needs every BEs to be accurate.
test_mrsesPD <- mrsesPD(example_comm,example_taxo,example_phylo,ultrametric_tol = 10e-6)
```

