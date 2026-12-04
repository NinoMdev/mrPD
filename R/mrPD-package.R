#' mrPD: Phylogenetic Diversity of Mixed-Resolution Community Data
#'
#' Computes phylogenetic diversity metrics of communities in which some
#' \link[=mrPD_glossary]{biological entities (BEs)} could not be assigned to
#' species. The community matrix is completed with representative species of
#' the taxa (see \code{\link{mrca_completion}}) whose \link[=mrPD_glossary]{most recent common ancestor (MRCA)
#' clade} is not covered by the species of the community (article in
#' preparation).
#' @section Getting started:
#' This package use three objects as input: a community matrix,
#' a taxonomy and a phylogenetic tree, described in
#' \code{\link{mrPD_input_format}}. The terms used in the package are defined
#' in \code{\link{mrPD_glossary}}.
#'
"_PACKAGE"