#' Input data of mrPD
#'
#' All the functions of mrPD take the same three objects as input: a community
#' matrix, a taxonomy and a phylogenetic tree. The community matrix gives which
#' \link[=mrPD_glossary]{biological entities} (BEs) are present in each community, and how each BE was
#' assigned (to a species, a genus, a family or a list of candidate species).
#' The taxonomy gives the species of each taxon, and the tree their
#' phylogenetic relationships. The three objects are linked by species names,
#' written \code{Genus_species}. Input data must be provided in the following format:
#'
#' @section Community matrix (\code{commu_mat}):
#' A matrix or data frame of communities (rows) x BEs (columns), with community
#' names as row names and BE names as column names, both unique. Values are
#' presence / absence (0 / 1, or \code{TRUE} / \code{FALSE}) or abundances
#' (any value > 0 is a presence; all the metrics are computed in presence /
#' absence; none is weighted by abundance), with no \code{NA}. A tibble, or a data frame with the community
#' names in a column, must first be given row names, e.g. with
#' \code{tibble::column_to_rownames()}.
#'
#' The format of the name of each column gives the assignment of the BE:
#' \describe{
#'   \item{\code{Genus_species}}{BE assigned to species;}
#'   \item{\code{genus_Genus}}{BE assigned to genus;}
#'   \item{\code{family_Family}}{BE assigned to family;}
#'   \item{\code{order_Order}}{BE assigned to order (used only if \code{"order"}
#'     is in \code{taxo_lvl});}
#'   \item{\code{complex_Genus_species1_Genus_species2_...}}{BE assigned to a
#'     list of candidate species, turned into a complex of the taxonomy by
#'     \code{\link{build_taxo}};}
#'   \item{\code{complex_XX}}{BE assigned to the complex XX, already defined in
#'     the taxonomy.}
#' }
#' Prefixes (\code{genus_}, \code{family_}, \code{order_}, \code{complex_}) are
#' lower case.
#'
#' To tell apart several BEs assigned to the same species or taxon, a suffix may
#' follow the name, separated by an underscore: \code{Gobius_niger_BE1},
#' \code{genus_Gobius_BE2}, \code{family_Sparidae_OTU12}. Suffixes are not
#' allowed for complexes, neither after a list of candidate species nor after a
#' complex identifier. Several BEs of a community assigned to the same species
#' or taxon count once.
#'
#' Only the partially assigned BEs whose level is in the argument
#' \code{taxo_lvl} of the functions are used (by default genus, family and
#' complexes; add \code{"order"} to use \code{order_Order}). BEs of the other
#' levels, species absent from the tree and taxa absent from the taxonomy are
#' not used; they are listed in the element \code{unused} returned by
#' \code{\link{mrca_completion}}.
#'
#' This matrix must be the raw community matrix, not the completed community
#' matrix returned by \code{\link{mrca_completion}}: every function completes
#' it, and the null models of the standardised effect sizes randomise the
#' partially assigned BEs before completing each null community, and therefore
#' require all the partially assigned BEs, including those not added by the
#' completion, to compute unbiased metrics.
#'
#' @section Taxonomy (\code{taxo_df}):
#' A data frame with the columns \code{species}, \code{genus}, \code{family}
#' and \code{order} (other columns are ignored), with one row per species of
#' the tree. Each species has a single family and a single order.
#'
#' A complex of candidate species is defined by one row per species, with
#' \code{genus} = \code{complex_XX} and \code{family} and \code{order} =
#' \code{NA}. A species can therefore appear several times: once in the
#' traditional taxonomy, and once in each complex it belongs to. Complexes
#' given as lists of candidate species in the community matrix do not need to
#' be in the taxonomy: \code{\link{build_taxo}} adds them.
#'
#' The \link[=mrPD_glossary]{representative species} of a taxon, added to a community by the \link[=mrPD_glossary]{MRCA completion},
#' is its first species in the taxonomy. For a complex created by \code{\link{build_taxo}}, the first in alphabetical order.
#'
#' @section Phylogenetic tree (\code{tree}):
#' A rooted tree of class \code{phylo} (see \code{\link[ape]{read.tree}}), with
#' branch lengths and unique tip labels \code{Genus_species}. It should be
#' ultrametric (a dated tree), so that the phylogenetic diversity added by a
#' partially assigned BE does not depend on its representative species.
#' Species of the taxonomy absent from the tree are ignored.
#'
#' @section Names:
#' Species names must be identical in the community matrix, the taxonomy and
#' the tree. In all of them, spaces are replaced by underscores, so that
#' \code{"Gobius niger"} and \code{"Gobius_niger"} are the same species.
#'
#' @seealso \code{\link{mrPD_glossary}} for the terms used in mrPD,
#'   \code{\link{example_comm}}, \code{\link{example_taxo}} and
#'   \code{\link{example_phylo}} for example data, \code{\link{build_taxo}},
#'   \code{\link{mrca_completion}}
#' @examples
#' tree <- ape::read.tree(text = paste0(
#'   "(((Gobius_niger:1,Gobius_paganellus:1):1,Pomatoschistus_minutus:2):2,",
#'   "((Sparus_aurata:1,Diplodus_sargus:1):1,Diplodus_vulgaris:2):2);"))
#' taxo <- data.frame(
#'   species = tree$tip.label,
#'   genus   = c("Gobius", "Gobius", "Pomatoschistus", "Sparus", "Diplodus", "Diplodus"),
#'   family  = c(rep("Gobiidae", 3), rep("Sparidae", 3)),
#'   order   = c(rep("Gobiiformes", 3), rep("Spariformes", 3)))
#' comm <- matrix(c(1, 1, 0, 0,
#'                  0, 1, 1, 0,
#'                  1, 0, 1, 1), nrow = 3, byrow = TRUE,
#'                dimnames = list(c("site1", "site2", "site3"),
#'                                c("Pomatoschistus_minutus", "genus_Gobius",
#'                                  "family_Sparidae",
#'                                  "complex_Sparus_aurata_Diplodus_vulgaris")))
#' comm
#' mrca_completion(comm, taxo, tree)$counts
#' @name mrPD_input_format
NULL
