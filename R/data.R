#' Example community matrix
#'
#' Presence / absence of biological entities (BEs) in 50 simulated
#' communities typical of the coastal Mediterranean Sea (CMS) monitored by
#' environmental DNA metabarcoding with the Tele01 marker (Valentini et al.
#' 2016). BEs are assigned to species, genus, family or to a complex of
#' candidate species. The simulation of the communities is described in the
#' article introducing mrPD (in preparation); the 8 complexes of candidate
#' species are those detected by Mace et al. (2026).
#'
#' @format An integer matrix with 50 rows (communities) and one column per BE
#'   present in at least one community (1: present, 0: absent). Column names
#'   give the assignment of each BE:
#'   \describe{
#'     \item{\code{Genus_species}}{BE assigned to species;}
#'     \item{\code{genus_Genus}}{BE assigned to genus;}
#'     \item{\code{family_Family}}{BE assigned to family;}
#'     \item{\code{complex_Genus_species1_Genus_species2_...}}{BE assigned
#'       to a complex of candidate species. The complexes are not in
#'       \code{\link{example_taxo}}: they are added to the taxonomy from these
#'       names, and numbered, by \code{\link{build_taxo}}, called by
#'       \code{\link{mrca_completion}}.}
#'   }
#' @source Simulated as described in the article introducing mrPD (in
#'   preparation).
#' @references
#' Valentini, A., Taberlet, P., Miaud, C., et al. (2016) Next-generation
#' monitoring of aquatic biodiversity using environmental DNA metabarcoding.
#' Molecular Ecology 25, 929-942. \doi{10.1111/mec.13428}
#'
#' Mace, B., Delrieu-Trottin, E., Mouillot, D., et al. (2026) Cities at
#' sea: coastal urbanization generates local biodiversity hotspots but
#' homogenizes marine fish communities regionally. Global Change Biology 32,
#' e70965. \doi{10.1111/gcb.70965}
#' @seealso \code{\link{example_taxo}}, \code{\link{example_phylo}},
#'   \code{\link{build_taxo}}, \code{\link{mrca_completion}}
#' @examples
#' dim(example_comm)
#' table(sub("_.*$", "", colnames(example_comm)))
#' res <- mrca_completion(example_comm, example_taxo, example_phylo, verbose = FALSE)
#' head(res$counts)
"example_comm"

#' Example taxonomy
#'
#' Taxonomy of the Mediterranean ray-finned fish (Actinopteri) and
#' cartilaginous fish (Chondrichthyes) species of \code{\link{example_phylo}},
#' used with \code{\link{example_comm}}.
#'
#' @format A data frame with one row per species and 4 columns:
#'   \describe{
#'     \item{species}{species name, \code{Genus_species};}
#'     \item{genus}{genus;}
#'     \item{family}{family;}
#'     \item{order}{order.}
#'   }
#' @source Taxonomy of the Mediterranean data set of the article introducing
#'   mrPD (in preparation).
#' @seealso \code{\link{example_comm}}, \code{\link{example_phylo}}
#' @examples
#' head(example_taxo)
#' table(example_taxo$order)
"example_taxo"

#' Example phylogenetic tree
#'
#' Dated, ultrametric phylogenetic tree of the species of
#' \code{\link{example_taxo}}, used with \code{\link{example_comm}}.
#'
#' @format An object of class \code{phylo} (see \code{\link[ape]{read.tree}})
#'   whose tip labels are species names, \code{Genus_species}.
#' @source Phylogeny of the Mediterranean data set of the article introducing
#'   mrPD (in preparation).
#' @seealso \code{\link{example_comm}}, \code{\link{example_taxo}}
#' @examples
#' ape::Ntip(example_phylo)
#' ape::is.ultrametric(example_phylo)
"example_phylo"
