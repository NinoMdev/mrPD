#' Glossary of the terms used in mrPD
#'
#' Definitions of the terms used in the documentation of mrPD.
#'
#' \describe{
#'   \item{Biological entity (BE)}{Unit of the community matrix: an OTU, MOTU,
#'     ASV, or any other unit assigned to a taxon or a list of species. BEs
#'     typically result from eDNA metabarcoding (OTUs, MOTUs or ASVs) or from 
#'     automated identification by deep learning classifiers. More generally, 
#'     a BE is any unit produced by a biodiversity monitoring method whose 
#'     identification may remain uncertain at species level.}
#'   \item{Completed community matrix}{Community matrix obtained after MRCA
#'     completion. It contains the BEs assigned to species, named \code{Genus_species}, and
#'     the partially assigned BEs whose representative species was added,
#'     named after their taxon (\code{genus_Genus}, \code{family_Family} or
#'     \code{complex_XX}). Partially assigned BEs whose MRCA clade was already
#'     covered by a species of the community are not included. Returned by
#'     \code{\link{mrca_completion}}, and by the metric functions when
#'     \code{return_completed = TRUE}.}
#'   \item{Completed taxonomy}{Taxonomy table containing:
#'     \itemize{
#'       \item the traditional taxonomy: the genus, family and order of each
#'         species;
#'       \item the complexes of candidate species: each complex is named
#'         \code{complex_XX} in the genus column, with one row per species of
#'         the complex and no family nor order.
#'     }
#'     A species can therefore appear several times: once in the traditional
#'     taxonomy, and once in each complex it belongs to. Every partially
#'     assigned BE must correspond to a taxon of the completed taxonomy, either
#'     a taxonomic rank (genus, family, order) or a complex of candidate species.
#'     \code{\link{build_taxo}} builds the completed taxonomy by adding to the
#'     taxonomy given by the user the complexes found in the community
#'     matrix.}
#'   \item{Complex of candidate species}{List of species to which a BE may
#'     belong, when it cannot be assigned to a single species. Two situations
#'     lead to a complex:
#'     \itemize{
#'       \item the identification method returns a list of candidate species
#'         independently of the taxonomy, so that the list does not necessarily
#'         correspond to a taxon (genus, family);
#'       \item the monitoring method cannot discriminate between some species,
#'         for instance species sharing an identical barcode sequence in eDNA
#'         metabarcoding studies.
#'     }}
#'   \item{Mixed-resolution community matrix}{Community matrix in which some
#'     BEs are assigned to species and others only to a genus, family, order or a
#'     complex of candidate species.}
#'   \item{Partially assigned BE}{BE assigned above species level (genus,
#'     family, order) or to a complex of candidate species.}
#'   \item{MRCA clade of a BE}{Clade descending from the most recent common
#'     ancestor (MRCA) of all the species to which the BE can belong, i.e. the
#'     species of the taxon (genus, family or complex of candidate species) to
#'     which it is assigned.}
#'   \item{MRCA completion}{Addition of the representative species of a
#'     partially assigned taxon when no species of the community belongs to its
#'     MRCA clade (see \code{\link{mrca_completion}}).}
#'   \item{Representative species}{Species of a taxon added to a community by
#'     the MRCA completion to stand for a partially assigned BE. By convention,
#'     it is the first species of the taxon in the taxonomy (for a complex
#'     created by \code{\link{build_taxo}}, the first in alphabetical order).
#'     With an ultrametric tree, the choice of this species does not change the
#'     metrics, except for phylogenetic endemism.}
#' }
#' @seealso \code{\link{mrca_completion}}, \code{\link{build_taxo}}
#' @name mrPD_glossary
NULL