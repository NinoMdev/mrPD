# MRCA completion of a community matrix.

#' Complete one community
#'
#' Taxa are taken from the smallest MRCA clade to the largest (ties: genus, then
#' family, then order); the representative species of a taxon is added if no
#' species of the community (detected or already added) lies in its MRCA clade.
#' @param S_pos Depth-first positions of the species assigned to species.
#' @param cand Global ids of the partially assigned taxa.
#' @param taxa Output of \code{index_taxa}.
#' @return Integer vector of the ids of the taxa whose representative was added.
#' @noRd
complete_mrca <- function(S_pos, cand, taxa) {
  if (!length(cand)) return(integer(0))
  cand  <- cand[order(taxa$size[cand], taxa$level[cand])]   # ties: genus -> family -> order
  cur   <- S_pos
  added <- integer(0)
  for (g in cand) {
    if (any(cur >= taxa$lo[g] & cur <= taxa$hi[g])) next    # MRCA clade already covered : don't add species
    added <- c(added, g)
    cur   <- c(cur, taxa$rep_pos[g])
  }
  added
}

#' Complete a list of communities
#'
#' @param sp_tips List (one element per community) of the tips of the species
#'   assigned to species.
#' @param cand List (one element per community) of the partially assigned taxa.
#' @param ti Output of \code{index_tree}.
#' @param taxa Output of \code{index_taxa}.
#' @return List with added (taxa added to each community) and sets (tips of each
#'   completed community: species assigned to species + representative species).
#' @noRd
complete_sets <- function(sp_tips, cand, ti, taxa) {
  added <- Map(function(S, cd) complete_mrca(ti$pos[S], cd, taxa), sp_tips, cand) # get BEs to add
  sets  <- Map(function(S, a) unique(c(S, taxa$rep_tip[a])), sp_tips, added) # get the sets of known and added species
  list(added = added, sets = sets)
}

#' Name of the column of an added taxon in the completed matrix
#'
#' genus_<Genus>, family_<Family>, order_<Order>, or complex_XX for complexes.
#' @noRd
taxon_column <- function(gid, taxa) {
  lab <- taxa$label[gid]
  lev <- mrpd_levels[taxa$level[gid]]
  ifelse(grepl("^complex_", lab), lab, paste0(lev, "_", lab))
}

#' Completed community matrix
#'
#' Communities x (species assigned to species, named Genus_species, and added
#' taxa, named after the taxon). Only the columns present at least once are kept.
#' @noRd
completed_matrix <- function(sp_tips, added, tree, taxa, ids) {
  cols <- Map(function(S, a) c(tree$tip.label[S], taxon_column(a, taxa)), sp_tips, added)
  all  <- unique(unlist(cols))
  mat  <- matrix(0L, length(ids), length(all), dimnames = list(ids, all))
  for (k in seq_along(ids)) mat[k, cols[[k]]] <- 1L
  mat
}

#' Counts of the species and taxa of each community
#'
#' n_spec: species assigned to species; spec_tot: n_spec + partially assigned
#' taxa; n_added_spec: taxa whose representative species was added;
#' n_not_added_spec: partially assigned taxa not added (MRCA clade already covered).
#' @noRd
completion_counts <- function(sp_tips, cand, added, ids) {
  n_spec <- lengths(sp_tips)
  n_part <- lengths(cand)
  n_add  <- lengths(added)
  data.frame(community = ids, spec_tot = n_spec + n_part, n_spec = n_spec,
             n_added_spec = n_add, n_not_added_spec = n_part - n_add,
             row.names = NULL)
}

#' Check, index and complete a community matrix
#'
#' Shared by mrca_completion() and the metric functions.
#' @return List with the checked tree, the tree and taxa indexes, the species and
#'   taxa of each community, the completion, the counts, the unused BEs and the
#'   complexes.
#' @noRd
prepare_completion <- function(commu_mat, taxo_df, tree, taxo_lvl, ultrametric_tol, verbose) {
  taxo_lvl <- check_taxo_lvl(taxo_lvl)
  bt   <- build_taxo(commu_mat, taxo_df, verbose = verbose)   # add complexes to taxo_df and normalize their names
  ### check input format
  pres <- check_commu(bt$commu_mat)                           # communities x BEs, boolean matrix
  tree <- check_tree(tree, ultrametric_tol)
  tax  <- check_taxo(bt$taxo, tree, verbose = verbose)

  # index tree and taxo, such that it is easy and fast to get mrca clade of any species. 
  ti   <- index_tree(tree)
  taxa <- index_taxa(tax, tree$tip.label, ti)
  pb   <- parse_bes(colnames(pres), tree, taxa, taxo_lvl)
  if (nrow(pb$unused) && verbose)
    message(nrow(pb$unused), " BEs not used (see $unused).")

  K      <- nrow(pres)
  is_sp  <- !is.na(pb$sp_tip)
  is_imp <- !is.na(pb$gid)
  
  #for each community : 
  # unique(): several BEs assigned to the same species or taxon count once
  sp_tips <- lapply(seq_len(K), function(k) unique(pb$sp_tip[is_sp & pres[k, ]]))
  cand    <- lapply(seq_len(K), function(k) unique(pb$gid[is_imp & pres[k, ]]))
  # for each community, complete_sets perform the mrca based completion using 
  # sp_tips (assigned BEs) can (partially assign BEs, to add or not) 
  # the indexed tree ti, and the indexed taxonomy taxa
  comp    <- complete_sets(sp_tips, cand, ti, taxa)
  ids     <- rownames(pres)

  list(tree = tree, ti = ti, taxa = taxa, ids = ids,
       sp_tips = sp_tips, cand = cand, added = comp$added, sets = comp$sets,
       counts = completion_counts(sp_tips, cand, comp$added, ids),
       unused = pb$unused, complexes = bt$complexes)
}

#' MRCA completion of a community matrix
#'
#' Generate a \link[=mrPD_glossary]{completed community matrix} from the observed 
#' community matrix, the taxonomy and the phylogeny. 
#' Completes each community with the \link[=mrPD_glossary]{biological entities} (BEs) that could not be
#' assigned to species. For each community, the taxa of its partially assigned
#' BEs (genus, family, order or complex of candidate species, depending on
#' \code{taxo_lvl}) are taken from the smallest \link[=mrPD_glossary]{MRCA clade}
#' to the largest (ties: genus and complex, then family, then order). The
#' \link[=mrPD_glossary]{representative species} of a taxon is added to the community if no species of
#' the community, assigned to species or already added, belongs to the clade of
#' the most recent common ancestor (MRCA) of the taxon (see method in in preparation article).
#'
#' BE names in the community matrix give the assignment: \code{Genus_species} (assigned to species),
#' \code{genus_Genus}, \code{family_Family}, \code{order_Order},
#' \code{complex_XX} (\link[=mrPD_glossary]{complex} defined
#' in \code{taxo_df}) or
#' \code{complex_Genus_species1_Genus_species2_...} (\link[=mrPD_glossary]{list
#' of candidate species}, see \code{\link{build_taxo}}). A suffix may follow,
#' separated by an underscore, except for lists of candidate species. Only the
#' partially assigned BEs whose level is in \code{taxo_lvl} are used (by
#' default genus, family and complexes, not order). BEs of the other levels,
#' species absent from the tree and unknown taxa are not used and reported in
#' \code{unused}. Several BEs assigned to the same species or taxon in a
#' community count once.
#'
#' By convention, the representative species of a taxon is its first species in \code{taxo_df}.
#' With an ultrametric tree, the metrics computed on a community do not depend on
#' the representative species, except phylogenetic endemism (PE), which depends 
#' on the branches shared between communities.
#'
#' @param commu_mat Matrix or data frame of communities (rows) x BEs (columns),
#'   abundances or presence / absence, with community and BE names. See \link[=mrPD_input_format]{the input format page} for details.
#' @param taxo_df Data frame with columns \code{species}, \code{genus},
#'   \code{family} and \code{order}. See \link[=mrPD_input_format]{the input format page} for details.
#' @param tree Rooted tree of class \code{phylo}, with branch lengths and
#'   species as tip labels. See \link[=mrPD_input_format]{the input format page} for details.
#' @param taxo_lvl Character vector, levels of the partially assigned BEs used
#'   by the completion, among \code{"genus"} (\code{genus_Genus}),
#'   \code{"family"} (\code{family_Family}), \code{"order"}
#'   (\code{order_Order}) and \code{"complex"} (complexes of candidate species,
#'   \code{complex_...}). Default: \code{c("genus", "family", "complex")}; BEs
#'   assigned to order are then not used. Add \code{"order"} to use them, or give
#'   e.g. \code{"genus"} to use only the BEs assigned to genus. The BEs of the
#'   other levels are reported in \code{unused}.
#' @param ultrametric_tol Tolerance used to check that the tree is ultrametric
#'   (see \code{\link[ape]{is.ultrametric}}); a warning is given if it is not.
#' @param verbose Logical. If \code{TRUE}, messages report ignored species and
#'   BEs and created complexes.
#' @return A list with elements:
#'   \describe{
#'     \item{matrix}{integer matrix of communities, containing :
#'       BEs assigned to species (named \code{Genus_species}) and added
#'       BEs (named \code{genus_Genus}, \code{family_Family},
#'       \code{order_Order} or \code{complex_XX}); only the BEs present in at least one community
#'       are kept;}
#'     \item{added}{list giving, for each community, the BEs whose
#'       representative species was added;}
#'     \item{counts}{data frame with, for each community: \code{spec_tot}
#'       (BEs assigned to species + partially assigned BEs), \code{n_spec}
#'       (BEs assigned to species), \code{n_added_spec} (BEs added by the
#'       completion) and \code{n_not_added_spec} (partially assigned BEs not
#'       added, their MRCA clade being already covered);}
#'     \item{unused}{data frame of the BEs not used, with the reason;}
#'     \item{complexes}{data frame of the complexes created from lists of
#'       candidate species (see \code{\link{build_taxo}}).}
#'   }
#' @examples
#' tree <- ape::read.tree(text = paste0(
#'   "(((Gobius_niger:1,Gobius_paganellus:1):1,Pomatoschistus_minutus:2):2,",
#'   "((Sparus_aurata:1,Diplodus_sargus:1):1,Diplodus_vulgaris:2):2);"))
#' taxo <- data.frame(
#'   species = tree$tip.label,
#'   genus   = c("Gobius", "Gobius", "Pomatoschistus", "Sparus", "Diplodus", "Diplodus"),
#'   family  = c(rep("Gobiidae", 3), rep("Sparidae", 3)),
#'   order   = c(rep("Gobiiformes", 3), rep("Spariformes", 3)))
#' comm <- matrix(c(1, 1, 0,
#'                  0, 1, 1,
#'                  1, 0, 1), nrow = 3, byrow = TRUE,
#'                dimnames = list(c("site1", "site2", "site3"),
#'                                c("Sparus_aurata", "genus_Gobius", "family_Sparidae")))
#' res <- mrca_completion(comm, taxo, tree)
#' res$matrix
#' res$counts
#' @export
mrca_completion <- function(commu_mat, taxo_df, tree,
                            taxo_lvl = c("genus", "family", "complex"),
                            ultrametric_tol = .Machine$double.eps^0.5, verbose = TRUE) {
  pc <- prepare_completion(commu_mat, taxo_df, tree, taxo_lvl, ultrametric_tol, verbose)
  list(matrix    = completed_matrix(pc$sp_tips, pc$added, pc$tree, pc$taxa, pc$ids),
       added     = stats::setNames(lapply(pc$added, function(a) pc$taxa$label[a]), pc$ids),
       counts    = pc$counts,
       unused    = pc$unused,
       complexes = pc$complexes)
}
