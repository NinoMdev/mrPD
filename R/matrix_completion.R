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
#' Unique species and taxa of the BEs used (several BEs assigned to the same
#' species or taxon count once; unused BEs are not counted).
#' n_species: species of the BEs assigned to species; n_partial: taxa of the
#' partially assigned BEs; n_total: n_species + n_partial; n_added: taxa whose
#' representative species was added; n_not_added: taxa not added (MRCA clade
#' already covered); n_completed: species of the completed community
#' (n_species + n_added).
#' @noRd
completion_counts <- function(sp_tips, cand, added, ids) {
  n_species <- lengths(sp_tips)
  n_partial <- lengths(cand)
  n_added   <- lengths(added)
  data.frame(community = ids, n_total = n_species + n_partial, n_species = n_species,
             n_partial = n_partial, n_added = n_added, n_not_added = n_partial - n_added,
             n_completed = n_species + n_added, row.names = NULL)
}
#' Unused BEs under their names in the community matrix given by the user
#'
#' build_taxo() renames the lists of candidate species complex_XX; the unused
#' complexes are reported under the original column names (one row per name).
#' @param unused Data frame be, reason (output of \code{parse_bes}).
#' @param complexes Data frame of the complexes (output of \code{build_taxo}).
#' @param be_orig Column names of the community matrix given by the user.
#' @return Data frame be, reason.
#' @noRd
unused_original_names <- function(unused, complexes, be_orig) {
  if (!nrow(unused) || !nrow(complexes)) return(unused)
  rows <- lapply(seq_len(nrow(unused)), function(i) {
    id   <- unused$be[i]
    orig <- c(if (id %in% be_orig) id, complexes$be[complexes$complex == id])
    if (!length(orig)) orig <- id
    data.frame(be = orig, reason = unused$reason[i])
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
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
  ### check input format (raw matrix, before build_taxo merges the columns of the complexes)
  pres <- check_commu(commu_mat)                              # communities x BEs, logical matrix
  bt   <- build_taxo(pres, taxo_df, verbose = verbose)        # add complexes to taxo_df and normalize their names
  pres <- as.matrix(bt$commu_mat) > 0                         # columns of identical complexes merged
  tree <- check_tree(tree, ultrametric_tol)
  tax  <- check_taxo(bt$taxo, tree, verbose = verbose)

  # index tree and taxo, such that it is easy and fast to get mrca clade of any species. 
  ti   <- index_tree(tree)
  taxa <- index_taxa(tax, tree$tip.label, ti)
  pb   <- parse_bes(colnames(pres), tree, taxa, taxo_lvl)
  unused <- unused_original_names(pb$unused, bt$complexes, colnames(commu_mat))
  if (nrow(unused) && verbose)
    message(nrow(unused), " BEs not used (see $unused).")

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
       unused = unused, complexes = bt$complexes)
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
#' the most recent common ancestor (MRCA) of the taxon (see the article introducing mrPD, in preparation).
#'
#' BE names in the community matrix give the assignment: \code{Genus_species} (assigned to species),
#' \code{genus_Genus}, \code{family_Family}, \code{order_Order},
#' \code{complex_XX} (\link[=mrPD_glossary]{complex} defined
#' in \code{taxo_df}) or
#' \code{complex_Genus_species1_Genus_species2_...} (\link[=mrPD_glossary]{list
#' of candidate species}, see \code{\link{build_taxo}}).
#'
#' To tell apart several BEs assigned to the same species or taxon, a suffix
#' may be added after the name, separated by an underscore (e.g.
#' \code{Gobius_niger_BE1}, \code{genus_Gobius_BE2}).
#' Suffixes are not allowed for complexes: neither 
#' after a list of candidate species nor after a
#' complex identifier (\code{complex_01_BE2} is not valid). A list of candidate
#' species must not carry an identifier either (\code{complex_01_Gobius_niger_Sparus_aurata}
#' is not valid).
#'
#' Only the partially assigned BEs whose level is in \code{taxo_lvl} are used
#' (by default genus, family and complexes, not order). BEs of the other
#' levels, species absent from the tree and taxa absent from the taxonomy are
#' not used; they are listed in \code{unused}. Several BEs assigned to the
#' same species or taxon in a community count once.
#'
#' By convention, the representative species of a taxon is its first species in 
#' \code{taxo_df} (for a complex created by \code{build_taxo()}, the first in alphabetical order).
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
#'   (see \code{\link[ape]{is.ultrametric}}). If the tree is not ultrametric
#'   within this tolerance, a warning is given, except by \code{\link{mrHill}}(),
#'   which stops: \pkg{entropart} needs an ultrametric tree. Within the tolerance,
#'   \code{mrHill()} extends the terminal branches so that the tree is exactly
#'   ultrametric.
#' @param verbose Logical. If \code{TRUE}, messages report ignored species and
#'   BEs and created complexes.
#' @return A list with elements:
#'   \describe{
#'     \item{matrix}{integer matrix of communities, containing :
#'       BEs assigned to species (named \code{Genus_species}) and added
#'       BEs (named \code{genus_Genus}, \code{family_Family},
#'       \code{order_Order} or \code{complex_XX}); only the BEs present in at least one community
#'       are kept;}
#'     \item{added}{list giving, for each community, the partially assigned
#'       BEs whose representative species was added, named as the columns of
#'       \code{matrix} (\code{genus_Genus}, \code{family_Family},
#'       \code{order_Order} or \code{complex_XX});}
#'     \item{counts}{data frame with, for each community, the number of unique
#'       species and taxa of the BEs used (several BEs assigned to the same
#'       species or taxon count once; BEs in \code{unused} are not counted):
#'       \code{n_total} (\code{n_species} + \code{n_partial}),
#'       \code{n_species} (species of the BEs assigned to species),
#'       \code{n_partial} (taxa of the partially assigned BEs),
#'       \code{n_added} (taxa whose representative species was added),
#'       \code{n_not_added} (taxa not added, their MRCA clade being already
#'       covered) and \code{n_completed} (species of the completed community,
#'       \code{n_species} + \code{n_added}, on which the metrics are computed);}
#'     \item{unused}{data frame of the BEs not used, under their names in
#'       \code{commu_mat}, with the reason;}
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
       added     = stats::setNames(lapply(pc$added, function(a)
         if (length(a)) taxon_column(a, pc$taxa) else character(0)), pc$ids),
       counts    = pc$counts,
       unused    = pc$unused,
       complexes = pc$complexes)
}
