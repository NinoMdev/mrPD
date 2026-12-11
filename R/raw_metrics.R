# Phylogenetic metrics of MRCA-completed communities.

#' Phylogenetic diversity of a set of tips (fast)
#'
#' Sum of the lengths of the edges having at least one tip of the set below them.
#' @param pos Depth-first positions of the tips (see \code{index_tree}).
#' @param edge List with lo, hi (tip interval of the child node of each edge) and
#'   len (edge length).
#' @param include_root Logical; if \code{FALSE}, the edges above the MRCA of the
#'   set are not counted.
#' @return Numeric, the phylogenetic diversity.
#' @noRd
fast_pd <- function(pos, edge, include_root = TRUE) {
  cs <- sort(unique(pos))
  k  <- length(cs)
  if (k == 0) return(0)
  cnt <- findInterval(edge$hi, cs) - findInterval(edge$lo - 1, cs)   # tips of the set below each edge
  if (include_root) sum(edge$len[cnt > 0]) #PD = sum of the edge that have at least one tips under them in the community. 
  else if (k < 2) 0 else sum(edge$len[cnt > 0 & cnt < k])
}

#' PD of each completed community
#' @noRd
pd_of_sets <- function(sets, ti, include_root) {
  edge <- list(lo = ti$edge_lo, hi = ti$edge_hi, len = ti$edge_len)
  vapply(sets, function(s) fast_pd(ti$pos[s], edge, include_root), numeric(1))
}

#' Presence matrix of completed communities
#'
#' @param sets List of tip indices (one element per community).
#' @param U Tip indices used as columns.
#' @param tree Tree.
#' @param ids Community names.
#' @return Integer matrix communities x tips (labels as column names).
#' @noRd
presence_tips <- function(sets, U, tree, ids) {
  P <- matrix(0L, length(sets), length(U), dimnames = list(ids, tree$tip.label[U]))
  for (k in seq_along(sets)) P[k, match(sets[[k]], U)] <- 1L
  P
}

#' Tree reduced to a set of tips
#' @noRd
tree_of_tips <- function(tree, U) ape::keep.tip(tree, tree$tip.label[U])

#' Cophenetic distances between a set of tips
#'
#' A tree cannot be reduced to a single tip: with fewer than 2 tips, a matrix of
#' zeros is returned (the metrics then give NA).
#' @noRd
tip_distances <- function(tree, U) {
  lab <- tree$tip.label[U]
  if (length(U) < 2) return(matrix(0, length(U), length(U), dimnames = list(lab, lab)))
  stats::cophenetic(tree_of_tips(tree, U))
}

#' Mean pairwise distance or mean nearest taxon distance of presence rows
#' @noRd
mpd_mntd <- function(P, dis, which = c("mpd", "mntd")) {
  which <- match.arg(which)
  f <- if (which == "mpd") picante::mpd else picante::mntd
  f(P, dis, abundance.weighted = FALSE)
}

#' Ultrametric copy of a tree that is ultrametric within a tolerance
#'
#' Terminal branches are extended so that all the tips are at the same distance
#' from the root (removes rounding errors). Stops if the tree is not ultrametric
#' within \code{tol}.
#' @noRd
make_ultrametric <- function(tree, tol) {
  ntip <- ape::Ntip(tree)
  d    <- ape::node.depth.edgelength(tree)[seq_len(ntip)] #get distance from nodes or tips to root
  if (!ape::is.ultrametric(tree, tol = tol))
    stop(sprintf(paste0("The tree is not ultrametric within ultrametric_tol = %g ",
                        "(root-to-tip distances differ by %.3g, i.e. %.3g relative to the ",
                        "longest one). Increase 'ultrametric_tol' or make the tree ultrametric ",
                        "(e.g. phytools::force.ultrametric(tree, method = \"extend\"))."),
                 tol, max(d) - min(d), (max(d) - min(d)) / max(d)),
         call. = FALSE)
  term <- tree$edge[, 2] <= ntip # get terminal edge (edge for which children = species)
  tree$edge.length[term] <- tree$edge.length[term] + (max(d) - d[tree$edge[term, 2]]) # adjust terminal branch such that all distances from root to tips are the same. 
  tree
}

#' Result of a metric function
#'
#' Data frame of the counts and of the metric values, and, if return_completed,
#' a list with this data frame and the completed matrix.
#' @noRd
metric_result <- function(pc, values, return_completed) {
  df <- cbind(pc$counts, as.data.frame(values, optional = TRUE)) # transform list in dataframe with each element of the list as column.
  rownames(df) <- NULL
  if (!return_completed) return(df)
  list(metrics   = df,
       completed = completed_matrix(pc$sp_tips, pc$added, pc$tree, pc$taxa, pc$ids))
}

#' Check a logical flag (TRUE or FALSE)
#' @noRd
check_flag <- function(x, name) {
  if (!is.logical(x) || length(x) != 1 || is.na(x))
    stop(sprintf("'%s' must be TRUE or FALSE.", name), call. = FALSE)
  invisible(x)
}

#' Stop if a suggested package is needed and not installed
#' @noRd
need_package <- function(pkg, fun) {
  if (!requireNamespace(pkg, quietly = TRUE))
    stop("Package '", pkg, "' is needed for ", fun, "(). Install it with ",
         "install.packages(\"", pkg, "\").", call. = FALSE)
  invisible(TRUE)
}

#' Phylogenetic metrics of MRCA-completed communities
#'
#' These functions complete the taxonomy using \code{\link{build_taxo}},
#' complete the community matrix with \code{\link{mrca_completion}}
#' and compute a phylogenetic metric for each \link[=mrPD_glossary]{completed community} (species
#' assigned to species and \link[=mrPD_glossary]{representative species} of the 
#' added \link[=mrPD_glossary]{BEs}), in presence / absence:
#' 
#' \describe{
#'   \item{\code{mrPD()}}{Faith's phylogenetic diversity;}
#'   \item{\code{mrMPD()}}{mean pairwise distance;}
#'   \item{\code{mrMNTD()}}{mean nearest taxon distance;}
#'   \item{\code{mrPSV()}}{phylogenetic species variability;}
#'   \item{\code{mrVPD()}}{variance of the pairwise phylogenetic distances;}
#'   \item{\code{mrPE()}}{phylogenetic endemism (\code{phyloregion::phylo_endemism}),
#'     computed on all the communities together;}
#'   \item{\code{mrHill()}}{phylogenetic Hill numbers of orders \code{q} (Chao et al.
#'     2010; \code{entropart::PhyloDiversity}), on the whole tree.}
#' }
#' MPD, MNTD and PSV need at least 2 species and VPD at least 3 (\code{NA}
#' otherwise). mrMPD, mrMNTD, mrPSV use the corresponding function in the \pkg{picante} package (Kembel et al. 2010).
#' \code{mrPE()} needs the packages \pkg{phyloregion} and \pkg{Matrix},
#' \code{mrHill()} the package \pkg{entropart}.
#' The tree should be ultrametric (see \code{\link{mrPD_input_format}}). If it is
#' not, within \code{ultrametric_tol}, all the functions give a warning, except
#' \code{mrHill()}, which stops, because \pkg{entropart} needs an ultrametric
#' tree.
#'
#' @inheritParams mrca_completion
#' @param include_root Logical. If \code{TRUE} (default), the PD includes the
#'   branches from the root of the tree to the MRCA of the community.
#' @param q Numeric vector of distinct orders of the Hill numbers.
#' @param n_cores Number of cores used internally by \pkg{entropart}. Default: \code{getOption("mc.cores", 2L)}
#' 
#' @param return_completed Logical. If \code{TRUE}, the completed community matrix
#'   is also returned (see \code{\link{mrca_completion}}).
#' @return If \code{return_completed = FALSE}, a data frame with one row per
#'   community: \code{community}, \code{n_total}, \code{n_species},
#'   \code{n_partial}, \code{n_added}, \code{n_not_added}, \code{n_completed}
#'   (see \code{\link{mrca_completion}}), and the metric (\code{PD}, \code{MPD},
#'   \code{MNTD}, \code{PSV}, \code{VPD}, \code{PE}, or one column
#'   \code{Hill_q} per order). If \code{return_completed = TRUE}, a list with
#'   this data frame (\code{metrics}) and the \link[=mrPD_glossary]{completed matrix} (\code{completed}).
#' @references
#' Chao, A., Chiu, C.-H. and Jost, L. (2010) Phylogenetic diversity measures based
#' on Hill numbers. Philosophical Transactions of the Royal Society B 365,
#' 3599-3609.
#' Kembel, S.W., Cowan, P.D., Helmus, M.R., et al. (2010) Picante: R tools for
#' integrating phylogenies and ecology. Bioinformatics 26, 1463-1464.
#' \doi{10.1093/bioinformatics/btq166}
#' @examples
#' tree <- ape::read.tree(text = paste0(
#'   "(((Gobius_niger:1,Gobius_paganellus:1):1,Pomatoschistus_minutus:2):2,",
#'   "((Sparus_aurata:1,Diplodus_sargus:1):1,Diplodus_vulgaris:2):2);"))
#' taxo <- data.frame(
#'   species = tree$tip.label,
#'   genus   = c("Gobius", "Gobius", "Pomatoschistus", "Sparus", "Diplodus", "Diplodus"),
#'   family  = c(rep("Gobiidae", 3), rep("Sparidae", 3)),
#'   order   = c(rep("Gobiiformes", 3), rep("Spariformes", 3)))
#' comm <- matrix(c(1, 1, 0, 1,
#'                  0, 1, 1, 1,
#'                  1, 0, 1, 0), nrow = 3, byrow = TRUE,
#'                dimnames = list(c("site1", "site2", "site3"),
#'                                c("Sparus_aurata", "genus_Gobius", "family_Sparidae",
#'                                  "Pomatoschistus_minutus")))
#' mrPD(comm, taxo, tree)
#' mrMPD(comm, taxo, tree)
#' mrMNTD(comm, taxo, tree)
#' mrPSV(comm, taxo, tree)
#' mrVPD(comm, taxo, tree, return_completed = TRUE)
#' \donttest{
#' # mrPE() and mrHill() need suggested packages, longer to load
#' if (requireNamespace("phyloregion", quietly = TRUE) &&
#'     requireNamespace("Matrix", quietly = TRUE)) mrPE(comm, taxo, tree)
#' if (requireNamespace("entropart", quietly = TRUE)) mrHill(comm, taxo, tree, n_cores = 1)
#' }
#' @name raw_metrics
NULL

#' @rdname raw_metrics
#' @export
mrPD <- function(commu_mat, taxo_df, tree,
                 taxo_lvl = c("genus", "family", "complex"),
                 include_root = TRUE,
                 ultrametric_tol = .Machine$double.eps^0.5, verbose = TRUE,
                 return_completed = FALSE) {
  check_flag(include_root, "include_root")
  pc <- prepare_completion(commu_mat, taxo_df, tree, taxo_lvl, ultrametric_tol, verbose)
  metric_result(pc, list(PD = pd_of_sets(pc$sets, pc$ti, include_root)), return_completed)
}

#' @rdname raw_metrics
#' @export
mrMPD <- function(commu_mat, taxo_df, tree,
                  taxo_lvl = c("genus", "family", "complex"),
                  ultrametric_tol = .Machine$double.eps^0.5, verbose = TRUE,
                  return_completed = FALSE) {
  pc  <- prepare_completion(commu_mat, taxo_df, tree, taxo_lvl, ultrametric_tol, verbose)
  U   <- sort(unique(unlist(pc$sets))) #all the species in the community
  dis <- tip_distances(pc$tree, U) #get the cophenetic distance of the communities species in tree
  P   <- presence_tips(pc$sets, U, pc$tree, pc$ids) #make presence/absence matrix from list of species and list of commuities
  metric_result(pc, list(MPD = mpd_mntd(P, dis, "mpd")), return_completed)
}

#' @rdname raw_metrics
#' @export
mrMNTD <- function(commu_mat, taxo_df, tree,
                   taxo_lvl = c("genus", "family", "complex"),
                   ultrametric_tol = .Machine$double.eps^0.5, verbose = TRUE,
                   return_completed = FALSE) {
  pc  <- prepare_completion(commu_mat, taxo_df, tree, taxo_lvl, ultrametric_tol, verbose)
  U   <- sort(unique(unlist(pc$sets)))
  dis <- tip_distances(pc$tree, U)
  P   <- presence_tips(pc$sets, U, pc$tree, pc$ids)
  metric_result(pc, list(MNTD = mpd_mntd(P, dis, "mntd")), return_completed)
}

#' @rdname raw_metrics
#' @export
mrPSV <- function(commu_mat, taxo_df, tree,
                  taxo_lvl = c("genus", "family", "complex"),
                  ultrametric_tol = .Machine$double.eps^0.5, verbose = TRUE,
                  return_completed = FALSE) {
  pc <- prepare_completion(commu_mat, taxo_df, tree, taxo_lvl, ultrametric_tol, verbose)
  U  <- sort(unique(unlist(pc$sets)))
  P  <- presence_tips(pc$sets, U, pc$tree, pc$ids)
  K  <- nrow(P)
  # psv() of picante needs at least two communities: in case there is only one, we duplicate the first community, then drop it;
  # with fewer than 2 species in all the communities, PSV is NA
  psv <- if (length(U) < 2) rep(NA_real_, K) else
    picante::psv(P[c(seq_len(K), 1L), , drop = FALSE], tree_of_tips(pc$tree, U),
                 compute.var = FALSE)$PSVs[seq_len(K)]
  metric_result(pc, list(PSV = psv), return_completed)
}

#' @rdname raw_metrics
#' @export
mrVPD <- function(commu_mat, taxo_df, tree,
                  taxo_lvl = c("genus", "family", "complex"),
                  ultrametric_tol = .Machine$double.eps^0.5, verbose = TRUE,
                  return_completed = FALSE) {
  pc  <- prepare_completion(commu_mat, taxo_df, tree, taxo_lvl, ultrametric_tol, verbose)
  U   <- sort(unique(unlist(pc$sets)))
  dis <- tip_distances(pc$tree, U)
  lab <- pc$tree$tip.label
  vpd <- vapply(pc$sets, function(s) {
    if (length(s) < 3) return(NA_real_)
    d <- dis[lab[s], lab[s]]
    stats::var(d[lower.tri(d)])
  }, numeric(1))
  metric_result(pc, list(VPD = vpd), return_completed)
}

#' @rdname raw_metrics
#' @export
mrPE <- function(commu_mat, taxo_df, tree,
                 taxo_lvl = c("genus", "family", "complex"),
                 ultrametric_tol = .Machine$double.eps^0.5, verbose = TRUE,
                 return_completed = FALSE) {
  need_package("phyloregion", "mrPE")
  need_package("Matrix", "mrPE")
  pc <- prepare_completion(commu_mat, taxo_df, tree, taxo_lvl, ultrametric_tol, verbose)
  U  <- sort(unique(unlist(pc$sets)))
  P  <- presence_tips(pc$sets, U, pc$tree, pc$ids)
  pe <- phyloregion::phylo_endemism(Matrix::Matrix(P, sparse = TRUE), pc$tree) # using sparse matrix to reduce memory usage
  metric_result(pc, list(PE = as.numeric(pe[pc$ids])), return_completed)
}

#' @rdname raw_metrics
#' @export
mrHill <- function(commu_mat, taxo_df, tree,
                   taxo_lvl = c("genus", "family", "complex"),
                   q = c(1, 2),
                   n_cores = getOption("mc.cores", 2L),
                   ultrametric_tol = .Machine$double.eps^0.5, verbose = TRUE,
                   return_completed = FALSE) {
  need_package("entropart", "mrHill")
  if (!is.numeric(q) || !length(q) || anyNA(q) || any(!is.finite(q)) || anyDuplicated(q))
    stop("'q' must be a numeric vector of distinct, finite orders.", call. = FALSE)
  pc <- prepare_completion(commu_mat, taxo_df, tree, taxo_lvl, ultrametric_tol, verbose)
  ## preprocessing tree:
  ## Preprocess.Tree does not have tolerance regarding ultrametrism of the tree:
  ## we force it as ultrametric (error if departure from ultrametrism is higher than  ultrametric_tol).
  pp <- entropart::Preprocess.Tree(make_ultrametric(pc$tree, ultrametric_tol)) 

  # cores used internally by entropart (parallel::mclapply),
  # on windows, forcing n_cores = 1 as fork process does not exist on windows. 
  if (.Platform$OS.type == "windows") n_cores <- 1L
  old <- options(mc.cores = n_cores) # keeping the old n_cores optipns
  on.exit(options(old), add = TRUE)  # restores the option mc.cores on exit

  lab <- pc$tree$tip.label
  out <- vapply(pc$sets, function(s) { # compute hills for each community
    if (length(s) == 0) return(rep(NA_real_, length(q)))
    if (length(s) == 1) return(rep(1, length(q)))          # entropart needs 2 species
    ps <- stats::setNames(rep(1 / length(s), length(s)), lab[s])
    vapply(q, function(qq) unname(entropart::PhyloDiversity(ps, q = qq, Tree = pp,
                                     CheckArguments = FALSE)$Total), numeric(1))
  }, numeric(length(q)))
  out <- matrix(out, nrow = length(pc$sets), byrow = TRUE,
                dimnames = list(NULL, paste0("Hill_q", q))) # get a matrix with column = hills for each q, and line = community
  metric_result(pc, as.data.frame(out), return_completed)
}
