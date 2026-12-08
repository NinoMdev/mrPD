# Standardised effect sizes (SES) of phylogenetic metrics of MRCA-completed
# communities.

#' Presence block of communities x columns
#' @param col_list List (one element per community) of column ids.
#' @param cols Column ids of the block.
#' @noRd
presence_block <- function(col_list, cols) {
  B <- matrix(0L, length(col_list), length(cols),
              dimnames = list(seq_along(col_list), cols))
  for (k in seq_along(col_list)) B[k, match(col_list[[k]], cols)] <- 1L
  B
}

#' Randomise a presence block with picante (independent swap)
#'
#' Blocks with fewer than 2 rows or columns, or empty, are returned unchanged.
#' @noRd
randomize_block <- function(B, swap_iterations) {
  if (nrow(B) < 2 || ncol(B) < 2 || sum(B) == 0) return(B)
  picante::randomizeMatrix(B, null.model = "independentswap", iterations = swap_iterations)
}

#' Column ids present in each community (row) of a block
#' @noRd
block_lists <- function(B, cols) {
  lapply(seq_len(nrow(B)), function(k) cols[B[k, ] > 0])
}

#' SES of a metric of MRCA-completed communities
#'
#' Null model: the block of the species assigned to species (communities x
#' species) and the block of the partially assigned taxa (communities x taxa) are
#' randomised independently with the independent swap algorithm, then each null
#' community is completed by MRCA completion.
#' @param metric "PD", "MPD" or "MNTD".
#' @noRd
ses_metric <- function(commu_mat, taxo_df, tree, taxo_lvl, metric, n_sim, swap_iterations,
                       include_root, ultrametric_tol, verbose, return_completed) {
  if (!is.numeric(n_sim) || n_sim < 2) stop("'n_sim' must be a number >= 2.", call. = FALSE)
  pc  <- prepare_completion(commu_mat, taxo_df, tree, taxo_lvl, ultrametric_tol, verbose)
  K   <- length(pc$ids)
  sp_all <- sort(unique(unlist(pc$sp_tips)))
  tx_all <- sort(unique(unlist(pc$cand)))
  U      <- sort(unique(c(sp_all, pc$taxa$rep_tip[tx_all])))   # every tip a null community can hold

  metric_fun <- switch(metric,
    PD   = function(sets) pd_of_sets(sets, pc$ti, include_root),
    MPD  = ,
    MNTD = {
      dis <- tip_distances(pc$tree, U)
      function(sets) mpd_mntd(presence_tips(sets, U, pc$tree, pc$ids), dis, tolower(metric))
    })

  obs <- metric_fun(pc$sets)
  Bs  <- presence_block(pc$sp_tips, sp_all)
  Bt  <- presence_block(pc$cand, tx_all)
  if (verbose) message("Null model: ", n_sim, " randomisations...")
  null <- vapply(seq_len(n_sim), function(b) {
    S_r  <- block_lists(randomize_block(Bs, swap_iterations), sp_all)
    c_r  <- block_lists(randomize_block(Bt, swap_iterations), tx_all)
    metric_fun(complete_sets(S_r, c_r, pc$ti, pc$taxa)$sets)
  }, numeric(K))
  null <- matrix(null, nrow = K)

  mu  <- apply(null, 1, function(x) mean(x[is.finite(x)]))
  sdv <- apply(null, 1, function(x) { x <- x[is.finite(x)]; if (length(x) > 1) stats::sd(x) else NA_real_ })
  ses <- (obs - mu) / sdv
  ses[!is.finite(ses)] <- NA_real_
  mu[!is.finite(mu)]   <- NA_real_

  values <- stats::setNames(list(obs, ses, mu, sdv),
                            c(metric, paste0("ses", metric), "null_mean", "null_sd"))
  metric_result(pc, values, return_completed)
}

#' Standardised effect sizes of phylogenetic metrics of MRCA-completed communities
#'
#' These functions complete the community matrix with \code{\link{mrca_completion}},
#' compute a phylogenetic metric for each completed community (see
#' \code{\link{raw_metrics}}) and its standardised effect size (SES) against a
#' null model produced using the independent swap algorithm (Gotelli, 2000) as implemented in \code{picante}(kembel et al, 2010):
#' \describe{
#'   \item{\code{mrsesPD()}}{Faith's phylogenetic diversity;}
#'   \item{\code{mrsesMPD()}}{mean pairwise distance;}
#'   \item{\code{mrsesMNTD()}}{mean nearest taxon distance.}
#' }
#' Null model: the block of the species assigned to species (communities x
#' species) and the block of the partially assigned taxa (communities x taxa,
#' only the levels of \code{taxo_lvl}) are
#' randomised independently with the independent swap algorithm
#' (\code{randomizeMatrix} of \code{picante}), which keeps the number of species and
#' of partially assigned BEs of each community and the frequency of each BE. Each
#' null community is then completed by MRCA completion, and the metric computed.
#' SES = (observed - mean of the null values) / standard deviation of the null
#' values. Use \code{\link{set.seed}} beforehand for reproducible results.
#'
#' @inheritParams raw_metrics
#' @param n_sim Number of null communities.
#' @param swap_iterations Number of swaps of each randomisation.
#' @return If \code{return_completed = FALSE}, a data frame with one row per
#'   community: \code{community}, \code{spec_tot}, \code{n_spec},
#'   \code{n_added_spec}, \code{n_not_added_spec} (see
#'   \code{\link{mrca_completion}}), the observed metric (\code{PD}, \code{MPD} or
#'   \code{MNTD}), its SES (\code{sesPD}, \code{sesMPD} or \code{sesMNTD}), and
#'   the mean and standard deviation of the null values (\code{null_mean},
#'   \code{null_sd}). If \code{return_completed = TRUE}, a list with this data
#'   frame (\code{metrics}) and the \link[=mrPD_glossary]{completed matrix} (\code{completed}).
#' @references
#' Gotelli, N.J. (2000) Null model analysis of species co-occurrence patterns.
#' Ecology 81, 2606-2621.
#'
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
#'                  1, 0, 1, 0,
#'                  1, 1, 0, 0), nrow = 4, byrow = TRUE,
#'                dimnames = list(paste0("site", 1:4),
#'                                c("Sparus_aurata", "genus_Gobius", "family_Sparidae",
#'                                  "Pomatoschistus_minutus")))
#' set.seed(1)
#' mrsesPD(comm, taxo, tree, n_sim = 19, swap_iterations = 100)
#' mrsesMPD(comm, taxo, tree, n_sim = 19, swap_iterations = 100)
#' mrsesMNTD(comm, taxo, tree, n_sim = 19, swap_iterations = 100)
#' @name ses_metrics
NULL

#' @rdname ses_metrics
#' @export
mrsesPD <- function(commu_mat, taxo_df, tree,
                    taxo_lvl = c("genus", "family", "complex"),
                    n_sim = 999, swap_iterations = 2000,
                    include_root = TRUE, ultrametric_tol = .Machine$double.eps^0.5,
                    verbose = TRUE, return_completed = FALSE) {
  ses_metric(commu_mat, taxo_df, tree, taxo_lvl, "PD", n_sim, swap_iterations, include_root,
             ultrametric_tol, verbose, return_completed)
}

#' @rdname ses_metrics
#' @export
mrsesMPD <- function(commu_mat, taxo_df, tree,
                     taxo_lvl = c("genus", "family", "complex"),
                     n_sim = 999, swap_iterations = 2000,
                     ultrametric_tol = .Machine$double.eps^0.5,
                     verbose = TRUE, return_completed = FALSE) {
  ses_metric(commu_mat, taxo_df, tree, taxo_lvl, "MPD", n_sim, swap_iterations, TRUE,
             ultrametric_tol, verbose, return_completed)
}

#' @rdname ses_metrics
#' @export
mrsesMNTD <- function(commu_mat, taxo_df, tree,
                      taxo_lvl = c("genus", "family", "complex"),
                      n_sim = 999, swap_iterations = 2000,
                      ultrametric_tol = .Machine$double.eps^0.5,
                      verbose = TRUE, return_completed = FALSE) {
  ses_metric(commu_mat, taxo_df, tree, taxo_lvl, "MNTD", n_sim, swap_iterations, TRUE,
             ultrametric_tol, verbose, return_completed)
}
