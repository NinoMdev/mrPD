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

#' Can a presence block be randomised by the independent swap?
#'
#' A swap needs a 2 x 2 checkerboard: two rows i and j, a column present in i
#' and absent from j, and a column present in j and absent from i. Without one
#' (fewer than 2 rows or columns, empty or full block, nested rows), the
#' independent swap of \pkg{picante} would never end.
#' @param B Integer presence matrix.
#' @return Logical.
#' @noRd
can_swap <- function(B) {
  if (nrow(B) < 2 || ncol(B) < 2) return(FALSE)
  A <- B %*% (1L - t(B))          # A[i, j]: number of columns present in i and absent from j
  any(A > 0 & t(A) > 0)
}

#' Null models of the SES
#' @noRd
null_models <- c("independentswap", "trialswap", "frequency", "richness")

#' Can a presence block be randomised by a null model?
#'
#' The swap models (\code{"independentswap"}, \code{"trialswap"}) need a
#' checkerboard (see \code{can_swap}); \code{"frequency"} and
#' \code{"richness"} only need a block holding at least one presence.
#' @param null_model One of \code{null_models}.
#' @return Logical.
#' @noRd
can_randomize <- function(B, null_model) {
  if (null_model %in% c("independentswap", "trialswap")) can_swap(B)
  else length(B) > 0 && sum(B) > 0
}

#' Randomise a presence block with \pkg{picante}
#'
#' Blocks that cannot be randomised (see \code{can_randomize}) are returned
#' unchanged.
#' @param null_model One of \code{null_models}, passed to
#'   \code{picante::randomizeMatrix()}.
#' @param swappable Output of \code{can_randomize(B, null_model)}, computed
#'   once for all the randomisations.
#' @noRd
randomize_block <- function(B, null_model, swap_iterations, swappable) {
  if (!swappable) return(B)
  picante::randomizeMatrix(B, null.model = null_model, iterations = swap_iterations)
}

#' Column ids present in each community (row) of a block
#' @noRd
block_lists <- function(B, cols) {
  lapply(seq_len(nrow(B)), function(k) cols[B[k, ] > 0])
}

#' Check a count argument (whole number >= min)
#' @noRd
check_count <- function(x, name, min) {
  if (!is.numeric(x) || length(x) != 1 || !is.finite(x) || x < min || x != round(x))
    stop(sprintf("'%s' must be a single whole number >= %d.", name, min), call. = FALSE)
  as.integer(x)
}

#' SES of a metric of MRCA-completed communities
#'
#' Null model: the block of the species assigned to species (communities x
#' species) and the block of the partially assigned taxa (communities x taxa) are
#' randomised independently with the independent swap algorithm, then each null
#' community is completed by MRCA completion.
#' @param metric "PD", "MPD", "MNTD", "PSV" or "VPD".
#' @noRd
ses_metric <- function(commu_mat, taxo_df, tree, taxo_lvl, metric, n_sim, null_model,
                       swap_iterations, include_root, ultrametric_tol, verbose,
                       return_completed) {
  null_model      <- match.arg(null_model, null_models)
  n_sim           <- check_count(n_sim, "n_sim", 2)
  swap_iterations <- check_count(swap_iterations, "swap_iterations", 1)
  check_flag(include_root, "include_root")
  pc  <- prepare_completion(commu_mat, taxo_df, tree, taxo_lvl, ultrametric_tol, verbose)
  K   <- length(pc$ids)
  sp_all <- sort(unique(unlist(pc$sp_tips))) # bloc species
  tx_all <- sort(unique(unlist(pc$cand)))    # bloc partially assigned BEs
  U      <- sort(unique(c(sp_all, pc$taxa$rep_tip[tx_all])))   # every tip a null community can hold: species + representative species of partially assigned BEs

  metric_fun <- switch(metric,  # metric to compute depending on metric arg: 
    PD   = function(sets) pd_of_sets(sets, pc$ti, include_root),
    MPD  = , # fallthrough option of switch: same function than MNTD, with  different metric arg. 
    MNTD = {
      dis <- tip_distances(pc$tree, U)
      function(sets) mpd_mntd(presence_tips(sets, U, pc$tree, pc$ids), dis, tolower(metric))
    },
    PSV  = {
      tree_U <- if (length(U) >= 2) tree_of_tips(pc$tree, U)
      function(sets) psv_of_presence(presence_tips(sets, U, pc$tree, pc$ids), tree_U)
    },
    VPD  = {
      dis <- tip_distances(pc$tree, U)
      function(sets) vpd_of_sets(sets, dis, pc$tree$tip.label)
    })

  obs <- metric_fun(pc$sets) #obs metric
  # get presence/absence matrix of species and partially assigned BEs
  Bs  <- presence_block(pc$sp_tips, sp_all)
  Bt  <- presence_block(pc$cand, tx_all)
  
  # blocks that cannot be randomised are kept as observed (the independent swap
  # of picante would never end)
  sw_s <- can_randomize(Bs, null_model)
  sw_t <- can_randomize(Bt, null_model)
  if (K >= 2 && !sw_s && sum(Bs) > 0)
    warning("The species assigned to species cannot be randomised (no two communities ",
            "differ in opposite ways): they are kept as observed in the null communities.",
            call. = FALSE)
  if (K >= 2 && !sw_t && sum(Bt) > 0)
    warning("The partially assigned BEs cannot be randomised (no two communities ",
            "differ in opposite ways): they are kept as observed in the null communities.",
            call. = FALSE)
  
  show_pb <- verbose && interactive()
  if (verbose) message("Null model (", null_model, "): ", n_sim, " randomisations...")
  if (show_pb) {
    pb <- utils::txtProgressBar(min = 0, max = n_sim, style = 3)
    on.exit(close(pb), add = TRUE)
  }
  null <- vapply(seq_len(n_sim), function(b) { # randomize and compute n_sim times the observed metric
    # randomize blocks, then turns each matrix in list of species (inverse of presence_bloc)
    S_r  <- block_lists(randomize_block(Bs, null_model, swap_iterations, sw_s), sp_all)
    c_r  <- block_lists(randomize_block(Bt, null_model, swap_iterations, sw_t), tx_all)
    if (show_pb) utils::setTxtProgressBar(pb, b)
    metric_fun(complete_sets(S_r, c_r, pc$ti, pc$taxa)$sets) # mrca completion of null communities then compute metrics. 
  }, numeric(K)) # each repetition return one value per community
  null <- matrix(null, nrow = K) # matrix of null metrics: row = community, column = repetitions. 

  # compute ses from null and observed metrics
  mu  <- apply(null, 1, function(x) mean(x[is.finite(x)]))
  sdv <- apply(null, 1, function(x) { x <- x[is.finite(x)]; if (length(x) > 1) stats::sd(x) else NA_real_ })
  ses <- (obs - mu) / sdv
  ses[!is.finite(ses)] <- NA_real_
  mu[!is.finite(mu)]   <- NA_real_
  zero <- !is.na(sdv) & sdv == 0
  if (any(zero))
    warning(sum(zero), " communities have null values with no variance (SES set to NA): ",
            paste(utils::head(pc$ids[zero], 5), collapse = ", "),
            if (sum(zero) > 5) ", ..." else "", call. = FALSE)
  # rank of the observed value among the observed and null values (ties averaged),
  # and its quantile, as in picante: p < 0.025 lower, p > 0.975 higher than expected
  rk <- vapply(seq_len(K), function(k) {
    x <- null[k, ]
    x <- x[is.finite(x)]
    if (!is.finite(obs[k]) || !length(x)) NA_real_ else rank(c(obs[k], x))[1]
  }, numeric(1))
  rk[zero] <- NA_real_                                  # no variance: rank not meaningful
  p_obs <- rk / (rowSums(is.finite(null)) + 1)
  
  values <- stats::setNames(list(obs, ses, mu, sdv, rk, p_obs),
                            c(metric, paste0("ses", metric), "null_mean", "null_sd",
                              "obs_rank", "obs_p"))
  metric_result(pc, values, return_completed)
}

#' Standardised effect sizes of phylogenetic metrics of MRCA-completed communities
#'
#' These functions complete the community matrix with \code{\link{mrca_completion}},
#' compute a phylogenetic metric for each completed community (see
#' \code{\link{raw_metrics}}) and its standardised effect size (SES) against a
#' null model produced with \code{randomizeMatrix} of \pkg{picante} (Kembel et al, 2010):
#' \describe{
#'   \item{\code{mrsesPD()}}{Faith's phylogenetic diversity;}
#'   \item{\code{mrsesMPD()}}{mean pairwise distance;}
#'   \item{\code{mrsesMNTD()}}{mean nearest taxon distance;}
#'   \item{\code{mrsesPSV()}}{phylogenetic species variability;}
#'   \item{\code{mrsesVPD()}}{variance of the pairwise phylogenetic distances.}
#' }
#' Null model: the block of the species assigned to species (communities x
#' species) and the block of the partially assigned taxa (communities x taxa,
#' only the levels of \code{taxo_lvl}) are
#' randomised independently with the algorithm chosen by \code{null_model}
#' (\code{randomizeMatrix} of \pkg{picante}). In each block, it keeps:
#' \describe{
#'   \item{\code{"independentswap"} (default)}{the number of BEs of each
#'     community and the frequency of each BE: \code{swap_iterations} successful
#'     swaps of 2 x 2 checkerboards (Gotelli, 2000);}
#'   \item{\code{"trialswap"}}{the same, with \code{swap_iterations} swap
#'     trials, successful or not (Miklos and Podani, 2004). Many trials fail:
#'     use more iterations than with \code{"independentswap"}. Faster for large
#'     matrices;}
#'   \item{\code{"frequency"}}{the frequency of each BE only: the presences of
#'     each BE are permuted among the communities, whose number of BEs varies;}
#'   \item{\code{"richness"}}{the number of BEs of each community only: the
#'     presences of each community are permuted among the BEs, all equally
#'     likely.}
#' }
#' The BEs are the species in the first block and the partially assigned BEs
#' in the second one. Each
#' null community is then completed by MRCA completion, and the metric computed.
#' SES = (observed - mean of the null values) / standard deviation of the null
#' values. Use \code{\link{set.seed}} beforehand for reproducible results.
#' 
#' With a swap model, a block in which no swap is possible (no two communities
#' differ in opposite ways, e.g. all the communities hold the same partially
#' assigned BEs) is kept as observed, with a warning. Communities whose null values have no variance
#' get an SES of \code{NA}, with a warning. As for the observed values (see
#' \code{\link{raw_metrics}}), MPD, MNTD and PSV need at least 2 species and VPD
#' at least 3: a null community with fewer species gives \code{NA}, which is
#' left out of the null values.
#'
#' With the swap models, computing time grows with \code{n_sim} x
#' \code{swap_iterations}; with the default values, expect several minutes on
#' large data sets. A progress bar is
#' shown in interactive sessions when \code{verbose = TRUE}.
#'
#' @inheritParams raw_metrics
#' @param n_sim Number of null communities.
#' @param null_model Null model: \code{"independentswap"} (default),
#'   \code{"trialswap"}, \code{"frequency"} or \code{"richness"} (see
#'   Details).
#' @param swap_iterations Number of swaps (\code{"independentswap"}) or of swap
#'   trials (\code{"trialswap"}) of each randomisation. Not used by
#'   \code{"frequency"} and \code{"richness"}.
#' @return If \code{return_completed = FALSE}, a data frame with one row per
#'   community: \code{community}, \code{n_total}, \code{n_species},
#'   \code{n_partial}, \code{n_added}, \code{n_not_added}, \code{n_completed}
#'   (see \code{\link{mrca_completion}}), the observed metric (\code{PD}, \code{MPD},
#'   \code{MNTD}, \code{PSV} or \code{VPD}), its SES (\code{sesPD}, \code{sesMPD},
#'   \code{sesMNTD}, \code{sesPSV} or \code{sesVPD}),
#'   the mean and standard deviation of the null values (\code{null_mean},
#'   \code{null_sd}), the rank of the observed value among the observed and
#'   null values (\code{obs_rank}) and its quantile (\code{obs_p} = obs_rank /
#'   (number of null values + 1)), as \code{pd.obs.p} in \pkg{picante}. Values
#'   of \code{obs_p} close to 0 (or 1) indicate an observed value lower (or
#'   higher) than expected: \code{obs_p} is the one-sided p-value of a lower
#'   value, and \code{1 - obs_p} approximately that of a higher value. If
#'   \code{return_completed = TRUE}, a list with this data frame
#'   (\code{metrics}) and the \link[=mrPD_glossary]{completed matrix}
#'   (\code{completed}).
#'   
#' @references
#' Gotelli, N.J. (2000) Null model analysis of species co-occurrence patterns.
#' Ecology 81, 2606-2621.
#'
#' Kembel, S.W., Cowan, P.D., Helmus, M.R., et al. (2010) Picante: R tools for
#' integrating phylogenies and ecology. Bioinformatics 26, 1463-1464.
#' \doi{10.1093/bioinformatics/btq166}
#'
#' Miklos, I. and Podani, J. (2004) Randomization of presence-absence matrices:
#' comments and new algorithms. Ecology 85, 86-92. \doi{10.1890/03-0101}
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
#' mrsesPSV(comm, taxo, tree, n_sim = 19, swap_iterations = 100)
#' mrsesVPD(comm, taxo, tree, n_sim = 19, swap_iterations = 100)
#' # other null models
#' mrsesPD(comm, taxo, tree, n_sim = 19, null_model = "trialswap", swap_iterations = 1000)
#' mrsesPD(comm, taxo, tree, n_sim = 19, null_model = "richness")
#' @name ses_metrics
NULL

#' @rdname ses_metrics
#' @export
mrsesPD <- function(commu_mat, taxo_df, tree,
                    taxo_lvl = c("genus", "family", "complex"),
                    n_sim = 999,
                    null_model = c("independentswap", "trialswap", "frequency", "richness"),
                    swap_iterations = 2000,
                    include_root = TRUE, ultrametric_tol = .Machine$double.eps^0.5,
                    verbose = TRUE, return_completed = FALSE) {
  ses_metric(commu_mat, taxo_df, tree, taxo_lvl, "PD", n_sim, null_model, swap_iterations,
             include_root, ultrametric_tol, verbose, return_completed)
}

#' @rdname ses_metrics
#' @export
mrsesMPD <- function(commu_mat, taxo_df, tree,
                     taxo_lvl = c("genus", "family", "complex"),
                     n_sim = 999,
                     null_model = c("independentswap", "trialswap", "frequency", "richness"),
                     swap_iterations = 2000,
                     ultrametric_tol = .Machine$double.eps^0.5,
                     verbose = TRUE, return_completed = FALSE) {
  ses_metric(commu_mat, taxo_df, tree, taxo_lvl, "MPD", n_sim, null_model, swap_iterations,
             TRUE, ultrametric_tol, verbose, return_completed)
}

#' @rdname ses_metrics
#' @export
mrsesMNTD <- function(commu_mat, taxo_df, tree,
                      taxo_lvl = c("genus", "family", "complex"),
                      n_sim = 999,
                      null_model = c("independentswap", "trialswap", "frequency", "richness"),
                      swap_iterations = 2000,
                      ultrametric_tol = .Machine$double.eps^0.5,
                      verbose = TRUE, return_completed = FALSE) {
  ses_metric(commu_mat, taxo_df, tree, taxo_lvl, "MNTD", n_sim, null_model, swap_iterations,
             TRUE, ultrametric_tol, verbose, return_completed)
}

#' @rdname ses_metrics
#' @export
mrsesPSV <- function(commu_mat, taxo_df, tree,
                     taxo_lvl = c("genus", "family", "complex"),
                     n_sim = 999,
                     null_model = c("independentswap", "trialswap", "frequency", "richness"),
                     swap_iterations = 2000,
                     ultrametric_tol = .Machine$double.eps^0.5,
                     verbose = TRUE, return_completed = FALSE) {
  ses_metric(commu_mat, taxo_df, tree, taxo_lvl, "PSV", n_sim, null_model, swap_iterations,
             TRUE, ultrametric_tol, verbose, return_completed)
}

#' @rdname ses_metrics
#' @export
mrsesVPD <- function(commu_mat, taxo_df, tree,
                     taxo_lvl = c("genus", "family", "complex"),
                     n_sim = 999,
                     null_model = c("independentswap", "trialswap", "frequency", "richness"),
                     swap_iterations = 2000,
                     ultrametric_tol = .Machine$double.eps^0.5,
                     verbose = TRUE, return_completed = FALSE) {
  ses_metric(commu_mat, taxo_df, tree, taxo_lvl, "VPD", n_sim, null_model, swap_iterations,
             TRUE, ultrametric_tol, verbose, return_completed)
}
