# Equivalence with picante: on communities of species only, the block of the
# partially assigned BEs is empty, so the null model is the independent swap of
# the community matrix, as in picante. With the same seed, the null values are
# identical only because (1) both draw the random numbers in the same order and
# (2) the columns of comm_species are in the order of the tips of the tree, the
# order of the block of species in ses_metric(). These tests depend on the
# internals of picante: they are skipped on CRAN and run locally and on CI.

n_sim <- 19
n_swap <- 100

test_that("mrsesPD() equals picante::ses.pd() on species only", {
  skip_on_cran()
  set.seed(1)
  res <- mrsesPD(comm_species, taxo_test, tree_test, n_sim = n_sim,
                 swap_iterations = n_swap, verbose = FALSE)
  set.seed(1)
  ref <- picante::ses.pd(comm_species, tree_test, null.model = "independentswap",
                         runs = n_sim, iterations = n_swap, include.root = TRUE)
  expect_equal(res$PD, ref$pd.obs)
  expect_equal(res$null_mean, ref$pd.rand.mean)
  expect_equal(res$null_sd, ref$pd.rand.sd)
  expect_equal(res$sesPD, ref$pd.obs.z)
  expect_equal(res$obs_rank, unname(ref$pd.obs.rank))
  expect_equal(res$obs_p, unname(ref$pd.obs.p))
})

test_that("mrsesMPD() equals picante::ses.mpd() on species only", {
  skip_on_cran()
  dis <- stats::cophenetic(tree_test)
  set.seed(2)
  res <- mrsesMPD(comm_species, taxo_test, tree_test, n_sim = n_sim,
                  swap_iterations = n_swap, verbose = FALSE)
  set.seed(2)
  ref <- picante::ses.mpd(comm_species, dis, null.model = "independentswap",
                          runs = n_sim, iterations = n_swap)
  expect_equal(res$MPD, ref$mpd.obs)
  expect_equal(res$null_mean, ref$mpd.rand.mean)
  expect_equal(res$null_sd, ref$mpd.rand.sd)
  expect_equal(res$sesMPD, ref$mpd.obs.z)
})

test_that("mrsesMNTD() equals picante::ses.mntd() on species only", {
  skip_on_cran()
  dis <- stats::cophenetic(tree_test)
  set.seed(3)
  res <- mrsesMNTD(comm_species, taxo_test, tree_test, n_sim = n_sim,
                   swap_iterations = n_swap, verbose = FALSE)
  set.seed(3)
  ref <- picante::ses.mntd(comm_species, dis, null.model = "independentswap",
                           runs = n_sim, iterations = n_swap)
  expect_equal(res$MNTD, ref$mntd.obs)
  expect_equal(res$null_mean, ref$mntd.rand.mean)
  expect_equal(res$null_sd, ref$mntd.rand.sd)
  expect_equal(res$sesMNTD, ref$mntd.obs.z)
})

# Properties of the null model, independent of the internals of picante

test_that("mrsesPD() equals picante::ses.pd() with the other null models", {
  skip_on_cran()
  for (nm in c("trialswap", "frequency", "richness")) {
    set.seed(3)
    res <- mrsesPD(comm_species, taxo_test, tree_test, n_sim = n_sim, null_model = nm,
                   swap_iterations = n_swap, verbose = FALSE)
    set.seed(3)
    ref <- picante::ses.pd(comm_species, tree_test, null.model = nm, runs = n_sim,
                           iterations = n_swap, include.root = TRUE)
    expect_equal(res$null_mean, ref$pd.rand.mean)
    expect_equal(res$null_sd, ref$pd.rand.sd)
    expect_equal(res$sesPD, ref$pd.obs.z)
  }
})

test_that("the randomisation keeps the row and column sums of a block", {
  B <- (comm_species > 0) * 1L
  set.seed(10)
  R <- mrPD:::randomize_block(B, "independentswap", n_swap, mrPD:::can_swap(B))
  expect_equal(rowSums(R), rowSums(B))      # richness of each community
  expect_equal(colSums(R), colSums(B))      # frequency of each species
  expect_true(all(R %in% c(0L, 1L)))
  expect_false(identical(R, B))             # the block was actually randomised
})

test_that("each null model keeps the sums it should keep", {
  B <- (comm_species > 0) * 1L
  set.seed(13)
  R <- mrPD:::randomize_block(B, "trialswap", 1000, mrPD:::can_swap(B))
  expect_equal(rowSums(R), rowSums(B))
  expect_equal(colSums(R), colSums(B))
  R <- mrPD:::randomize_block(B, "richness", n_swap, TRUE)
  expect_equal(rowSums(R), rowSums(B))      # richness of each community
  R <- mrPD:::randomize_block(B, "frequency", n_swap, TRUE)
  expect_equal(colSums(R), colSums(B))      # frequency of each species
})

test_that("the null values are those of the raw metric on randomised matrices", {
  # on species only, the null communities are the randomised community matrices
  B <- (comm_species > 0) * 1L
  for (nm in c("independentswap", "trialswap", "frequency", "richness")) {
    set.seed(14)
    res <- suppressWarnings(mrsesPD(comm_species, taxo_test, tree_test, n_sim = n_sim,
                                    null_model = nm, swap_iterations = n_swap,
                                    verbose = FALSE))
    sw <- mrPD:::can_randomize(B, nm)
    set.seed(14)
    null <- vapply(seq_len(n_sim), function(i)
      suppressWarnings(mrPD(mrPD:::randomize_block(B, nm, n_swap, sw), taxo_test, tree_test,
           verbose = FALSE))$PD, numeric(nrow(B)))
    expect_equal(res$null_mean, unname(rowMeans(null)))
    expect_equal(res$null_sd, unname(apply(null, 1, stats::sd)))
  }
})

test_that("the SES is computed from the null values on species only", {
  set.seed(11)
  res <- mrsesPD(comm_species, taxo_test, tree_test, n_sim = n_sim,
                 swap_iterations = n_swap, verbose = FALSE)
  expect_equal(res$PD, mrPD(comm_species, taxo_test, tree_test, verbose = FALSE)$PD)
  expect_equal(res$sesPD, (res$PD - res$null_mean) / res$null_sd)
  expect_true(all(res$obs_p > 0 & res$obs_p <= 1))
})

test_that("observed values are those of the raw metric functions", {
  set.seed(4)
  res <- suppressWarnings(mrsesPD(comm_mixed, taxo_test, tree_test, n_sim = n_sim,
                 swap_iterations = n_swap, verbose = FALSE))
  expect_equal(res$PD, mrPD(comm_mixed, taxo_test, tree_test, verbose = FALSE)$PD)
  set.seed(4)
  res <- suppressWarnings(mrsesMNTD(comm_mixed, taxo_test, tree_test, n_sim = n_sim,
                   swap_iterations = n_swap, verbose = FALSE))
  expect_equal(res$MNTD, mrMNTD(comm_mixed, taxo_test, tree_test, verbose = FALSE)$MNTD)
  set.seed(4)
  res <- suppressWarnings(mrsesPSV(comm_mixed, taxo_test, tree_test, n_sim = n_sim,
                   swap_iterations = n_swap, verbose = FALSE))
  expect_equal(res$PSV, mrPSV(comm_mixed, taxo_test, tree_test, verbose = FALSE)$PSV)
  set.seed(4)
  res <- suppressWarnings(mrsesVPD(comm_mixed, taxo_test, tree_test, n_sim = n_sim,
                   swap_iterations = n_swap, verbose = FALSE))
  expect_equal(res$VPD, mrVPD(comm_mixed, taxo_test, tree_test, verbose = FALSE)$VPD)
})

test_that("the null values of PSV and VPD are those of the raw metric functions", {
  # with n_sim null communities, the null mean and sd are those of mrPSV() and
  # mrVPD() applied to the null communities: checked on species only, where the
  # null communities are those of the independent swap
  for (m in c("PSV", "VPD")) {
    fun <- get(paste0("mrses", m))
    set.seed(12)
    res <- suppressWarnings(fun(comm_species, taxo_test, tree_test, n_sim = n_sim,
                                swap_iterations = n_swap, verbose = FALSE))
    B <- (comm_species > 0) * 1L
    set.seed(12)
    null <- vapply(seq_len(n_sim), function(i) {
      R <- mrPD:::randomize_block(B, "independentswap", n_swap, mrPD:::can_swap(B))
      get(paste0("mr", m))(R, taxo_test, tree_test, verbose = FALSE)[[m]]
    }, numeric(nrow(B)))
    expect_equal(res$null_mean, unname(rowMeans(null)))
    expect_equal(res$null_sd, unname(apply(null, 1, stats::sd)))
    expect_equal(res[[paste0("ses", m)]], (res[[m]] - res$null_mean) / res$null_sd)
  }
})

test_that("SES = (observed - null mean) / null sd on mixed-resolution communities", {
  set.seed(5)
  res <- mrsesPD(comm_mixed, taxo_test, tree_test, n_sim = n_sim,
                 swap_iterations = n_swap, verbose = FALSE)
  expect_equal(res$sesPD, (res$PD - res$null_mean) / res$null_sd)
  expect_true(all(res$null_sd > 0))
})

test_that("results are reproducible with set.seed()", {
  set.seed(6)
  a <- suppressWarnings(mrsesMPD(comm_mixed, taxo_test, tree_test, n_sim = n_sim,
                swap_iterations = n_swap, verbose = FALSE))
  set.seed(6)
  b <- suppressWarnings(mrsesMPD(comm_mixed, taxo_test, tree_test, n_sim = n_sim,
                swap_iterations = n_swap, verbose = FALSE))
  expect_identical(a, b)
})

test_that("the result has the expected structure", {
  set.seed(7)
  res <- mrsesPD(comm_mixed, taxo_test, tree_test, n_sim = n_sim,
                 swap_iterations = n_swap, verbose = FALSE, return_completed = TRUE)
  expect_named(res, c("metrics", "completed"))
  expect_identical(names(res$metrics),
                   c("community", "n_total", "n_species", "n_partial", "n_added", "n_not_added",
                     "n_completed", "PD", "sesPD", "null_mean", "null_sd", "obs_rank", "obs_p"))
  for (m in c("PSV", "VPD")) {
    set.seed(7)
    res <- suppressWarnings(get(paste0("mrses", m))(comm_mixed, taxo_test, tree_test,
                                                    n_sim = n_sim, swap_iterations = n_swap,
                                                    verbose = FALSE))
    expect_identical(names(res),
                     c("community", "n_total", "n_species", "n_partial", "n_added",
                       "n_not_added", "n_completed", m, paste0("ses", m), "null_mean",
                       "null_sd", "obs_rank", "obs_p"))
  }
})


test_that("the null model only uses the BEs of the levels of taxo_lvl", {
  keep <- !grepl("^(family|complex)_", colnames(comm_mixed))
  set.seed(8)
  a <- suppressWarnings(mrsesPD(comm_mixed, taxo_test, tree_test, taxo_lvl = "genus", n_sim = n_sim,
               swap_iterations = n_swap, verbose = FALSE))
  set.seed(8)
  b <- suppressWarnings(mrsesPD(comm_mixed[, keep], taxo_test, tree_test, n_sim = n_sim,
               swap_iterations = n_swap, verbose = FALSE))
  expect_equal(a, b)
})

test_that("blocks with no possible swap are detected", {
  expect_false(mrPD:::can_swap(matrix(1L, 3, 3)))                              # full
  expect_false(mrPD:::can_swap(rbind(c(1L, 1L, 1L), c(1L, 1L, 0L), c(1L, 0L, 0L))))  # nested
  expect_true(mrPD:::can_swap(rbind(c(1L, 0L), c(0L, 1L))))                    # checkerboard
})

test_that("only the swap models need a checkerboard", {
  full <- matrix(1L, 3, 3)
  expect_false(mrPD:::can_randomize(full, "independentswap"))
  expect_false(mrPD:::can_randomize(full, "trialswap"))
  expect_true(mrPD:::can_randomize(full, "frequency"))
  expect_true(mrPD:::can_randomize(full, "richness"))
  expect_false(mrPD:::can_randomize(matrix(0L, 3, 0), "richness"))   # empty block
  # a block that cannot be swapped gives no warning with frequency or richness
  comm <- cbind(comm_species, genus_Gobius = 1, family_Sparidae = 1)
  for (nm in c("frequency", "richness")) {
    set.seed(9)
    expect_no_warning(mrsesPD(comm, taxo_test, tree_test, n_sim = n_sim, null_model = nm,
                              verbose = FALSE))
  }
})

test_that("a block that cannot be swapped is kept, with a warning", {
  comm <- cbind(comm_species, genus_Gobius = 1, family_Sparidae = 1)
  set.seed(9)
  expect_warning(res <- mrsesPD(comm, taxo_test, tree_test, n_sim = n_sim,
                                swap_iterations = n_swap, verbose = FALSE),
                 "partially assigned BEs cannot be randomised")
  expect_true(all(is.finite(res$sesPD)))
})

test_that("null values with no variance give NA and a warning", {
  expect_warning(res <- mrsesPD(comm_species[1, , drop = FALSE], taxo_test, tree_test,
                                n_sim = 5, verbose = FALSE), "no variance")
  expect_true(is.na(res$sesPD) && is.na(res$obs_rank) && is.na(res$obs_p))
})

test_that("invalid n_sim or swap_iterations give an error", {
  expect_error(mrsesPD(comm_species, taxo_test, tree_test, n_sim = c(5, 6), verbose = FALSE),
               "n_sim")
  expect_error(mrsesPD(comm_species, taxo_test, tree_test, n_sim = 2.7, verbose = FALSE),
               "n_sim")
  expect_error(mrsesPD(comm_species, taxo_test, tree_test, swap_iterations = 0,
                       verbose = FALSE), "swap_iterations")
})

test_that("an invalid null_model gives an error", {
  expect_error(mrsesPD(comm_species, taxo_test, tree_test, null_model = "swap",
                       verbose = FALSE), "should be one of")
})
