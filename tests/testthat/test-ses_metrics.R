# On communities of species only, the block of the partially assigned BEs is
# empty: the null model reduces to the independent swap of the community matrix,
# as in picante. With the same seed, the SES must be identical.

n_sim <- 19
n_swap <- 100

test_that("mrsesPD() equals picante::ses.pd() on species only", {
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
})

test_that("mrsesMPD() equals picante::ses.mpd() on species only", {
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

test_that("observed values are those of the raw metric functions", {
  set.seed(4)
  res <- mrsesPD(comm_mixed, taxo_test, tree_test, n_sim = n_sim,
                 swap_iterations = n_swap, verbose = FALSE)
  expect_equal(res$PD, mrPD(comm_mixed, taxo_test, tree_test, verbose = FALSE)$PD)
  set.seed(4)
  res <- mrsesMNTD(comm_mixed, taxo_test, tree_test, n_sim = n_sim,
                   swap_iterations = n_swap, verbose = FALSE)
  expect_equal(res$MNTD, mrMNTD(comm_mixed, taxo_test, tree_test, verbose = FALSE)$MNTD)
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
  a <- mrsesMPD(comm_mixed, taxo_test, tree_test, n_sim = n_sim,
                swap_iterations = n_swap, verbose = FALSE)
  set.seed(6)
  b <- mrsesMPD(comm_mixed, taxo_test, tree_test, n_sim = n_sim,
                swap_iterations = n_swap, verbose = FALSE)
  expect_identical(a, b)
})

test_that("the result has the expected structure", {
  set.seed(7)
  res <- mrsesPD(comm_mixed, taxo_test, tree_test, n_sim = n_sim,
                 swap_iterations = n_swap, verbose = FALSE, return_completed = TRUE)
  expect_named(res, c("metrics", "completed"))
  expect_identical(names(res$metrics),
                   c("community", "spec_tot", "n_spec", "n_added_spec", "n_not_added_spec",
                     "PD", "sesPD", "null_mean", "null_sd"))
})

test_that("invalid n_sim gives an error", {
  expect_error(mrsesPD(comm_mixed, taxo_test, tree_test, n_sim = 1, verbose = FALSE),
               "n_sim")
})

test_that("the null model only uses the BEs of the levels of taxo_lvl", {
  keep <- !grepl("^(family|complex)_", colnames(comm_mixed))
  set.seed(8)
  a <- mrsesPD(comm_mixed, taxo_test, tree_test, taxo_lvl = "genus", n_sim = n_sim,
               swap_iterations = n_swap, verbose = FALSE)
  set.seed(8)
  b <- mrsesPD(comm_mixed[, keep], taxo_test, tree_test, n_sim = n_sim,
               swap_iterations = n_swap, verbose = FALSE)
  expect_equal(a, b)
})
