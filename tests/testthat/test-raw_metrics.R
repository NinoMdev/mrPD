# On communities of species only, the completion adds nothing: the metrics must
# be those of the reference functions applied to the community matrix.

test_that("mrPD() equals picante::pd() on species only", {
  res <- mrPD(comm_species, taxo_test, tree_test, verbose = FALSE)
  ref <- picante::pd(comm_species, tree_test, include.root = TRUE)$PD
  expect_equal(res$PD, ref)
  res <- mrPD(comm_species, taxo_test, tree_test, include_root = FALSE, verbose = FALSE)
  ref <- picante::pd(comm_species, tree_test, include.root = FALSE)$PD
  expect_equal(res$PD, ref)
})

test_that("mrMPD() and mrMNTD() equal picante::mpd() and mntd() on species only", {
  dis <- stats::cophenetic(tree_test)
  expect_equal(mrMPD(comm_species, taxo_test, tree_test, verbose = FALSE)$MPD,
               unname(picante::mpd(comm_species, dis)))
  expect_equal(mrMNTD(comm_species, taxo_test, tree_test, verbose = FALSE)$MNTD,
               unname(picante::mntd(comm_species, dis)))
})

test_that("mrPSV() equals picante::psv() on species only", {
  expect_equal(mrPSV(comm_species, taxo_test, tree_test, verbose = FALSE)$PSV,
               unname(picante::psv(comm_species, tree_test, compute.var = FALSE)$PSVs))
})

test_that("mrVPD() is the variance of the pairwise distances on species only", {
  dis <- stats::cophenetic(tree_test)
  ref <- apply(comm_species, 1, function(x) {
    d <- dis[names(x)[x > 0], names(x)[x > 0]]
    stats::var(d[lower.tri(d)])
  })
  expect_equal(mrVPD(comm_species, taxo_test, tree_test, verbose = FALSE)$VPD, unname(ref))
})

test_that("mrPE() equals phyloregion::phylo_endemism() on species only", {
  skip_if_not_installed("phyloregion")
  skip_if_not_installed("Matrix")
  ref <- phyloregion::phylo_endemism(Matrix::Matrix(comm_species, sparse = TRUE), tree_test)
  expect_equal(mrPE(comm_species, taxo_test, tree_test, verbose = FALSE)$PE,
               unname(ref[rownames(comm_species)]))
})

test_that("mrHill() equals entropart::PhyloDiversity() on species only", {
  skip_if_not_installed("entropart")
  pp  <- entropart::Preprocess.Tree(tree_test)
  ref <- t(apply(comm_species, 1, function(x) {
    sp <- names(x)[x > 0]
    ps <- stats::setNames(rep(1 / length(sp), length(sp)), sp)
    vapply(c(1, 2), function(q)
      entropart::PhyloDiversity(ps, q = q, Tree = pp, CheckArguments = FALSE)$Total,
      numeric(1))
  }))
  res <- mrHill(comm_species, taxo_test, tree_test, q = c(1, 2), n_cores = 1, verbose = FALSE)
  expect_equal(res$Hill_q1, unname(ref[, 1]))
  expect_equal(res$Hill_q2, unname(ref[, 2]))
})

test_that("mrHill() restores the option mc.cores", {
  skip_if_not_installed("entropart")
  old <- getOption("mc.cores")
  mrHill(comm_species, taxo_test, tree_test, n_cores = 1, verbose = FALSE)
  expect_identical(getOption("mc.cores"), old)
})

test_that("metrics are computed on the completed communities", {
  # genus_Gobius is completed with Gobius_niger, its first species in taxo_test
  comm <- one_comm("Sparus_aurata", "Aphia_minuta", "genus_Gobius")
  ref  <- one_comm("Sparus_aurata", "Aphia_minuta", "Gobius_niger")
  expect_equal(mrPD(comm, taxo_test, tree_test, verbose = FALSE)$PD,
               picante::pd(ref, tree_test)$PD)
  dis <- stats::cophenetic(tree_test)
  expect_equal(mrMPD(comm, taxo_test, tree_test, verbose = FALSE)$MPD,
               unname(picante::mpd(ref[, colnames(ref), drop = FALSE], dis)))
})

test_that("the result has the expected structure", {
  res <- mrMPD(comm_mixed, taxo_test, tree_test, verbose = FALSE)
  expect_s3_class(res, "data.frame")
  expect_identical(names(res), c("community", "spec_tot", "n_spec", "n_added_spec",
                                 "n_not_added_spec", "MPD"))
  expect_equal(nrow(res), nrow(comm_mixed))
  res <- mrPD(comm_mixed, taxo_test, tree_test, verbose = FALSE, return_completed = TRUE)
  expect_named(res, c("metrics", "completed"))
  expect_equal(res$completed,
               mrca_completion(comm_mixed, taxo_test, tree_test, verbose = FALSE)$matrix)
})

test_that("metrics needing several species give NA for small communities", {
  comm <- one_comm("Aphia_minuta", "Sparus_aurata")
  expect_true(is.na(mrVPD(comm, taxo_test, tree_test, verbose = FALSE)$VPD))
  comm <- one_comm("Aphia_minuta")
  expect_true(is.na(mrMPD(comm, taxo_test, tree_test, verbose = FALSE)$MPD))
  expect_true(is.na(mrMNTD(comm, taxo_test, tree_test, verbose = FALSE)$MNTD))
  expect_true(is.na(mrPSV(comm, taxo_test, tree_test, verbose = FALSE)$PSV))
  expect_equal(mrPD(comm, taxo_test, tree_test, verbose = FALSE)$PD, 8)
})

test_that("metrics use the BEs of the levels of taxo_lvl", {
  # order_Gobiiformes is completed with Gobius_niger, its first species in taxo_test
  comm <- one_comm("Sparus_aurata", "Dentex_dentex", "order_Gobiiformes")
  expect_equal(mrPD(comm, taxo_test, tree_test, verbose = FALSE)$PD,
               picante::pd(one_comm("Sparus_aurata", "Dentex_dentex"), tree_test)$PD)
  expect_equal(mrPD(comm, taxo_test, tree_test,
                    taxo_lvl = c("genus", "family", "order", "complex"), verbose = FALSE)$PD,
               picante::pd(one_comm("Sparus_aurata", "Dentex_dentex", "Gobius_niger"),
                           tree_test)$PD)
  keep <- !grepl("^(family|complex)_", colnames(comm_mixed))
  expect_equal(mrMPD(comm_mixed, taxo_test, tree_test, taxo_lvl = "genus", verbose = FALSE),
               mrMPD(comm_mixed[, keep], taxo_test, tree_test, verbose = FALSE))
})
