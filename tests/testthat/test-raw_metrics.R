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
  dis  <- stats::cophenetic(tree_test)
  expect_equal(mrPD(comm, taxo_test, tree_test, verbose = FALSE)$PD,
               picante::pd(ref, tree_test)$PD)
  expect_equal(mrMPD(comm, taxo_test, tree_test, verbose = FALSE)$MPD,
               unname(picante::mpd(ref, dis)))
  expect_equal(mrMNTD(comm, taxo_test, tree_test, verbose = FALSE)$MNTD,
               unname(picante::mntd(ref, dis)))
  # psv() needs at least two communities: the reference community is duplicated
  expect_equal(mrPSV(comm, taxo_test, tree_test, verbose = FALSE)$PSV,
               picante::psv(ref[c(1, 1), , drop = FALSE], tree_test,
                            compute.var = FALSE)$PSVs[1])
  d <- dis[colnames(ref), colnames(ref)]
  expect_equal(mrVPD(comm, taxo_test, tree_test, verbose = FALSE)$VPD,
               stats::var(d[lower.tri(d)]))
})

test_that("mrPE() and mrHill() are computed on the completed communities", {
  # PE depends on all the communities: two communities are used.
  # s1: genus_Gobius is completed with Gobius_niger, its first species in taxo_test;
  # s2: genus_Gobius is not added, its MRCA clade holding Gobius_paganellus
  be   <- c("Sparus_aurata", "Aphia_minuta", "genus_Gobius", "Dentex_dentex",
            "Gobius_paganellus")
  comm <- matrix(c(1, 1, 1, 0, 0,
                   1, 0, 1, 1, 1), nrow = 2, byrow = TRUE,
                 dimnames = list(c("s1", "s2"), be))
  ref  <- comm
  colnames(ref)[colnames(ref) == "genus_Gobius"] <- "Gobius_niger"
  ref["s2", "Gobius_niger"] <- 0
  skip_if_not_installed("phyloregion")
  skip_if_not_installed("Matrix")
  expect_equal(mrPE(comm, taxo_test, tree_test, verbose = FALSE)$PE,
               unname(phyloregion::phylo_endemism(Matrix::Matrix(ref, sparse = TRUE),
                                                  tree_test)[rownames(ref)]))
  skip_if_not_installed("entropart")
  pp  <- entropart::Preprocess.Tree(tree_test)
  res <- mrHill(comm, taxo_test, tree_test, q = c(1, 2), n_cores = 1, verbose = FALSE)
  for (k in seq_len(nrow(ref))) {
    sp <- colnames(ref)[ref[k, ] > 0]
    ps <- stats::setNames(rep(1 / length(sp), length(sp)), sp)
    for (q in c(1, 2))
      expect_equal(res[[paste0("Hill_q", q)]][k],
                   unname(entropart::PhyloDiversity(ps, q = q, Tree = pp,
                                                    CheckArguments = FALSE)$Total))
  }
})

# Columns of the counts, shared by all the metric functions
count_cols <- c("community", "n_total", "n_species", "n_partial", "n_added",
                "n_not_added", "n_completed")
# Checks the structure of the result of a metric function, with and without
# return_completed
check_structure <- function(fun, metric_cols, ...) {
  res <- fun(comm_mixed, taxo_test, tree_test, verbose = FALSE, ...)
  expect_s3_class(res, "data.frame")
  expect_identical(names(res), c(count_cols, metric_cols))
  expect_equal(nrow(res), nrow(comm_mixed))
  expect_identical(res$community, rownames(comm_mixed))
  res <- fun(comm_mixed, taxo_test, tree_test, verbose = FALSE, return_completed = TRUE, ...)
  expect_named(res, c("metrics", "completed"))
  expect_equal(res$completed,
               mrca_completion(comm_mixed, taxo_test, tree_test, verbose = FALSE)$matrix)
}

test_that("the result has the expected structure", {
  check_structure(mrPD, "PD")
  check_structure(mrMPD, "MPD")
  check_structure(mrMNTD, "MNTD")
  check_structure(mrPSV, "PSV")
  check_structure(mrVPD, "VPD")
})

test_that("the results of mrPE() and mrHill() have the expected structure", {
  skip_if_not_installed("phyloregion")
  skip_if_not_installed("Matrix")
  check_structure(mrPE, "PE")
  skip_if_not_installed("entropart")
  check_structure(mrHill, c("Hill_q1", "Hill_q2"), q = c(1, 2), n_cores = 1)
  check_structure(mrHill, "Hill_q0", q = 0, n_cores = 1)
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
})

# Excluding a level must give the same result as removing its BEs from the matrix
# (on comm_mixed, every metric differs between the two matrices, so a metric
# function that would not pass taxo_lvl on fails this check)
check_taxo_lvl <- function(fun, ...) {
  keep <- !grepl("^(family|complex)_", colnames(comm_mixed))
  expect_equal(fun(comm_mixed, taxo_test, tree_test, taxo_lvl = "genus", verbose = FALSE, ...),
               fun(comm_mixed[, keep], taxo_test, tree_test, verbose = FALSE, ...))
}

test_that("every metric function passes taxo_lvl on", {
  check_taxo_lvl(mrPD)
  check_taxo_lvl(mrMPD)
  check_taxo_lvl(mrMNTD)
  check_taxo_lvl(mrPSV)
  check_taxo_lvl(mrVPD)
})

test_that("mrPE() and mrHill() pass taxo_lvl on", {
  skip_if_not_installed("phyloregion")
  skip_if_not_installed("Matrix")
  check_taxo_lvl(mrPE)
  skip_if_not_installed("entropart")
  check_taxo_lvl(mrHill, n_cores = 1)
})

test_that("mrHill() stops on a tree that is not ultrametric", {
  skip_if_not_installed("entropart")
  tr <- tree_test
  tr$edge.length[1] <- tr$edge.length[1] + 0.5
  expect_error(suppressWarnings(mrHill(comm_species, taxo_test, tr, n_cores = 1,
                                       verbose = FALSE)),
               "not ultrametric within ultrametric_tol")
})

test_that("invalid q gives an error", {
  skip_if_not_installed("entropart")
  for (bad in list(numeric(0), "1", c(1, NA), c(1, Inf), c(1, 1)))
    expect_error(mrHill(comm_species, taxo_test, tree_test, q = bad, n_cores = 1,
                        verbose = FALSE), "'q' must be")
})
