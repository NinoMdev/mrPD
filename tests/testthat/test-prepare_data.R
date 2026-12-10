# ---- build_taxo() ---------------------------------------------------------------

test_that("a matrix without list of candidate species is left unchanged", {
  res <- build_taxo(comm_species, taxo_test, verbose = FALSE)
  expect_identical(res$commu_mat, comm_species)
  expect_equal(nrow(res$taxo), nrow(taxo_test))
  expect_equal(nrow(res$complexes), 0)
})

test_that("a list of candidate species becomes a complex of the taxonomy", {
  comm <- one_comm("Aphia_minuta", "complex_Gobius_niger_Sparus_aurata")
  res  <- build_taxo(comm, taxo_test, verbose = FALSE)
  expect_identical(colnames(res$commu_mat), c("Aphia_minuta", "complex_01"))
  rows <- res$taxo[res$taxo$genus %in% "complex_01", ]
  expect_setequal(rows$species, c("Gobius_niger", "Sparus_aurata"))
  expect_true(all(is.na(rows$family)) && all(is.na(rows$order)))
  expect_false(res$complexes$in_taxo)
})

test_that("the same list in another order gives one complex, columns merged", {
  comm <- one_comm("complex_Gobius_niger_Sparus_aurata",
                   "complex_Sparus_aurata_Gobius_niger")
  res  <- build_taxo(comm, taxo_test, verbose = FALSE)
  expect_identical(colnames(res$commu_mat), "complex_01")
  expect_equal(sum(res$taxo$genus %in% "complex_01"), 2)
  expect_identical(unique(res$complexes$complex), "complex_01")
})

test_that("a complex already in the taxonomy is reused, not added again", {
  tx <- rbind(taxo_test,
              data.frame(species = c("Sparus_aurata", "Gobius_niger"),
                         genus = "complex_05", family = NA, order = NA))
  comm <- one_comm("complex_Gobius_niger_Sparus_aurata")
  res  <- build_taxo(comm, tx, verbose = FALSE)
  expect_identical(colnames(res$commu_mat), "complex_05")
  expect_equal(nrow(res$taxo), nrow(tx))
  expect_true(res$complexes$in_taxo)
})

test_that("new complexes are numbered after the complexes of the taxonomy", {
  tx <- rbind(taxo_test,
              data.frame(species = c("Aphia_minuta", "Dentex_dentex"),
                         genus = "complex_03", family = NA, order = NA))
  comm <- one_comm("complex_Gobius_niger_Sparus_aurata")
  res  <- build_taxo(comm, tx, verbose = FALSE)
  expect_identical(colnames(res$commu_mat), "complex_04")
})

test_that("build_taxo() reports the added and reused complexes", {
  tx <- rbind(taxo_test,
              data.frame(species = c("Sparus_aurata", "Gobius_niger"),
                         genus = "complex_01", family = NA, order = NA))
  comm <- one_comm("complex_Gobius_niger_Sparus_aurata",
                   "complex_Aphia_minuta_Dentex_dentex")
  expect_message(build_taxo(comm, tx),
                 "2 complexes of candidate species in 'commu_mat': 1 added to the taxonomy, 1 already present",
                 fixed = TRUE)
})

test_that("a list of candidate species with an identifier gives an error", {
  comm <- one_comm("complex_01_Gobius_niger_Sparus_aurata")
  expect_error(build_taxo(comm, taxo_test), "must not carry a complex identifier")
})

test_that("a taxonomy without the required columns gives an error", {
  expect_error(build_taxo(comm_species, taxo_test[, -2]), "misses the columns")
})

# ---- Checks of the inputs (through mrca_completion()) ------------------------------

test_that("invalid community matrices give an error", {
  comm <- comm_species
  comm[1, 1] <- NA
  expect_error(mrca_completion(comm, taxo_test, tree_test), "contains NA")
  comm <- comm_species
  comm[1, 1] <- -1
  expect_error(mrca_completion(comm, taxo_test, tree_test), "negative values")
  comm <- comm_species
  rownames(comm) <- NULL
  expect_error(mrca_completion(comm, taxo_test, tree_test), "needs row names")
  comm <- as.data.frame(comm_species)
  comm$Gobius_niger <- "a"
  expect_error(mrca_completion(comm, taxo_test, tree_test), "must be numeric")
})

test_that("invalid trees give an error or a warning", {
  tr <- tree_test
  tr$tip.label[2] <- tr$tip.label[1]
  expect_error(mrca_completion(comm_species, taxo_test, tr), "Duplicated species")
  expect_error(mrca_completion(comm_species, taxo_test, ape::unroot(tree_test)),
               "must be rooted")
  tr <- tree_test
  tr$edge.length[1] <- tr$edge.length[1] + 0.5
  expect_warning(mrca_completion(comm_species, taxo_test, tr, verbose = FALSE),
                 "not ultrametric")
})

test_that("species with several families in the taxonomy give an error", {
  tx <- taxo_test
  tx$family[tx$species == "Gobius_niger"] <- "Sparidae"
  tx <- rbind(tx, taxo_test[taxo_test$species == "Gobius_niger", ])
  expect_error(mrca_completion(comm_species, tx, tree_test), "several families or orders")
})

test_that("names with spaces are harmonised", {
  tr <- tree_test
  tr$tip.label <- sub("_", " ", tr$tip.label)
  res <- mrca_completion(comm_species, taxo_test, tr, verbose = FALSE)
  expect_equal(res$counts$n_species, unname(rowSums(comm_species)))
})

test_that("invalid taxo_lvl gives an error", {
  for (bad in list("species", character(0), NA_character_, 1, c("genus", "class")))
    expect_error(mrca_completion(comm_species, taxo_test, tree_test, taxo_lvl = bad,
                                 verbose = FALSE), "taxo_lvl")
})
test_that("logical community matrices are accepted", {
  expect_equal(mrPD(comm_species > 0, taxo_test, tree_test, verbose = FALSE),
               mrPD(comm_species, taxo_test, tree_test, verbose = FALSE))
  comm <- one_comm("Aphia_minuta", "complex_Gobius_niger_Sparus_aurata",
                   "complex_Sparus_aurata_Gobius_niger") > 0
  expect_equal(mrca_completion(comm, taxo_test, tree_test, verbose = FALSE)$counts$n_total, 2)
})

test_that("a non numeric matrix with merged complexes gives a clear error", {
  comm <- one_comm("complex_Gobius_niger_Sparus_aurata", "complex_Sparus_aurata_Gobius_niger")
  storage.mode(comm) <- "character"
  expect_error(mrca_completion(comm, taxo_test, tree_test), "must be numeric or logical")
})

test_that("NA or negative branch lengths give an error", {
  tr <- tree_test
  tr$edge.length[3] <- NA
  expect_error(mrca_completion(comm_species, taxo_test, tr), "missing \\(NA\\) branch lengths")
  tr$edge.length[3] <- -1
  expect_error(mrca_completion(comm_species, taxo_test, tr), "negative branch lengths")
})

test_that("a complex identifier with a suffix gives an error", {
  tx <- rbind(taxo_test,
              data.frame(species = c("Gobius_niger", "Sparus_aurata"),
                         genus = "complex_01", family = NA, order = NA))
  for (be in c("complex_01_BE2", "complex_01_be2"))
    expect_error(build_taxo(one_comm("Aphia_minuta", be), tx), "take no suffix")
  # a list of candidate species with an identifier keeps its own error
  expect_error(build_taxo(one_comm("complex_01_Gobius_niger_Sparus_aurata"), tx),
               "must not carry a complex identifier")
  # an identifier alone is accepted
  expect_identical(colnames(build_taxo(one_comm("complex_01"), tx, verbose = FALSE)$commu_mat),
                   "complex_01")
})

test_that("candidate species absent from the tree give a warning", {
  comm <- one_comm("Aphia_minuta", "complex_Gobius_niger_Thunnus_thynnus")
  expect_warning(res <- mrca_completion(comm, taxo_test, tree_test, verbose = FALSE),
                 "Thunnus_thynnus \\(complex_01\\)")
  expect_equal(res$counts$n_partial, 1)          # the complex is kept, reduced to Gobius_niger
})

test_that("invalid include_root gives an error", {
  for (bad in list(NA, "yes", c(TRUE, FALSE), 1)) {
    expect_error(mrPD(comm_species, taxo_test, tree_test, include_root = bad,
                      verbose = FALSE), "include_root")
    expect_error(mrsesPD(comm_species, taxo_test, tree_test, include_root = bad,
                         n_sim = 5, verbose = FALSE), "include_root")
  }
})

# ---- Example data ----------------------------------------------------------------

test_that("the example data sets are consistent", {
  expect_equal(dim(example_comm), c(50L, 329L))
  expect_true(all(example_comm %in% c(0L, 1L)))
  expect_true(all(rowSums(example_comm) > 0) && all(colSums(example_comm) > 0))
  expect_s3_class(example_phylo, "phylo")
  expect_true(ape::is.ultrametric(example_phylo))
  expect_true(ape::is.rooted(example_phylo))
  expect_setequal(example_taxo$species, example_phylo$tip.label)
  expect_false(anyDuplicated(example_taxo$species) > 0)
  expect_true(all(c("species", "genus", "family", "order") %in% names(example_taxo)))
  # the completion runs without warning and uses every BE
  expect_no_warning(res <- mrca_completion(example_comm, example_taxo, example_phylo,
                                           verbose = FALSE))
  expect_equal(nrow(res$unused), 0)
  expect_equal(nrow(res$complexes), 7)
})