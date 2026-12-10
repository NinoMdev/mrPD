test_that("communities of species only are not completed", {
  res <- mrca_completion(comm_species, taxo_test, tree_test, verbose = FALSE)
  expect_equal(res$counts$n_added, rep(0, nrow(comm_species)))
  expect_equal(res$counts$n_species, unname(rowSums(comm_species)))
  expect_equal(res$matrix, comm_species[, colnames(res$matrix)])
})

test_that("a taxon whose MRCA clade is not covered is added", {
  res <- mrca_completion(one_comm("Sparus_aurata", "genus_Gobius"), taxo_test, tree_test,
                         verbose = FALSE)
  expect_equal(res$counts$n_added, 1)
  expect_equal(res$counts$n_not_added, 0)
  expect_setequal(colnames(res$matrix), c("Sparus_aurata", "genus_Gobius"))
  expect_identical(res$added$s1, "genus_Gobius")
})

test_that("a taxon whose MRCA clade is already covered is not added", {
  res <- mrca_completion(one_comm("Gobius_niger", "genus_Gobius", "family_Gobiidae"),
                         taxo_test, tree_test, verbose = FALSE)
  expect_equal(res$counts$n_added, 0)
  expect_equal(res$counts$n_not_added, 2)
  expect_identical(colnames(res$matrix), "Gobius_niger")
})

test_that("taxa are processed from the smallest MRCA clade to the largest", {
  # genus first: its representative species then covers the family
  res <- mrca_completion(one_comm("family_Gobiidae", "genus_Gobius"), taxo_test, tree_test,
                         verbose = FALSE)
  expect_identical(res$added$s1, "genus_Gobius")
  expect_equal(res$counts$n_not_added, 1)
})

test_that("a non monophyletic taxon covers the species of its whole MRCA clade", {
  tx <- taxo_test
  tx$genus[tx$species == "Gobius_niger"] <- "Pomatoschistus"   # Pomatoschistus made polyphyletic
  res <- mrca_completion(one_comm("Gobius_paganellus", "genus_Pomatoschistus"), tx, tree_test,
                         verbose = FALSE)
  expect_equal(res$counts$n_added, 0)
})

test_that("complexes of candidate species are completed", {
  res <- mrca_completion(one_comm("Sparus_aurata", "complex_Gobius_niger_Gobius_paganellus"),
                         taxo_test, tree_test, verbose = FALSE)
  expect_equal(res$counts$n_added, 1)
  expect_true("complex_01" %in% colnames(res$matrix))
  expect_equal(nrow(res$complexes), 1)
})

test_that("several BEs assigned to the same species or taxon count once", {
  res <- mrca_completion(one_comm("Aphia_minuta", "Aphia_minuta_BE2",
                                  "genus_Diplodus_BE1", "genus_Diplodus_BE2"),
                         taxo_test, tree_test, verbose = FALSE)
  expect_equal(res$counts$n_species, 1)
  expect_equal(res$counts$n_total, 2)
})

test_that("BEs that cannot be used are reported", {
  res <- mrca_completion(one_comm("Aphia_minuta", "Thunnus_thynnus", "genus_Thunnus",
                                  "order_Gobiiformes"),
                         taxo_test, tree_test, verbose = FALSE)
  expect_setequal(res$unused$be, c("Thunnus_thynnus", "genus_Thunnus", "order_Gobiiformes"))
  expect_equal(res$counts$n_total, 1)
})

test_that("counts are consistent", {
  res <- mrca_completion(comm_mixed, taxo_test, tree_test, verbose = FALSE)
  with(res$counts, {
    expect_equal(n_total, n_species + n_partial)
    expect_equal(n_partial, n_added + n_not_added)
    expect_equal(n_completed, n_species + n_added)
  })
  expect_equal(res$counts$n_completed, unname(rowSums(res$matrix)))
  expect_identical(res$counts$community, rownames(comm_mixed))
})

test_that("the completed matrix only keeps BEs present in a community", {
  comm <- rbind(comm_mixed, site7 = 0)
  comm["site7", "Aphia_minuta"] <- 1
  comm[, "family_Sparidae"] <- 0
  res <- suppressWarnings(mrca_completion(comm, taxo_test, tree_test, verbose = FALSE))
  expect_true(all(colSums(res$matrix) > 0))
  expect_false("family_Sparidae" %in% colnames(res$matrix))
  expect_true(all(res$matrix %in% c(0L, 1L)))
})

test_that("abundances are used as presence / absence", {
  ab  <- comm_mixed * 5
  expect_equal(mrca_completion(ab, taxo_test, tree_test, verbose = FALSE)$matrix,
               mrca_completion(comm_mixed, taxo_test, tree_test, verbose = FALSE)$matrix)
})

# ---- taxo_lvl ------------------------------------------------------------------

test_that("BEs assigned to order are used only if 'order' is in taxo_lvl", {
  comm <- one_comm("Sparus_aurata", "order_Gobiiformes")
  res  <- mrca_completion(comm, taxo_test, tree_test, verbose = FALSE)
  expect_identical(res$unused$be, "order_Gobiiformes")
  expect_equal(res$counts$n_added, 0)
  res  <- mrca_completion(comm, taxo_test, tree_test,
                          taxo_lvl = c("genus", "family", "order", "complex"),
                          verbose = FALSE)
  expect_equal(nrow(res$unused), 0)
  expect_equal(res$counts$n_added, 1)
  expect_identical(res$added$s1, "order_Gobiiformes")
  expect_true("order_Gobiiformes" %in% colnames(res$matrix))
})

test_that("taxo_lvl = 'genus' only uses the BEs assigned to genus", {
  res <- mrca_completion(one_comm("Sparus_aurata", "genus_Gobius", "family_Gobiidae",
                                  "complex_Aphia_minuta_Dentex_dentex"),
                         taxo_test, tree_test, taxo_lvl = "genus", verbose = FALSE)
  expect_setequal(res$unused$be, c("family_Gobiidae", "complex_Aphia_minuta_Dentex_dentex"))
  expect_true(all(grepl("not in taxo_lvl", res$unused$reason)))
  expect_identical(res$added$s1, "genus_Gobius")
  expect_equal(res$counts$n_total, 2)
})

test_that("complexes are used only if 'complex' is in taxo_lvl", {
  comm <- one_comm("Sparus_aurata", "complex_Gobius_niger_Gobius_paganellus")
  res  <- mrca_completion(comm, taxo_test, tree_test, taxo_lvl = c("genus", "family"),
                          verbose = FALSE)
  expect_identical(res$unused$be, "complex_Gobius_niger_Gobius_paganellus")
  expect_equal(res$counts$n_added, 0)
  expect_equal(res$counts$n_total, 1)
})

test_that("excluding a level gives the same result as removing its BEs", {
  keep <- !grepl("^(family|complex)_", colnames(comm_mixed))
  expect_equal(mrca_completion(comm_mixed, taxo_test, tree_test, taxo_lvl = "genus",
                               verbose = FALSE)$counts,
               mrca_completion(comm_mixed[, keep], taxo_test, tree_test,
                               verbose = FALSE)$counts)
})

# ---- names in $added and $unused ----------------------------------------------

test_that("$added gives the column names of the completed matrix", {
  tx <- taxo_test
  tx$family[tx$genus == "Aphia"] <- "Aphia"             # genus and family of the same name
  res <- mrca_completion(one_comm("Sparus_aurata", "family_Aphia"), tx, tree_test,
                         verbose = FALSE)
  expect_identical(res$added$s1, "family_Aphia")
  expect_true(all(unlist(res$added) %in% colnames(res$matrix)))
  res <- mrca_completion(one_comm("Gobius_niger", "genus_Gobius"), taxo_test, tree_test,
                         verbose = FALSE)
  expect_identical(res$added$s1, character(0))
})

test_that("unused complexes are reported under their original column names", {
  comm <- one_comm("Sparus_aurata", "complex_Gobius_niger_Gobius_paganellus",
                   "complex_Gobius_paganellus_Gobius_niger")   # merged into one complex
  res  <- mrca_completion(comm, taxo_test, tree_test, taxo_lvl = "genus", verbose = FALSE)
  expect_setequal(res$unused$be, c("complex_Gobius_niger_Gobius_paganellus",
                                   "complex_Gobius_paganellus_Gobius_niger"))
  expect_true(all(grepl("not in taxo_lvl", res$unused$reason)))
})

test_that("a prefix written with a capital letter gets a hint", {
  res <- mrca_completion(one_comm("Aphia_minuta", "Genus_Gobius"), taxo_test, tree_test,
                         verbose = FALSE)
  expect_identical(res$unused$be, "Genus_Gobius")
  expect_match(res$unused$reason, "did you mean 'genus_Gobius'")
})

test_that("a BE name starting with spec_ is not stripped", {
  res <- mrca_completion(one_comm("Aphia_minuta", "spec_Gobius_niger"), taxo_test, tree_test,
                         verbose = FALSE)
  expect_identical(res$unused$be, "spec_Gobius_niger")
  expect_equal(res$counts$n_species, 1)
})
