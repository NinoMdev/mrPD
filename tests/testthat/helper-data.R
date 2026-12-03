# Small data sets shared by the tests (sourced automatically by testthat).

# Ultrametric tree of 10 species (height 8), 2 families, 7 genera
tree_test <- ape::read.tree(text = paste0(
  "((((Gobius_niger:1,Gobius_paganellus:1):1,",
  "(Pomatoschistus_minutus:1,Pomatoschistus_marmoratus:1):1):2,Aphia_minuta:4):4,",
  "(((Sparus_aurata:1,Pagrus_pagrus:1):1,",
  "(Diplodus_sargus:1,Diplodus_vulgaris:1):1):2,Dentex_dentex:4):4);"))

taxo_test <- data.frame(
  species = c("Gobius_niger", "Gobius_paganellus", "Pomatoschistus_minutus",
              "Pomatoschistus_marmoratus", "Aphia_minuta", "Sparus_aurata",
              "Pagrus_pagrus", "Diplodus_sargus", "Diplodus_vulgaris", "Dentex_dentex"),
  genus   = c("Gobius", "Gobius", "Pomatoschistus", "Pomatoschistus", "Aphia",
              "Sparus", "Pagrus", "Diplodus", "Diplodus", "Dentex"),
  family  = c(rep("Gobiidae", 5), rep("Sparidae", 5)),
  order   = c(rep("Gobiiformes", 5), rep("Spariformes", 5)))

# Community matrix with BEs assigned to species only (6 communities, >= 3
# species each), columns in the order of the tips of the tree
comm_species <- matrix(c(
  1, 1, 0, 1, 0, 1, 0, 0, 1, 0,
  0, 1, 1, 0, 1, 0, 1, 1, 0, 1,
  1, 0, 1, 1, 1, 0, 0, 1, 1, 0,
  0, 0, 1, 0, 1, 1, 1, 0, 1, 1,
  1, 1, 1, 0, 0, 0, 1, 1, 0, 0,
  0, 1, 0, 1, 1, 1, 0, 1, 1, 1), nrow = 6, byrow = TRUE,
  dimnames = list(paste0("site", 1:6), tree_test$tip.label))

# Community matrix with BEs assigned to species, genus, family and to a list
# of candidate species
comm_mixed <- matrix(c(
  1, 0, 1, 0, 1, 0,
  0, 1, 1, 1, 0, 1,
  1, 1, 0, 0, 1, 1,
  0, 0, 1, 1, 1, 0,
  1, 1, 0, 1, 0, 1,
  0, 1, 1, 0, 1, 1), nrow = 6, byrow = TRUE,
  dimnames = list(paste0("site", 1:6),
                  c("Aphia_minuta", "Sparus_aurata", "genus_Gobius",
                    "genus_Diplodus", "family_Sparidae",
                    "complex_Pomatoschistus_minutus_Dentex_dentex")))

# One community as a named presence matrix
one_comm <- function(...) {
  be <- c(...)
  matrix(1L, 1, length(be), dimnames = list("s1", be))
}
