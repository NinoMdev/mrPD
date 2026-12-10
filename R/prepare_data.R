# Data preparation: name harmonisation, input checks, complexes given as lists of
# candidate species (build_taxo), tree and taxa indexing, parsing of the names of
# the biological entities (BEs).

# Taxonomic levels used to index the taxa, from the lowest to the highest
mrpd_levels <- c("genus", "family", "order")

# Possible values of the argument taxo_lvl: 
# prefixes of the partially assigned BEs in the completed community matrix
taxo_lvl_values <- c("genus", "family", "order", "complex")

#' Check the argument taxo_lvl
#'
#' @param taxo_lvl Character vector, subset of \code{taxo_lvl_values}.
#' @return The unique values of \code{taxo_lvl}.
#' @noRd
check_taxo_lvl <- function(taxo_lvl) {
  if (!is.character(taxo_lvl) || !length(taxo_lvl) || anyNA(taxo_lvl) ||
      !all(taxo_lvl %in% taxo_lvl_values))
    stop("'taxo_lvl' must be a non-empty subset of c(\"genus\", \"family\", ",
         "\"order\", \"complex\").", call. = FALSE)
  unique(taxo_lvl)
}

#' Harmonise species and taxon names
#'
#' Trims leading and trailing spaces and replaces inner spaces by underscores.
#' @param x Character vector.
#' @return Character vector of the same length.
#' @noRd
normalize_name <- function(x) gsub("\\s+", "_", trimws(as.character(x)))

#' Check the community matrix
#'
#' @param commu_mat Matrix or data frame, communities (rows) x BEs (columns).
#' @return Logical matrix (presence / absence), communities x BEs.
#' @noRd
check_commu <- function(commu_mat) {
  if (!is.matrix(commu_mat) && !is.data.frame(commu_mat))
    stop("'commu_mat' must be a matrix or a data frame (communities x BEs).", call. = FALSE)
  m <- as.matrix(commu_mat)
  if (is.logical(m)) storage.mode(m) <- "integer"             # TRUE / FALSE -> 1 / 0
  if (!is.numeric(m)) stop("'commu_mat' must be numeric or logical.", call. = FALSE)
  if (anyNA(m)) stop("'commu_mat' contains NA.", call. = FALSE)
  if (any(m < 0)) stop("'commu_mat' contains negative values.", call. = FALSE)
  if (is.null(colnames(m)))
    stop("'commu_mat' needs column names (BEs).", call. = FALSE)
  if (is.null(rownames(m)))
    stop("'commu_mat' needs row names (communities). If the community names are in a ",
         "column of a data frame or tibble, move them to the row names first, e.g. ",
         "tibble::column_to_rownames(commu_mat, \"community\").", call. = FALSE)
  if (anyDuplicated(colnames(m))) stop("Duplicated BE names in 'commu_mat'.", call. = FALSE)
  if (anyDuplicated(rownames(m))) stop("Duplicated community names in 'commu_mat'.", call. = FALSE)
  empty <- rownames(m)[rowSums(m > 0) == 0]
  if (length(empty))
    warning(length(empty), " empty communities: ",
            paste(utils::head(empty, 5), collapse = ", "), call. = FALSE)
  m > 0 # return a matrix of bool
}

#' Check the phylogenetic tree
#'
#' @param tree Object of class \code{phylo}.
#' @param ultrametric_tol Tolerance of the ultrametric check (\code{ape::is.ultrametric}).
#' @return The tree, with harmonised tip labels.
#' @noRd
check_tree <- function(tree, ultrametric_tol = .Machine$double.eps^0.5) {
  if (!inherits(tree, "phylo")) stop("'tree' must be an object of class 'phylo'.", call. = FALSE)
  if (is.null(tree$edge.length)) stop("'tree' needs branch lengths.", call. = FALSE)
  if (anyNA(tree$edge.length)) stop("'tree' has missing (NA) branch lengths.", call. = FALSE)
  if (any(tree$edge.length < 0)) stop("'tree' has negative branch lengths.", call. = FALSE)
  if (!ape::is.rooted(tree)) stop("'tree' must be rooted.", call. = FALSE)
  tree$tip.label <- normalize_name(tree$tip.label)
  if (anyDuplicated(tree$tip.label))
    stop("Duplicated species in 'tree': ",
         paste(utils::head(unique(tree$tip.label[duplicated(tree$tip.label)]), 5),
               collapse = ", "), call. = FALSE)
  if (!ape::is.ultrametric(tree, tol = ultrametric_tol))
    warning("'tree' is not ultrametric: the PD of an added taxon depends on its ",
            "representative species.", call. = FALSE)
  tree
}

#' Check that a taxonomy has the required columns
#'
#' @param taxo_df Data frame.
#' @return \code{NULL}, invisibly; stops if a column is missing.
#' @noRd
check_taxo_columns <- function(taxo_df) {
  if (!is.data.frame(taxo_df)) stop("'taxo_df' must be a data frame.", call. = FALSE)
  miss <- setdiff(c("species", "genus", "family", "order"), names(taxo_df))
  if (length(miss))
    stop("'taxo_df' misses the columns: ", paste(miss, collapse = ", "), ".", call. = FALSE)
  invisible(NULL)
}

#' Check the taxonomy against the tree
#'
#' Harmonises the names, removes empty and duplicated rows, checks that every
#' species has a single family and order (rows of complexes, with no family and
#' order, are not concerned) and keeps the species of the tree.
#' @param taxo_df Data frame with columns species, genus, family, order.
#' @param tree Checked tree (see \code{check_tree}).
#' @param verbose Logical, print messages.
#' @return Data frame with columns species, genus, family, order.
#' @noRd
check_taxo <- function(taxo_df, tree, verbose = TRUE) {
  check_taxo_columns(taxo_df)
  cols <- c("species", "genus", "family", "order")
  tax <- as.data.frame(taxo_df)[, cols]
  tax[] <- lapply(tax, normalize_name)
  tax <- unique(tax[!is.na(tax$species) & tax$species != "", ])
  fo <- !is.na(tax$family) | !is.na(tax$order)
  incoh <- tapply(paste(tax$family, tax$order)[fo], tax$species[fo],
                  function(x) length(unique(x)) > 1)
  if (any(incoh))
    stop("Species with several families or orders in 'taxo_df': ",
         paste(utils::head(names(incoh)[incoh], 5), collapse = ", "), call. = FALSE)
  out <- setdiff(tax$species, tree$tip.label)
  if (length(out) && verbose)
    message("Species of 'taxo_df' not in the tree (ignored): ",
            paste(utils::head(out, 5), collapse = ", "),
            if (length(out) > 5) paste0(", ... (", length(out), " in total)") else "", ".")
  cx <- !is.na(tax$genus) & grepl("^complex_", tax$genus) & !tax$species %in% tree$tip.label
  if (any(cx))
    warning("Candidate species not in the tree, removed from their complex: ",
            paste(utils::head(paste0(tax$species[cx], " (", tax$genus[cx], ")"), 5),
                  collapse = ", "), call. = FALSE)
  tax <- tax[tax$species %in% tree$tip.label, ]
  if (!nrow(tax)) stop("No species of 'taxo_df' is in the tree.", call. = FALSE)
  tax
}

#' Add Complexes of Candidate Species to a Taxonomy
#'
#' Some \link[=mrPD_glossary]{biological entities (BEs)} cannot be assigned to a single species or to a taxonomic rank, but to a
#' list of candidate species. Such BEs have to be named
#' \code{complex_Genus_species1_Genus_species2_...} in the community matrix.
#' For each distinct list of species, \code{build_taxo()}:
#' \itemize{
#'   \item if a complex with exactly the same species is already defined in \code{taxo_df},
#'    keeps its identifier and adds nothing to the taxonomy;
#'   \item otherwise gives the list a new identifier \code{complex_XX}, numbered
#'     after the complexes already present in \code{taxo_df}, and adds one row
#'     per candidate species to the taxonomy (\code{species} = the candidate
#'     species, \code{genus} = \code{complex_XX}, \code{family} and
#'     \code{order} = \code{NA}).
#' }
#' The BE is then renamed \code{complex_XX} in the community matrix. BEs sharing
#' the same list of species get the same identifier and their columns are
#' merged.
#'
#' A new species starts at each word beginning with a capital letter:
#' \code{complex_Gobius_niger_Gobius_paganellus} gives \code{Gobius_niger} and
#' \code{Gobius_paganellus}. BEs named \code{complex_XX} (identifier alone)
#' refer to a complex already defined in \code{taxo_df} and are left unchanged.
#' Lists of species must not carry an identifier: names such as
#' \code{complex_04_Gobius_niger_Gobius_paganellus} give an error.
#' Complex identifiers take no suffix: \code{complex_01_BE2} gives an error too.
#'
#' @param commu_mat Matrix or data frame of communities (rows) x BEs (columns),
#'   with BE names as column names. See \link[=mrPD_input_format]{the input format page} for details.
#' @param taxo_df Data frame with columns \code{species}, \code{genus},
#'   \code{family} and \code{order}. See \link[=mrPD_input_format]{the input format page} for details.
#' @param verbose Logical. If \code{TRUE}, messages give the number of
#'   complexes added to the taxonomy and of complexes already present in it.
#' @return A list with elements:
#'   \describe{
#'     \item{commu_mat}{the community matrix, with the BEs of species lists
#'       renamed \code{complex_XX} (and merged if they share the same list);}
#'     \item{taxo}{the taxonomy dataframe (columns species, genus, family, order) with the
#'       rows of the new complexes;}
#'     \item{complexes}{a data frame giving, for each BE of a species list, its
#'       complex identifier, its candidate species and whether the complex was
#'       already present in \code{taxo_df}.}
#'   }
#' @examples
#' taxo <- data.frame(
#'   species = c("Gobius_niger", "Gobius_paganellus", "Sparus_aurata",
#'               "Diplodus_sargus", "Diplodus_vulgaris",
#'               "Diplodus_sargus", "Diplodus_vulgaris"),
#'   genus   = c("Gobius", "Gobius", "Sparus", "Diplodus", "Diplodus",
#'               "complex_01", "complex_01"),
#'   family  = c("Gobiidae", "Gobiidae", rep("Sparidae", 3), NA, NA),
#'   order   = c("Gobiiformes", "Gobiiformes", rep("Spariformes", 3), NA, NA))
#' comm <- matrix(c(1, 0, 1,
#'                  1, 1, 0), nrow = 2, byrow = TRUE,
#'                dimnames = list(c("site1", "site2"),
#'                                c("Sparus_aurata",
#'                                  "complex_Gobius_niger_Gobius_paganellus",
#'                                  "complex_Diplodus_vulgaris_Diplodus_sargus")))
#' res <- build_taxo(comm, taxo)
#' res$complexes
#' res$commu_mat
#' res$taxo
#' @export
build_taxo <- function(commu_mat, taxo_df, verbose = TRUE) {
  if (!is.matrix(commu_mat) && !is.data.frame(commu_mat))
    stop("'commu_mat' must be a matrix or a data frame (communities x BEs).", call. = FALSE)
  if (is.null(colnames(commu_mat)))
    stop("'commu_mat' needs column names (BEs).", call. = FALSE)
  check_taxo_columns(taxo_df)
  cols <- c("species", "genus", "family", "order")
  tax  <- as.data.frame(taxo_df)[, cols]
  be   <- colnames(commu_mat)

  # an identifier followed by species names (complex_01_Gobius_niger_...)
  numbered <- grepl("^complex_[0-9]+_[A-Z][a-z]*_[a-z]", be)
  if (any(numbered))
    stop("Lists of candidate species must not carry a complex identifier (e.g. ",
         "'complex_Genus_species1_Genus_species2', not 'complex_01_Genus_species1_...'): ",
         paste(utils::head(be[numbered], 3), collapse = ", "), call. = FALSE)
  # an identifier followed by anything else, e.g. a suffix (complex_01_BE2)
  suffixed <- grepl("^complex_[0-9]+_", be) & !numbered
  if (any(suffixed))
    stop("Complex identifiers take no suffix (e.g. 'complex_01', not 'complex_01_BE2'): ",
         paste(utils::head(be[suffixed], 3), collapse = ", "), call. = FALSE)
  long <- grepl("^complex_[A-Z]", be)                     # complex_XX alone is left
  if (!any(long))
    return(list(commu_mat = commu_mat, taxo = tax,
                complexes = data.frame(be = character(0), complex = character(0),
                                       species = character(0), in_taxo = logical(0))))

  split_species <- function(x) {
    tok   <- strsplit(sub("^complex_", "", x), "_", fixed = TRUE)[[1]] #remove suffix "complex_"; and split using "_" as separator
    start <- cumsum(grepl("^[A-Z]", tok))                   # new species at each capitalised word
    normalize_name(unname(vapply(split(tok, start), paste, character(1), collapse = "_"))) # collapse Genus and species name into Genus_species to get the species of the complex. 
  }
  make_key <- function(sp) paste(sort(unique(sp)), collapse = "|") # sort spec name and collapse spec
  sp_lists <- lapply(be[long], split_species) # get the species of each complex
  key      <- vapply(sp_lists, make_key, character(1)) #get the keys of complexes to detect all the unique complex. 
  ukey     <- unique(key)

  # complexes already in taxo_df: identifier and composition
  tax_genus <- normalize_name(tax$genus)
  is_cx     <- !is.na(tax_genus) & grepl("^complex_", tax_genus)
  old_key   <- vapply(split(normalize_name(tax$species[is_cx]), tax_genus[is_cx]),
                      make_key, character(1)) # get the key of complexes already in taxonomy

  pos     <- match(ukey, old_key)         # NA: new complex from community matrix
  in_taxo <- !is.na(pos)                  # complex of comm matrix that are already in df taxo
  ids     <- rep(NA_character_, length(ukey))
  ids[in_taxo] <- names(old_key)[pos[in_taxo]] # replace the name of complex in matrix community when already in taxo

  # new complexes: numbered after the complexes already in taxo_df
  used  <- suppressWarnings(as.integer(sub("^complex_", "", names(old_key))))
  used  <- used[!is.na(used)] # get number of used complexes in taxo
  first <- if (length(used)) max(used) + 1L else 1L # first index of new complex in commu mat = max in taxo + 1
  ids[!in_taxo] <- sprintf("complex_%02d", first - 1L + seq_len(sum(!in_taxo))) #indexing new complex in comm mat
  cid <- ids[match(key, ukey)] # get the name of every  complex id

  # add rows for every complex added to the taxo
  if (any(!in_taxo)) {
    new_rows <- do.call(rbind, lapply(which(!in_taxo), function(i) {
      sp <- strsplit(ukey[i], "|", fixed = TRUE)[[1]]
      data.frame(species = sp, genus = ids[i], family = NA_character_, order = NA_character_)
    }))
    tax <- rbind(tax, new_rows)
  }

  colnames(commu_mat)[long] <- cid # replace name in commu_mat
  if (anyDuplicated(colnames(commu_mat))) {                 # several BEs with the same complex
    m <- as.matrix(commu_mat)
    if (is.logical(m)) storage.mode(m) <- "integer"
    if (!is.numeric(m)) stop("'commu_mat' must be numeric or logical.", call. = FALSE)
    commu_mat <- t(rowsum(t(m), colnames(m), reorder = FALSE)) # fuse (sum) duplicated colums
  }
  if (verbose) {
    n_new <- sum(!in_taxo)
    n_old <- sum(in_taxo)
    plural <- function(n) if (n == 1) "complex" else "complexes"
    message(length(ukey), " ", plural(length(ukey)), " of candidate species in ",
            "'commu_mat': ", n_new, " added to the taxonomy, ", n_old,
            " already present (see $complexes).")
  }
  list(commu_mat = commu_mat, taxo = tax,
       complexes = data.frame(be = be[long], complex = cid,
                              species = vapply(sp_lists, paste, character(1), collapse = ", "),
                              in_taxo = in_taxo[match(key, ukey)]))
}

#' Index the tips and nodes of a tree
#'
#' Depth-first position of each tip and tip interval [lo, hi] of every node: a tip
#' s lies in the clade of node v if and only if lo[v] <= pos[s] <= hi[v].
#' @param tree Object of class \code{phylo}. 
#' @return List with pos (tips), lo and hi (tips then nodes), and for every edge
#'   the tip interval of its child node and its length (edge_lo, edge_hi,
#'   edge_len, used by \code{fast_pd}).
#' @noRd
index_tree <- function(tree) {
  tree <- ape::reorder.phylo(tree, "cladewise") # order tree
  ntip <- length(tree$tip.label)
  edge <- tree$edge
  tip_order <- edge[edge[, 2] <= ntip, 2] #keep only edge where children = tip 
  pos <- integer(ntip)
  pos[tip_order] <- seq_along(tip_order) # get the position of tips in DFS: pos[1]=4 means tips 1 of the tree is 4th in dfs
  lo <- c(as.numeric(pos), rep(Inf,  tree$Nnode))
  hi <- c(as.numeric(pos), rep(-Inf, tree$Nnode))
  for (e in rev(seq_len(nrow(edge)))) {          # reverse DFS order: children before parents
    p <- edge[e, 1] # parent
    ch <- edge[e, 2] #child
    if (lo[ch] < lo[p]) lo[p] <- lo[ch] # if min ch is lower in dfs than min parent: new min of parent node
    if (hi[ch] > hi[p]) hi[p] <- hi[ch] # same, for max.
  }
  list(pos = pos, lo = lo, hi = hi, # for each node or tip, return pos in dfs, min and max of mrca (lo, hi); 
       edge_lo = lo[edge[, 2]], edge_hi = hi[edge[, 2]], edge_len = tree$edge.length) # min, max and length of the childs for each branchs
}

#' Index the taxa of a taxonomy on a tree
#'
#' Global taxon ids: genus ids, then family ids, then order ids. For each taxon:
#' tip interval of its MRCA clade, clade size, level and representative species
#' (first species of the taxon in the taxonomy).
#' @param tax Checked taxonomy (see \code{check_taxo}).
#' @param tip_names Tip labels of the tree.
#' @param ti Output of \code{index_tree}.
#' @return List describing the taxa.
#' @noRd
index_taxa <- function(tax, tip_names, ti) {
  node_size <- ti$hi - ti$lo
  per_level <- lapply(stats::setNames(mrpd_levels, mrpd_levels), function(rk) { # for each taxo_lvl, get mrca clade
    tx    <- tax[[rk]]
    ok    <- !is.na(tx) & tx != ""
    sp_by <- split(tax$species[ok], tx[ok])
    taxa  <- names(sp_by)
    lo <- hi <- numeric(length(taxa))
    rep_tip <- integer(length(taxa))
    for (i in seq_along(taxa)) {
      tips <- match(sp_by[[i]], tip_names) # index of each sp in tip_names
      p    <- ti$pos[tips] # dfs position of each spec
      cand <- which(ti$lo <= min(p) & ti$hi >= max(p))      # all the nodes containing all the species
      j    <- cand[which.min(node_size[cand])]              # smallest one = MRCA
      lo[i] <- ti$lo[j]
      hi[i] <- ti$hi[j]
      rep_tip[i] <- tips[1]                                 # representative species
    }
    list(taxa = taxa, lo = lo, hi = hi, rep_tip = rep_tip)
  })
  # concatenate result for each taxo_lvl
  n_each  <- vapply(per_level, function(x) length(x$taxa), integer(1))
  collect <- function(f) unlist(lapply(per_level, `[[`, f), use.names = FALSE)
  lo <- collect("lo")
  hi <- collect("hi")
  rep_tip <- collect("rep_tip")
  list(names   = lapply(per_level, `[[`, "taxa"),
       label   = collect("taxa"),
       offset  = stats::setNames(as.integer(c(0L, cumsum(n_each))[1:3]), mrpd_levels),
       level   = rep(1:3, times = n_each),
       lo = lo, hi = hi,
       size    = hi - lo + 1,                               # number of tips of the MRCA clade
       rep_tip = rep_tip, #representative species position in tree for each taxon
       rep_pos = ti$pos[rep_tip]) #representative species position in DFS for each taxon
}

#' Parse the names of the biological entities (BEs)
#'
#' Species BEs (no prefix) give a tip of the tree; genus_, complex_ (treated as
#' a genus), family_ and order_ BEs give a global taxon id if their prefix is in
#' taxo_lvl. BEs whose prefix is not in taxo_lvl, species absent from the tree
#' and unknown taxa are reported as unused.
#' @param be BE names.
#' @param tree Checked tree.
#' @param taxa Output of \code{index_taxa}.
#' @param taxo_lvl Checked prefixes of the partially assigned BEs to use (see
#'   \code{check_taxo_lvl}).
#' @return List with sp_tip, gid and unused (data frame).
#' @noRd
parse_bes <- function(be, tree, taxa, taxo_lvl) {
  # get the name and the rank of the BEs (Genus_species, genus, family, order, or complex_XX) from raw be names
  has_rank <- grepl("^(genus|family|complex|order)_", be)
  prefix   <- ifelse(has_rank, sub("_.*$", "", be), "spec")
  rest     <- ifelse(has_rank, sub("^[^_]+_", "", be), be)
  name     <- ifelse(prefix == "spec",
                     sub("^([^_]+_[^_]+).*$", "\\1", rest),   # Genus_species
                     sub("_.*$", "", rest))                   # first word
  name[prefix == "complex"] <- paste0("complex_", name[prefix == "complex"])
  name     <- normalize_name(name)

  sp_tip <- ifelse(prefix == "spec", match(name, tree$tip.label), NA_integer_)
  rank   <- c(genus = "genus", complex = "genus", family = "family", order = "order")[prefix]
  used   <- prefix %in% taxo_lvl                             # partially assigned BEs kept
  gid    <- rep(NA_integer_, length(be))
  for (rk in mrpd_levels) {
    w <- which(rank == rk & used)
    gid[w] <- taxa$offset[[rk]] + match(name[w], taxa$names[[rk]]) # get the index of each partially assigned BEs in taxo, using offset of the rank + position of the taxon in the taxo_df
  }
  why <- ifelse(prefix != "spec" & !used, paste0(prefix, " BE (not in taxo_lvl)"),
         ifelse(prefix == "spec" & is.na(sp_tip), "species not in the tree",
         ifelse(prefix != "spec" & is.na(gid), "taxon not in taxo_df or tree", NA)))
  # prefix written with a capital letter (Genus_Gobius): treated as a species, hint given
  miscase <- prefix == "spec" & is.na(sp_tip) &
    grepl("^(genus|family|order|complex)_", be, ignore.case = TRUE)
  why[miscase] <- paste0("species not in the tree (did you mean '",
                         tolower(sub("_.*$", "", be[miscase])), sub("^[^_]+", "", be[miscase]),
                         "'? prefixes are lower case)")
  list(sp_tip = sp_tip, gid = gid,
       unused = data.frame(be = be[!is.na(why)], reason = why[!is.na(why)]))
}
