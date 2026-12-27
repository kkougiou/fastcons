test_that("fair_proportion_ed_cpp matches pure-R Isaac et al. (2007) across arbitrary edge orders and polytomies", {
  ref_fp_ed <- function(tr) {
    po <- ape::reorder.phylo(tr, "postorder")
    nt <- length(tr$tip.label)
    ntot <- nt + tr$Nnode
    nd <- integer(ntot)
    nd[seq_len(nt)] <- 1L
    for (r in seq_len(nrow(po$edge))) {
      nd[po$edge[r, 1L]] <- nd[po$edge[r, 1L]] + nd[po$edge[r, 2L]]
    }
    ed <- numeric(ntot)
    for (r in rev(seq_len(nrow(po$edge)))) {
      ed[po$edge[r, 2L]] <- ed[po$edge[r, 1L]] + po$edge.length[r] / nd[po$edge[r, 2L]]
    }
    stats::setNames(ed[seq_len(nt)], tr$tip.label)
  }

  set.seed(2026L)
  tr <- ape::rtree(120L)
  tbl <- data.frame(
    species = tr$tip.label,
    category = rep(c("LC", "NT", "VU", "EN", "CR"), length.out = 120L),
    stringsAsFactors = FALSE
  )
  res <- biodiv_edge(tr, tbl, audit_pruned = FALSE)
  expect_equal(res$species_table$ED_full, unname(ref_fp_ed(tr)), tolerance = 1e-13)

  # Shuffled edge order (non-cladewise, non-postorder)
  perm <- sample.int(nrow(tr$edge))
  tr_shuf <- tr
  tr_shuf$edge <- tr$edge[perm, , drop = FALSE]
  tr_shuf$edge.length <- tr$edge.length[perm]
  res_shuf <- biodiv_edge(tr_shuf, tbl, audit_pruned = FALSE)
  expect_equal(res_shuf$species_table$ED_full, res$species_table$ED_full, tolerance = 1e-14)

  # Tree with polytomies
  tr_poly <- ape::di2multi(tr, tol = 0.25)
  res_poly <- biodiv_edge(tr_poly, tbl, audit_pruned = FALSE)
  expect_equal(res_poly$species_table$ED_full, unname(ref_fp_ed(tr_poly)), tolerance = 1e-13)
})
