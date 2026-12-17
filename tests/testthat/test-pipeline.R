test_that("similarity placement searches within the order first", {
  set.seed(3)
  rnd <- function() paste(sample(c("A", "C", "G", "T"), 250, TRUE), collapse = "")
  a <- rnd(); b <- rnd()
  near <- function(x) { substr(x, 50, 54) <- "TTTTT"; x }
  s <- Biostrings::DNAStringSet(c(o1 = a, o2 = b, new = near(b)))
  tax <- data.frame(OTU = c("o1", "o2", "new"), order = c("X", "Y", "X"),
                    genus = c("G1", "G2", NA))
  grp <- make_groups(tax, "genus")
  tr <- ape::read.tree(text = "(o1:1,o2:1);")
  pl <- place_by_similarity(tr, s, tax, grp, which = "order:X", distance = "kmer", verbose = FALSE)
  expect_equal(pl$log$attached_to, "G1")        # same order, although o2 is more similar
  expect_equal(pl$log$searched, "order")
  tax$order <- NA
  grp <- make_groups(tax, "genus")
  pl2 <- place_by_similarity(tr, s, tax, grp, which = "none:new", distance = "kmer", verbose = FALSE)
  expect_equal(pl2$log$attached_to, "G2")       # no rank: most similar overall
  expect_equal(pl2$log$searched, "global")
})

test_that("a group not in the backbone becomes one clade next to the most similar clade", {
  set.seed(5)
  rnd <- function(n = 300) paste(sample(c("A", "C", "G", "T"), n, TRUE), collapse = "")
  mut <- function(x, n = 10) { p <- sample(nchar(x), n); for (i in p) substr(x, i, i) <- sample(c("A","C","G","T"), 1); x }
  a <- rnd(); b <- rnd()
  s <- Biostrings::DNAStringSet(c(a1 = mut(a), a2 = mut(a), b1 = mut(b), b2 = mut(b),
                                  n1 = mut(b, 30), n2 = mut(b, 30), n3 = mut(b, 30)))
  tax <- data.frame(OTU = names(s), order = "Ord", family = c("FA", "FA", "FB", "FB", "FNew", "FNew", "FNew"),
                    genus = NA_character_)
  grp <- make_groups(tax, "family")
  tr <- ape::read.tree(text = "((a1:1,a2:1):1,(b1:1,b2:1):1);")
  res <- place_by_similarity(tr, s, tax, grp, which = "FNew", distance = "kmer", verbose = FALSE)
  expect_setequal(res$tree$tip.label, names(s))
  expect_equal(unique(res$log$attached_to), "FB")
  expect_true(ape::is.monophyletic(res$tree, c("n1", "n2", "n3")))
  expect_true(ape::is.monophyletic(res$tree, c("b1", "b2", "n1", "n2", "n3")))
})

for (rk in c("genus", "family")) {
  test_that(paste("full pipeline runs on the ITS example at", rk, "level"), {
    tax <- read_taxonomy(ex("its_example.tax"))
    seqs <- read_otu_seqs(ex("its_example.fasta"))
    res <- edna_arbor(ex("its_backbone.tre"), tax, seqs, graft_rank = rk, seed = 1,
                      subtree_args = list(distance = "kmer"),
                      finalize_args = list(ultrametric = "extend"), verbose = FALSE)
    expect_s3_class(res, "edna_arbor")
    expect_setequal(res$tree$tip.label, intersect(tax$OTU, names(seqs)))
    expect_equal(anyDuplicated(res$tree$tip.label), 0)
    expect_true(ape::is.ultrametric(res$tree, option = 2))
    expect_equal(nrow(res$placement), nrow(tax))
    expect_false(any(res$placement$route %in% "not_placed"))
    expect_output(summary(res), "How OTUs entered")
  })
}

test_that("full pipeline runs on the 16S example with a GTDB backbone", {
  tax <- read_taxonomy(ex("16s_example.tax"))
  seqs <- read_otu_seqs(ex("16s_example.fasta"))
  res <- edna_arbor(ex("16s_backbone.tre"), tax, seqs, n_trees = 2, seed = 1,
                    subtree_args = list(distance = "kmer"),
                    finalize_args = list(ultrametric = "none"), verbose = FALSE)
  expect_s3_class(res$tree, "multiPhylo")
  expect_length(res$tree, 2)
  expect_equal(ape::Ntip(res$tree[[1]]), length(intersect(tax$OTU, names(seqs))))
})

test_that("alignment-based subtrees work when DECIPHER is installed", {
  skip_if_not_installed("DECIPHER")
  seqs <- read_otu_seqs(ex("its_example.fasta"))
  st <- nj_subtree(seqs[1:5], distance = "alignment")
  expect_s3_class(st, "phylo")
  expect_equal(ape::Ntip(st), 5)
})

test_that("subtrees are fitted into the guide tree, so tips end at nearly the same depth", {
  tax <- read_taxonomy(ex("its_example.tax"))
  seqs <- read_otu_seqs(ex("its_example.fasta"))
  bb <- ape::read.tree(ex("its_backbone.tre")); bb$edge.length <- NULL
  res <- edna_arbor(bb, tax, seqs, graft_rank = "genus", seed = 1,
                    subtree_args = list(distance = "kmer"),
                    finalize_args = list(ultrametric = "none"), verbose = FALSE)
  dep <- ape::node.depth.edgelength(res$tree)[seq_len(ape::Ntip(res$tree))]
  expect_lt(diff(range(dep)) / max(dep), 0.1)
})

test_that("groups attached next to the same clade form a polytomy, not a ladder", {
  set.seed(7)
  rnd <- function() paste(sample(c("A", "C", "G", "T"), 250, TRUE), collapse = "")
  mut <- function(x, n) { p <- sample(nchar(x), n); for (i in p) substr(x, i, i) <- sample(c("A","C","G","T"), 1); x }
  a <- rnd(); b <- rnd()
  s <- Biostrings::DNAStringSet(c(a1 = mut(a, 3), a2 = mut(a, 3), b1 = b,
                                  x1 = mut(a, 40), x2 = mut(a, 60), x3 = mut(a, 80)))
  tax <- data.frame(OTU = names(s), order = "O", genus = c("GA", "GA", "GB", NA, NA, NA))
  tax$OTU <- names(s)
  grp <- make_groups(tax, "genus")
  grp$group[grp$OTU %in% c("x1", "x2", "x3")] <- c("q1", "q2", "q3")   # three separate groups
  grp$group_rank[grp$OTU %in% c("x1", "x2", "x3")] <- "genus"
  tr <- ape::read.tree(text = "((a1:0.5,a2:0.5):0.5,b1:1);")
  pl <- place_by_similarity(tr, s, tax, grp, which = c("q1", "q2", "q3"), distance = "kmer", verbose = FALSE)
  expect_true(all(pl$log$attached_to == "GA"))
  par <- function(n) pl$tree$edge[pl$tree$edge[, 2] == n, 1]
  ga <- ape::getMRCA(pl$tree, c("a1", "a2"))
  for (x in c("x1", "x2", "x3")) expect_equal(par(match(x, pl$tree$tip.label)), par(ga))
})

test_that("coverage counts backbone and added taxa and all OTUs", {
  p <- data.frame(OTU = paste0("o", 1:5), group = c("G1", "G1", "G2", "family:F2", "G3"),
                  group_rank = c("genus", "genus", "genus", "family", "genus"),
                  route = c("backbone_tip", "backbone_tip", "attached_family", "attached_family",
                            "attached_order_mrca"))
  tax <- data.frame(OTU = p$OTU, order = "O", family = c("F1", "F1", "F1", "F2", "F3"),
                    genus = c("G1", "G1", "G2", NA, "G3"))
  cv <- backbone_coverage(p, tax, "genus")
  expect_equal(cv$taxa$n, c(1, 2))
  expect_equal(cv$parents$n_added, 2)
  expect_equal(cv$parents$n_with_backbone, 1)
  expect_equal(cv$otus$n, c(2, 2, 1))
  expect_equal(as.vector(cv$added_route[c("attached_family", "attached_order")]), c(1, 1))
})

test_that("include = 'backbone' keeps only OTUs of genera in the backbone", {
  tax <- read_taxonomy(ex("16s_example.tax"))
  seqs <- read_otu_seqs(ex("16s_example.fasta"))
  res <- edna_arbor(ex("16s_backbone.tre"), tax, seqs, graft_rank = "genus", seed = 1,
                    subtree_args = list(distance = "kmer"),
                    finalize_args = list(ultrametric = "none"), include = "backbone",
                    verbose = FALSE)
  kept <- res$placement$OTU[res$placement$route != "dropped"]
  expect_setequal(res$tree$tip.label, kept)
  expect_true(all(grepl("^backbone", res$placement$route[res$placement$route != "dropped"])))
  expect_false(any(res$dropped$OTU %in% res$tree$tip.label))
  expect_equal(nrow(res$dropped) + length(kept), nrow(res$placement))
  expect_output(summary(res), "Dropped")
})

test_that("place_remaining = FALSE skips the similarity step", {
  tax <- read_taxonomy(ex("its_example.tax"))
  seqs <- read_otu_seqs(ex("its_example.fasta"))
  run <- function(pr) edna_arbor(ex("its_backbone.tre"), tax, seqs, graft_rank = "genus",
                                 seed = 1, place_remaining = pr,
                                 subtree_args = list(distance = "kmer"),
                                 finalize_args = list(ultrametric = "none"), verbose = FALSE)
  on <- run(TRUE); off <- run(FALSE)
  sim_otus <- on$placement$OTU[on$placement$step %in% "4"]
  expect_gt(length(sim_otus), 0)                      # the example has step-4 OTUs
  expect_false(any(off$placement$step %in% "4"))
  expect_false(any(grepl("^similarity_", off$placement$route)))
  expect_setequal(off$tree$tip.label, setdiff(on$tree$tip.label, sim_otus))
  expect_setequal(off$placement$OTU[off$placement$route == "not_placed"], sim_otus)
  expect_false(off$settings$place_remaining)
  expect_output(print(off), "not placed, place_remaining = FALSE")
  expect_output(summary(off), "skipped with place_remaining = FALSE")
  expect_error(run(NA), "place_remaining")
})
