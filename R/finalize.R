#' Finalise the community tree
#'
#' Drops all tips that are not OTUs of `tax` (e.g. backbone genera without
#' OTUs), fixes missing, zero or negative branch lengths, and optionally makes
#' the tree ultrametric with [ape::chronos()].
#'
#' Note on `chronos()`: with `model = "clock"` a single rate is fitted and
#' `lambda` has no effect. `lambda` matters for `model = "correlated"` or
#' `"relaxed"`, where `lambda = 0` means no penalty on rate variation.
#'
#' @param tree A `phylo`.
#' @param tax OTU taxonomy.
#' @param ultrametric How to make the tree ultrametric: `"chronos"`
#'   (penalised likelihood, [ape::chronos()], as in the original scripts;
#'   slow, about 10 min for 1,400 tips), `"extend"` (fast: terminal edges
#'   extended so all tips reach the furthest tip,
#'   [phytools::force.ultrametric()]) or `"none"`.
#' @param model,lambda Passed to [ape::chronos()].
#' @param min_brlen Replacement for missing, zero or negative branch lengths.
#' @param quiet Suppress chronos output.
#' @return A plain `phylo`.
#' @export
finalize_tree <- function(tree, tax,
                          ultrametric = c("chronos", "extend", "none"),
                          model = "clock", lambda = 1, min_brlen = 1e-7,
                          quiet = TRUE) {
  ultrametric <- match.arg(ultrametric)
  drop <- setdiff(tree$tip.label, tax$OTU)
  if (length(drop)) tree <- ape::drop.tip(tree, drop, collapse.singles = TRUE)
  tree$root.edge <- NULL
  tree$node.label <- NULL
  bad <- is.na(tree$edge.length) | tree$edge.length <= 0
  tree$edge.length[bad] <- min_brlen
  if (ultrametric == "chronos") {
    run <- function() ape::chronos(tree, lambda = lambda, model = model, quiet = quiet)
    tree <- if (quiet) suppressWarnings(suppressMessages(run())) else run()
    attributes(tree)[c("call", "ploglik", "rates", "message", "PHIIC")] <- NULL
    class(tree) <- "phylo"
  } else if (ultrametric == "extend") {
    tree <- phytools::force.ultrametric(tree, method = "extend", message = FALSE)
  }
  tree
}

#' Summarise several trees into one
#'
#' Builds a majority-rule consensus of the trees returned by
#' `edna_arbor(n_trees > 1)`, gives it branch lengths averaged over the input
#' trees ([phytools::consensus.edges()]) and optionally makes it ultrametric.
#'
#' @param trees A `multiPhylo` or an `edna_arbor` result.
#' @param p Proportion for the consensus (0.5 = majority rule).
#' @inheritParams finalize_tree
#' @return A `phylo`.
#' @export
consensus_tree <- function(trees, p = 0.5,
                           ultrametric = c("chronos", "extend", "none"),
                           model = "clock", lambda = 1) {
  if (inherits(trees, "edna_arbor")) trees <- trees$tree
  if (!inherits(trees, "multiPhylo")) stop("Need several trees (multiPhylo).")
  ct <- phytools::consensus.edges(trees, method = "mean.edge", consensus.tree =
                                    ape::consensus(trees, p = p, check.labels = TRUE))
  ct <- ape::multi2di(ct, random = FALSE)
  finalize_tree(ct, data.frame(OTU = ct$tip.label), ultrametric = match.arg(ultrametric),
                model = model, lambda = lambda)
}
