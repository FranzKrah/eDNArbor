#' Build neighbour-joining subtrees per OTU group
#'
#' For every group of OTUs (see [make_groups()]) with at least `min_otus`
#' OTUs that have a sequence, the sequences are aligned with DECIPHER (or
#' compared by k-mer profiles), a distance matrix is computed and a
#' neighbour-joining tree is built and midpoint-rooted.
#'
#' @param seqs OTU sequences ([read_otu_seqs()]).
#' @param groups OTU groups from [make_groups()].
#' @param which Optional character vector of group ids to build.
#' @param distance `"alignment"` (DECIPHER `AlignSeqs()` + `DistanceMatrix()`,
#'   as in the original scripts) or `"kmer"` (alignment-free, faster, see
#'   [kmer_distance()]).
#' @param align_args List of extra arguments to `DECIPHER::AlignSeqs()`.
#' @param k k-mer length for `distance = "kmer"`.
#' @param min_otus Minimum number of OTUs for a subtree (default 2).
#' @param cores Number of cores for building subtrees in parallel (forked
#'   processes via [parallel::mclapply()]; macOS and Linux only, on Windows
#'   one core is used).
#' @param verbose Print progress.
#' @return A named list of rooted `phylo` objects, one per group id.
#' @export
build_subtrees <- function(seqs, groups, which = NULL,
                           distance = c("alignment", "kmer"),
                           align_args = list(iterations = 10, refinements = 10),
                           k = 6, min_otus = 2, cores = 1, verbose = TRUE) {
  distance <- match.arg(distance)
  g <- groups[groups$OTU %in% names(seqs), ]
  if (!is.null(which)) g <- g[g$group %in% which, ]
  grp <- split(g$OTU, g$group)
  grp <- grp[lengths(grp) >= min_otus]
  if (!length(grp)) return(list())
  # largest groups first, so parallel workers finish at similar times
  grp <- grp[order(lengths(grp), decreasing = TRUE)]
  one <- function(id) {
    if (verbose && cores == 1) message("  ", id, ": ", length(grp[[id]]), " OTUs")
    nj_subtree(seqs[grp[[id]]], distance = distance, align_args = align_args, k = k)
  }
  if (cores > 1 && .Platform$OS.type == "unix") {
    if (verbose) message("  ", length(grp), " subtrees on ", cores, " cores")
    out <- parallel::mclapply(names(grp), one, mc.cores = cores, mc.preschedule = FALSE)
  } else {
    out <- lapply(names(grp), one)
  }
  names(out) <- names(grp)
  bad <- vapply(out, function(x) !inherits(x, "phylo"), TRUE)
  if (any(bad)) stop("Subtree failed for: ", paste(names(out)[bad], collapse = ", "))
  out
}

#' Neighbour-joining tree for a set of sequences
#'
#' @inheritParams build_subtrees
#' @param seqs A named `DNAStringSet` with at least two sequences.
#' @return A rooted `phylo` with non-negative branch lengths.
#' @export
nj_subtree <- function(seqs, distance = c("alignment", "kmer"),
                       align_args = list(iterations = 10, refinements = 10),
                       k = 6) {
  distance <- match.arg(distance)
  n <- length(seqs)
  if (n < 2) stop("Need at least two sequences.")
  if (distance == "alignment") {
    if (!requireNamespace("DECIPHER", quietly = TRUE))
      stop("distance = 'alignment' needs the Bioconductor package DECIPHER: ",
           "BiocManager::install('DECIPHER'), or use distance = 'kmer'.")
    aln <- do.call(DECIPHER::AlignSeqs, c(list(seqs, verbose = FALSE), align_args))
    dm <- DECIPHER::DistanceMatrix(aln, verbose = FALSE)
  } else {
    dm <- kmer_distance(seqs, k = k)
  }
  dimnames(dm) <- list(names(seqs), names(seqs))
  dm[is.na(dm)] <- max(dm, na.rm = TRUE)
  if (n == 2) {
    tr <- ape::read.tree(text = sprintf("(%s:%f,%s:%f);", "A", dm[1, 2] / 2, "B", dm[1, 2] / 2))
    tr$tip.label <- names(seqs)
  } else {
    tr <- ape::nj(stats::as.dist(dm))
    tr$edge.length[tr$edge.length < 0] <- 0
    tr <- phytools::midpoint.root(tr)
  }
  tr$edge.length[tr$edge.length < 0] <- 0
  tr$node.label <- NULL
  tr
}

#' Graft subtrees onto a guide tree
#'
#' Each guide-tree tip that stands for a group of OTUs is replaced by the
#' group's subtree from [build_subtrees()], or renamed to the OTU when the
#' group has a single OTU.
#'
#' @param guide An `edna_guide` from [build_guide_tree()] or a `phylo`.
#' @param subtrees Named list of subtrees from [build_subtrees()].
#' @param groups OTU groups from [make_groups()] (only OTUs with a sequence).
#' @param subtree_scale How subtree branch lengths (sequence distances) are
#'   put on the scale of the guide tree. `"fit"` (default) rescales each
#'   subtree so that its height is `crown_fraction` of the guide-tree edge
#'   leading to the group's tip; the rest of that edge becomes the stem. The
#'   OTU tips then end where the group tip ended, so the tree stays (nearly)
#'   ultrametric. A number multiplies the distances instead.
#' @param crown_fraction Share of the group's tip edge given to the subtree
#'   with `subtree_scale = "fit"`.
#' @param verbose Print one progress line per grafted group.
#' @return A list with `tree` and `log` (one row per grafted OTU, with its
#'   group).
#' @export
graft_subtrees <- function(guide, subtrees, groups, subtree_scale = "fit",
                           crown_fraction = 0.5, verbose = FALSE) {
  tree <- if (inherits(guide, "edna_guide")) guide$tree else guide
  members <- split(groups$OTU, groups$group)
  todo <- intersect(tree$tip.label, names(members))
  log <- vector("list", length(todo))
  for (gi in seq_along(todo)) {
    g <- todo[gi]
    otus <- members[[g]]
    if (verbose) message(sprintf("  [%d/%d] %s (%d OTU%s)", gi, length(todo), g,
                                 length(otus), if (length(otus) == 1) "" else "s"))
    tp <- match(g, tree$tip.label)
    if (!is.null(subtrees[[g]])) {
      st <- subtrees[[g]]
      el <- tree$edge.length[tree$edge[, 2] == tp]
      h <- max(ape::node.depth.edgelength(st))
      if (identical(subtree_scale, "fit")) {
        st$edge.length <- if (h > 0) st$edge.length * crown_fraction * el / h else
          rep(crown_fraction * el / 2, length(st$edge.length))
        tree$edge.length[tree$edge[, 2] == tp] <- el * (1 - crown_fraction)
      } else {
        st$edge.length <- st$edge.length * subtree_scale
        h <- h * subtree_scale
        tree$edge.length[tree$edge[, 2] == tp] <- max(el - h, el * 0.1)
      }
      st$root.edge <- 0
      tree <- ape::bind.tree(tree, st, where = tp)
      if (g %in% tree$tip.label) tree <- ape::drop.tip(tree, g)
      log[[gi]] <- data.frame(OTU = st$tip.label, group = g, stringsAsFactors = FALSE)
    } else if (length(otus) == 1) {
      tree$tip.label[tp] <- otus
      log[[gi]] <- data.frame(OTU = otus, group = g, stringsAsFactors = FALSE)
    }
  }
  log <- do.call(rbind, c(log, list(make.row.names = FALSE)))
  if (is.null(log)) log <- data.frame(OTU = character(0), group = character(0))
  list(tree = tree, log = log)
}
