#' Place groups that are not in the backbone by sequence similarity
#'
#' Step 4 of the placement rule. A group whose taxon and higher ranks were
#' all not found in the backbone (status `not_in_backbone` in the guide-tree
#' log) is attached next to the most similar clade already in the tree.
#'
#' Candidates are the OTUs in the tree that share the group's order (or, if
#' there are none, class, then phylum; only the group's own rank and ranks above it
#' are used); with `global_fallback` all OTUs in the tree are used last.
#' Candidates are grouped into clades by their own group (genus, or e.g.
#' family for OTUs without genus). For each clade, every OTU of the group
#' contributes its highest k-mer similarity to an OTU of the clade, and these
#' values are averaged. The group (its NJ subtree, or the single OTU) is
#' attached halfway along the stem of the best clade. Groups attached next to
#' the same clade share one new node (a polytomy).
#'
#' @param tree A `phylo` with OTU tips, e.g. from [graft_subtrees()].
#' @param seqs OTU sequences.
#' @param tax OTU taxonomy.
#' @param groups OTU groups from [make_groups()] (OTUs with a sequence).
#' @param which Group ids to place.
#' @param subtrees Named list of subtrees from [build_subtrees()]; groups
#'   with several OTUs and no subtree get one built here.
#' @param constrain Ranks used to restrict the search, in order.
#' @param global_fallback Search all OTUs in the tree if no rank in
#'   `constrain` gives candidates; otherwise the group is left out.
#' @param k k-mer length.
#' @param anchored OTUs placed through the backbone; attachments next to the
#'   same clade then share one node. Default: all tips of `tree`.
#' @inheritParams build_subtrees
#' @return A list with `tree` and `log` (one row per placed OTU: `group`,
#'   `searched` = rank whose OTUs were searched, `attached_to` = best clade,
#'   `similarity` = its average similarity).
#' @export
place_by_similarity <- function(tree, seqs, tax, groups, which, subtrees = list(),
                                constrain = c("order", "class", "phylum"),
                                global_fallback = TRUE, k = 6, anchored = NULL,
                                distance = c("alignment", "kmer"),
                                align_args = list(iterations = 10, refinements = 10),
                                verbose = TRUE) {
  distance <- match.arg(distance)
  empty <- data.frame(OTU = character(0), group = character(0), searched = character(0),
                      attached_to = character(0), similarity = numeric(0))
  if (is.null(anchored)) anchored <- tree$tip.label
  ranks <- setdiff(names(tax), "OTU")
  placed <- intersect(tree$tip.label, names(seqs))
  members <- split(groups$OTU, groups$group)
  which <- intersect(which, names(members))
  if (!length(which) || !length(placed)) return(list(tree = tree, log = empty))

  tp <- tax[match(placed, tax$OTU), , drop = FALSE]
  clade_of <- groups$group[match(placed, groups$OTU)]
  clade_of[is.na(clade_of)] <- placed[is.na(clade_of)]
  g_rank <- setNames(groups$group_rank, groups$group)

  # 1. candidates for every group: OTUs in the tree sharing its order (class, ...)
  plan <- lapply(which, function(g) {
    otus <- intersect(members[[g]], names(seqs))
    if (!length(otus)) return(NULL)
    info <- tax[match(otus, tax$OTU), , drop = FALSE]
    gr <- g_rank[[g]]
    above <- if (gr %in% ranks) ranks[seq_len(match(gr, ranks))] else ranks
    for (r in intersect(constrain, above)) {
      v <- stats::na.omit(info[[r]])
      if (!length(v)) next
      v <- names(sort(table(v), decreasing = TRUE))[1]
      cand <- which(!is.na(tp[[r]]) & tp[[r]] == v)
      if (length(cand)) return(list(otus = otus, used = r, key = paste(r, v), cand = cand))
    }
    if (!global_fallback) return(NULL)
    list(otus = otus, used = "global", key = "global", cand = seq_along(placed))
  })
  names(plan) <- which

  # 2. most similar clade: single OTUs with the same candidates in one batch,
  #    groups of several OTUs by the average of their OTUs' best similarities
  best <- setNames(rep(NA_character_, length(which)), which)
  sim <- setNames(rep(NA_real_, length(which)), which)
  one <- vapply(plan, function(x) !is.null(x) && length(x$otus) == 1, NA)
  for (key in unique(vapply(plan[one], `[[`, "", "key"))) {
    gs <- names(plan)[one][vapply(plan[one], `[[`, "", "key") == key]
    cand <- plan[[gs[1]]]$cand
    q <- vapply(plan[gs], `[[`, "", "otus")
    m <- clade_best(seqs[q], seqs[placed[cand]], clade_of[cand], k = k)
    j <- max.col(m, ties.method = "first")
    best[gs] <- colnames(m)[j]
    sim[gs] <- m[cbind(seq_along(gs), j)]
  }
  for (g in names(plan)[!one]) {
    x <- plan[[g]]
    if (is.null(x)) next
    score <- clade_scores(seqs[x$otus], seqs[placed[x$cand]], clade_of[x$cand], k = k)
    best[g] <- names(which.max(score))
    sim[g] <- max(score)
  }

  # 3. attach, in the order given
  logs <- vector("list", length(which))
  for (gi in seq_along(which)) {
    g <- which[gi]
    x <- plan[[g]]
    if (is.null(x)) next
    otus <- x$otus
    mates <- intersect(placed[x$cand][clade_of[x$cand] == best[[g]]], tree$tip.label)
    target <- if (length(mates) > 1) ape::getMRCA(tree, mates) else match(mates, tree$tip.label)
    st <- if (length(otus) == 1) otus else if (!is.null(subtrees[[g]])) subtrees[[g]] else
      nj_subtree(seqs[otus], distance = distance, align_args = align_args, k = k)
    tree <- attach_subtree(tree, st, target, anchored = anchored)
    if (verbose) message(sprintf("  [%d/%d] %s (%d OTU%s) next to %s", gi, length(which), g,
                                 length(otus), if (length(otus) == 1) "" else "s", best[[g]]))
    logs[[gi]] <- data.frame(OTU = otus, group = g, searched = x$used, attached_to = best[[g]],
                             similarity = unname(sim[[g]]), stringsAsFactors = FALSE)
  }
  log <- do.call(rbind, c(logs, list(make.row.names = FALSE)))
  if (is.null(log)) log <- empty
  list(tree = tree, log = log)
}
