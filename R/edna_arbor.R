#' Build a community phylogeny in one call
#'
#' Places every OTU by one rule (see `vignette("methods", "eDNArbor")`):
#'
#' 1. OTUs are grouped by their lowest known rank ([make_groups()]): genus;
#'    without genus their family. OTUs known only
#'    above family (e.g. order) are placed one by one in step 4.
#' 2. Each group gets one neighbour-joining subtree ([build_subtrees()]); a
#'    group of one OTU is a single tip.
#' 3. The group is put into the backbone ([build_guide_tree()]): (a) where its
#'    own taxon is (replacing the genus tip, or joining the family's clade),
#'    otherwise (b) at the node of its lowest higher rank found in the
#'    backbone, by label or else by MRCA (family, order, class ...), as a
#'    polytomy. The guide-tree tips are then replaced by the subtrees
#'    ([graft_subtrees()]).
#' 4. Groups with no rank in the backbone are attached next to the most
#'    similar clade, searched within their order, class, phylum
#'    ([place_by_similarity()]). Skipped with `place_remaining = FALSE`.
#' 5. Groups attached at the same point share one node (a polytomy).
#'
#' Finally backbone tips without OTUs are dropped and the tree is optionally
#' made ultrametric ([finalize_tree()]).
#'
#' @param backbone Backbone phylogeny: a `phylo`, a Newick file or an
#'   `edna_backbone` from [prepare_backbone()].
#' @param tax OTU taxonomy from [read_taxonomy()].
#' @param seqs OTU sequences from [read_otu_seqs()].
#' @param graft_rank `"genus"` or `"family"`: the lowest rank used to group
#'   OTUs and the level of the guide tree.
#' @param n_trees Number of trees to build. Each uses a different random
#'   resolution of the guide-tree polytomies; > 1 returns a `multiPhylo`
#'   (see [consensus_tree()]).
#' @param seed Random seed (for reproducible polytomy resolution).
#' @param cores Cores for building subtrees in parallel (macOS/Linux).
#' @param guide_args,subtree_args,place_args,finalize_args Lists of further
#'   arguments for [build_guide_tree()], [build_subtrees()],
#'   [place_by_similarity()] and [finalize_tree()].
#' @param include `"all"` (default) places every OTU. `"backbone"` keeps
#'   only OTUs whose genus (family with `graft_rank = "family"`) is in the
#'   backbone (as a tip, a node label, or the MRCA of its lower taxa); all
#'   other OTUs are dropped and listed in `dropped`. Use it for a smaller tree
#'   that rests on the backbone alone.
#' @param max_group_rank Highest rank at which OTUs form one group and one
#'   subtree (default `"family"`). OTUs known only at a higher rank (e.g.
#'   order Diptera) are placed one by one next to their most similar clade
#'   within that rank. `NULL` for no limit.
#' @param place_remaining If `TRUE` (default), groups and OTUs with no rank
#'   in the backbone are attached by sequence similarity (step 4,
#'   [place_by_similarity()]). If `FALSE`, this step is skipped: the tree
#'   holds only OTUs placed through the backbone taxonomy (steps 3a and 3b),
#'   and the others are listed in `placement` with route `"not_placed"`.
#' @param verbose Print progress.
#' @return An object of class `edna_arbor` with elements `tree`, `guide`
#'   (the guide tree object), `placement` (one row per OTU: its group, the
#'   step and route by which it entered the tree, what it was attached to),
#'   `coverage` (genera or families in the backbone vs added, the families or
#'   orders of the added ones, OTUs per category; printed by `summary()`),
#'   `dropped` (OTUs left out with `include = "backbone"`, and why) and
#'   `settings`.
#' @export
#' @examples
#' \dontrun{
#' ex  <- function(f) system.file("extdata", f, package = "eDNArbor")
#' res <- edna_arbor(ex("its_backbone.tre"), read_taxonomy(ex("its_example.tax")),
#'                   read_otu_seqs(ex("its_example.fasta")), graft_rank = "genus")
#' summary(res)
#' }
edna_arbor <- function(backbone, tax, seqs, graft_rank = c("genus", "family"),
                       n_trees = 1, seed = NULL, cores = 1,
                       guide_args = list(), subtree_args = list(),
                       place_args = list(), finalize_args = list(),
                       include = c("all", "backbone"), max_group_rank = "family",
                       place_remaining = TRUE, verbose = TRUE) {
  if (!is.logical(place_remaining) || length(place_remaining) != 1 || is.na(place_remaining))
    stop("'place_remaining' must be TRUE or FALSE.")
  graft_rank <- match.arg(graft_rank)
  include <- match.arg(include)
  if (!inherits(backbone, "edna_backbone")) backbone <- prepare_backbone(backbone)
  if (!is.null(seed)) set.seed(seed)
  t0 <- Sys.time(); tl <- t0
  say <- function(...) if (verbose) {
    now <- Sys.time()
    message(sprintf("[%6.1f min, +%5.1f min] ", as.numeric(difftime(now, t0, units = "mins")),
                    as.numeric(difftime(now, tl, units = "mins"))), ...)
    tl <<- now
  }

  say("1  Grouping OTUs by lowest known rank")
  groups <- make_groups(tax, graft_rank, seqs = seqs, max_rank = max_group_rank)
  say("2  Building guide tree (", graft_rank, " level)")
  # backbone polytomies are resolved at random for each tree; groups attached
  # to the same node stay a polytomy in the final tree
  make_guide <- function() do.call(build_guide_tree, c(list(backbone, tax, rank = graft_rank,
                                                            groups = groups), guide_args))
  guide <- make_guide()
  # OTUs known only above max_group_rank are placed one by one among their
  # relatives; if their taxon has no relatives in the tree, they stay one group
  sg <- unique(groups[groups$single & groups$group_rank != "none", c("group_rank", "group_taxon")])
  if (nrow(sg)) {
    in_tree <- guide$log$taxon[guide$log$status != "not_in_backbone"]
    ok_otu <- groups$OTU[!groups$single & groups$group %in% in_tree]
    tx <- tax[match(ok_otu, tax$OTU), , drop = FALSE]
    lone <- vapply(seq_len(nrow(sg)), function(i)
      !any(tx[[sg$group_rank[i]]] == sg$group_taxon[i], na.rm = TRUE), NA)
    if (any(lone)) {
      for (i in which(lone)) {
        w <- groups$single & groups$group_rank == sg$group_rank[i] &
          groups$group_taxon == sg$group_taxon[i]
        groups$group[w] <- paste0(sg$group_rank[i], ":", sg$group_taxon[i])
        groups$single[w] <- FALSE
      }
      guide <- make_guide()
    }
  }
  all_groups <- groups; all_log <- guide$log
  if (include == "backbone") {
    # keep only groups of the graft rank whose taxon is in the backbone
    keep <- all_log$taxon[all_log$rank == graft_rank & grepl("^backbone", all_log$status)]
    groups <- groups[groups$group %in% keep, , drop = FALSE]
    say("   include = 'backbone': keeping ", nrow(groups), " of ", nrow(all_groups),
        " OTUs (", length(keep), " ", plural_rank(graft_rank), ")")
    guide <- make_guide()
  }
  say("3  Building subtrees")
  subs <- do.call(build_subtrees, c(list(seqs, groups, cores = cores, verbose = verbose),
                                    subtree_args))
  sub_dist <- if (is.null(subtree_args$distance)) "alignment" else subtree_args$distance
  not_in_bb <- guide$log$taxon[guide$log$status == "not_in_backbone"]

  first <- TRUE
  one_tree <- function() {
    g <- if (first) guide else make_guide()
    first <<- FALSE
    say("4  Grafting subtrees")
    gr <- graft_subtrees(g, subs, groups, verbose = verbose)
    if (place_remaining) {
      say("5  Placing ", length(not_in_bb), " groups not in the backbone by similarity")
      pl <- do.call(place_by_similarity, c(list(gr$tree, seqs, tax, groups, which = not_in_bb,
                                                subtrees = subs, anchored = gr$log$OTU,
                                                distance = sub_dist, verbose = verbose),
                                           place_args))
    } else {
      say("5  Skipped (place_remaining = FALSE): ", length(not_in_bb),
          " groups not in the backbone are left out")
      pl <- list(tree = gr$tree,
                 log = data.frame(OTU = character(0), group = character(0),
                                  searched = character(0), attached_to = character(0),
                                  similarity = numeric(0)))
    }
    say("   Finalising (", if (is.null(finalize_args$ultrametric)) "chronos" else
      finalize_args$ultrametric, ")")
    tr <- do.call(finalize_tree, c(list(pl$tree, tax), finalize_args))
    list(tree = tr, sim = pl$log)
  }
  runs <- lapply(seq_len(n_trees), function(i) one_tree())
  tree <- if (n_trees == 1) runs[[1]]$tree else
    structure(lapply(runs, `[[`, "tree"), class = "multiPhylo")
  say("Done")

  placement <- placement_table(tax, seqs, all_groups, all_log, runs[[1]]$sim,
                               if (n_trees == 1) tree$tip.label else tree[[1]]$tip.label,
                               dropped = setdiff(all_groups$OTU, groups$OTU))
  coverage <- backbone_coverage(placement, tax, graft_rank)
  d <- placement[placement$route == "dropped", c("OTU", "group", "group_rank"), drop = FALSE]
  d$reason <- ifelse(d$group_rank == graft_rank, paste(graft_rank, "not in backbone"),
                     paste("no", graft_rank))
  rownames(d) <- NULL
  structure(list(tree = tree, guide = guide, placement = placement, coverage = coverage,
                 dropped = d,
                 settings = list(graft_rank = graft_rank, n_trees = n_trees, seed = seed,
                                 include = include, place_remaining = place_remaining)),
            class = "edna_arbor")
}

# one row per OTU: group, step (3a, 3b, 4), route and what it was attached to
placement_table <- function(tax, seqs, groups, glog, sim, tips, dropped = character(0)) {
  out <- data.frame(OTU = as.character(tax$OTU), stringsAsFactors = FALSE)
  m <- match(out$OTU, groups$OTU)
  out$group <- groups$group[m]
  out$group_rank <- groups$group_rank[m]
  gl <- glog[match(out$group, glog$taxon), ]
  out$step <- ifelse(grepl("^backbone_", gl$status), "3a",
              ifelse(grepl("^attached_", gl$status),
                     ifelse(gl$attached_rank == out$group_rank, "3a", "3b"), NA))
  out$route <- gl$status
  out$attached_to <- gl$attached_to
  out$similarity <- NA_real_
  s <- match(out$OTU, sim$OTU)
  hit <- !is.na(s)
  out$step[hit] <- "4"
  out$route[hit] <- paste0("similarity_", sim$searched[s[hit]])
  out$attached_to[hit] <- sim$attached_to[s[hit]]
  out$similarity[hit] <- sim$similarity[s[hit]]
  out$route[!out$OTU %in% names(seqs)] <- "no_sequence"
  out$step[!out$OTU %in% names(seqs)] <- NA
  # the backbone coverage needs the route a dropped OTU would have taken
  out$would_be <- ifelse(out$OTU %in% dropped, out$route, NA)
  out$route[out$OTU %in% dropped] <- "dropped"
  out$step[out$OTU %in% dropped] <- NA
  out$attached_to[out$OTU %in% dropped] <- NA
  lost <- !out$OTU %in% tips & !out$route %in% c("no_sequence", "dropped")
  out$route[lost] <- "not_placed"; out$step[lost] <- NA
  if (!length(dropped)) out$would_be <- NULL
  out
}

#' @export
print.edna_arbor <- function(x, ...) {
  nt <- if (inherits(x$tree, "multiPhylo")) ape::Ntip(x$tree[[1]]) else ape::Ntip(x$tree)
  cat("eDNArbor tree (", x$settings$graft_rank, " level): ", nt, " of ",
      nrow(x$placement), " OTUs placed",
      if (!is.null(x$dropped) && nrow(x$dropped))
        paste0(" (", nrow(x$dropped), " dropped, include = '", x$settings$include, "')"),
      if (isFALSE(x$settings$place_remaining))
        paste0(" (", sum(x$placement$route == "not_placed"),
               " not placed, place_remaining = FALSE)"),
      if (x$settings$n_trees > 1)
        paste0(", ", x$settings$n_trees, " trees"), "\n", sep = "")
  invisible(x)
}

#' @export
summary.edna_arbor <- function(object, ...) {
  p <- object$placement
  p <- p[p$route != "dropped", , drop = FALSE]
  step <- ifelse(is.na(p$step), "-", p$step)
  tab <- as.data.frame(table(step = step, route = p$route), stringsAsFactors = FALSE)
  tab <- tab[tab$Freq > 0, ]
  names(tab)[3] <- "n_otus"
  tab$percent <- round(100 * tab$n_otus / nrow(p), 1)
  tab <- tab[order(tab$step, -tab$n_otus), ]
  print(object)
  cv <- object$coverage
  if (!is.null(cv)) {
    rk <- cv$rank; rks <- plural_rank(rk)
    cat(sprintf("\nBackbone coverage (%s level)\n", rk))
    cat(sprintf("  %s in the data:  %d\n", rks, cv$n_taxa))
    for (i in seq_len(nrow(cv$taxa)))
      cat(sprintf("    %-12s %5d (%5.1f%%)\n", cv$taxa$category[i], cv$taxa$n[i], cv$taxa$percent[i]))
    if (length(cv$added_route)) {
      cat(sprintf("  added %s by route:\n", rks))
      for (r in names(cv$added_route))
        cat(sprintf("    %-20s %5d\n", r, cv$added_route[[r]]))
    }
    if (!is.null(cv$parents) && cv$taxa$n[2] > 0)
      cat(sprintf("  added %s belong to %d of %d %s (%.1f%%); %d of these also have %s in the backbone\n",
                  rks, cv$parents$n_added, cv$parents$n_all, plural_rank(cv$parents$rank),
                  100 * cv$parents$n_added / cv$parents$n_all, cv$parents$n_with_backbone, rks))
    cat(sprintf("  OTUs:  %d\n", sum(cv$otus$n)))
    for (i in seq_len(nrow(cv$otus)))
      cat(sprintf("    %-22s %5d (%5.1f%%)\n", cv$otus$category[i], cv$otus$n[i], cv$otus$percent[i]))
  }
  gl <- object$guide$log
  if (!is.null(gl$note) && any(!is.na(gl$note))) {
    nn <- gl[!is.na(gl$note), ]
    cat(sprintf("\nName matches rejected by the homonym check: %d (see res$guide$log$note)\n", nrow(nn)))
    for (i in utils::head(seq_len(nrow(nn)), 5)) cat("    ", nn$taxon[i], ": ", nn$note[i], "\n", sep = "")
    if (nrow(nn) > 5) cat("    ...\n")
  }
  dr <- object$dropped
  if (!is.null(dr) && nrow(dr)) {
    n_all <- nrow(object$placement)
    cat(sprintf("\nDropped (include = \"%s\"): %d of %d OTUs (%.1f%%)\n",
                object$settings$include, nrow(dr), n_all, 100 * nrow(dr) / n_all))
    tb <- table(dr$reason)
    for (r in names(tb)) cat(sprintf("    %-22s %5d (%5.1f%%)\n", r, tb[[r]], 100 * tb[[r]] / n_all))
  }
  cat("\nGroups (", length(unique(p$group[!is.na(p$group)])), "):\n", sep = "")
  print(table(group_rank = p$group_rank[!duplicated(p$group) & !is.na(p$group)]))
  cat("\nHow OTUs entered the tree (3a: own taxon in backbone, 3b: higher rank in",
      "backbone, 4: by similarity",
      if (isFALSE(object$settings$place_remaining)) "; skipped with place_remaining = FALSE",
      "):\n")
  print(tab, row.names = FALSE)
  invisible(tab)
}

#' @export
plot.edna_arbor <- function(x, type = "fan", show.tip.label = FALSE, ...) {
  tr <- if (inherits(x$tree, "multiPhylo")) x$tree[[1]] else x$tree
  ape::plot.phylo(ape::ladderize(tr), type = type, show.tip.label = show.tip.label, ...)
  invisible(x)
}

# backbone coverage at the graft rank: taxa in the backbone vs added, the
# parent taxa (one rank up) of the added ones, and OTUs per category
backbone_coverage <- function(placement, tax, rank) {
  ranks <- setdiff(names(tax), "OTU")
  up <- if (match(rank, ranks) > 1) ranks[match(rank, ranks) - 1] else NA
  pct <- function(n, N) round(100 * n / N, 1)
  p <- placement
  if (!is.null(p$would_be)) p$route <- ifelse(is.na(p$would_be), p$route, p$would_be)
  g <- unique(p[p$group_rank == rank & !is.na(p$group), c("group", "route")])
  inbb <- grepl("^backbone", g$route)
  taxa <- data.frame(category = c("in backbone", "added"), n = c(sum(inbb), sum(!inbb)))
  taxa$percent <- pct(taxa$n, nrow(g))
  added_route <- table(route = sub("_mrca$", "", g$route[!inbb]))
  parents <- NULL
  if (!is.na(up)) {
    par_of <- tax[[up]][match(g$group, tax[[rank]])]
    pa <- unique(stats::na.omit(par_of[!inbb]))
    pall <- unique(stats::na.omit(par_of))
    parents <- list(rank = up, n_added = length(pa), n_all = length(pall),
                    n_with_backbone = sum(pa %in% par_of[inbb]))
  }
  own <- p$group_rank == rank & !is.na(p$group_rank)
  otus <- data.frame(category = c(paste0("in backbone ", plural_rank(rank)), paste0("in added ", plural_rank(rank)),
                                  paste0("without ", rank)),
                     n = c(sum(own & grepl("^backbone", p$route)), sum(own & !grepl("^backbone", p$route)),
                           sum(!own)))
  otus$percent <- pct(otus$n, nrow(p))
  list(rank = rank, n_taxa = nrow(g), taxa = taxa, added_route = added_route,
       parents = parents, otus = otus)
}

plural_rank <- function(r) {
  pl <- c(genus = "genera", family = "families", order = "orders", class = "classes",
          phylum = "phyla", kingdom = "kingdoms", domain = "domains")
  ifelse(r %in% names(pl), pl[r], paste0(r, "s"))
}
