#' Build a guide tree at genus or family level
#'
#' Reduces the backbone to one tip per group of OTUs (see [make_groups()]):
#' one per genus (or family) and, for OTUs without a genus, one per family,
#' order and so on. Tips of groups at `rank` are named by the taxon, tips of
#' higher groups `"<rank>:<taxon>"`.
#'
#' A group at `rank` that is in the backbone keeps its place. Taxa present in the backbone as a tip keep that tip; taxa
#' present as a labelled clade (e.g. GTDB genus nodes) are collapsed to one
#' tip. Taxa without a label of their own are represented by the most recent
#' common ancestor of their lower-rank taxa found in the backbone (e.g. a
#' family by its genera). Taxa missing from the backbone are attached, as a polytomy, to the
#' node (or as sister to the tip) of their lowest higher rank that is present,
#' trying the ranks in `attach_at` in order. A higher group (e.g. OTUs with
#' a family but no genus) is attached the same way, starting at its own rank:
#' if its family is in the backbone it joins the family's node, otherwise its
#' order's, and so on. Groups that cannot be attached get the status
#' `not_in_backbone` and are placed by similarity later
#' ([place_by_similarity()]).
#'
#' @param backbone An `edna_backbone` from [prepare_backbone()], or a `phylo`.
#' @param tax OTU taxonomy from [read_taxonomy()].
#' @param rank Grafting rank, `"genus"` or `"family"` (any rank column of
#'   `tax` works).
#' @param groups OTU groups from [make_groups()]; computed from `tax` if
#'   `NULL`.
#' @param attach_at Ranks tried, in order, to attach taxa missing from the
#'   backbone for groups at `rank`. Defaults to all ranks above `rank`,
#'   nearest first.
#' @param mrca_attach If a higher taxon (e.g. the order) has no label in the
#'   backbone, use the MRCA of the backbone taxa that belong to it according
#'   to `tax` as the attachment point (status `attached_<rank>_mrca`).
#' @param mrca_min_purity Such an MRCA is only used if at least this share of
#'   the taxonomy names found below it belong to the higher taxon, and it is
#'   not the root; otherwise the next rank is tried. Guards against
#'   non-monophyletic orders swallowing much of the tree.
#' @param check_ranks Guard against homonyms: a taxon matched by name in the
#'   backbone is accepted only if it lies inside the group's taxa at these
#'   ranks, wherever they are labelled nodes of the backbone (e.g. Tedersoo's
#'   `P_`/`C_` labels). Otherwise the match is rejected (see `note` in the
#'   log) and the group is treated as missing from the backbone. `NULL`
#'   switches the check off.
#' @param resolve_polytomies Resolve polytomies at random with
#'   [ape::multi2di()].
#' @param brlen `"grafen"` replaces branch lengths with Grafen's
#'   ([ape::compute.brlen()], as in the original scripts); `"keep"` keeps the
#'   backbone's own lengths.
#' @param grafen_power Exponent for Grafen's branch lengths
#'   ([ape::compute.brlen()] `power`). Values below 1 push internal nodes
#'   towards the root, so the edges leading to genus/family tips get longer
#'   and leave more room for the subtrees.
#' @param seed Optional random seed for the polytomy resolution.
#' @return An object of class `edna_guide`: a list with `tree` (tips named by
#'   taxon), `log` (one row per taxon: how it entered the guide tree) and
#'   `rank`.
#' @export
build_guide_tree <- function(backbone, tax, rank = c("genus", "family"),
                             groups = NULL, attach_at = NULL, mrca_attach = TRUE,
                             mrca_min_purity = 0.9, check_ranks = c("phylum", "class"),
                             resolve_polytomies = TRUE,
                             brlen = c("grafen", "keep"), grafen_power = 1, seed = NULL) {
  if (is.character(backbone) || inherits(backbone, "phylo")) backbone <- prepare_backbone(backbone)
  rank <- rank[1]
  brlen <- match.arg(brlen)
  ranks <- setdiff(names(tax), "OTU")
  if (!rank %in% ranks) stop("Rank '", rank, "' is not a column of the taxonomy.")
  if (is.null(attach_at)) attach_at <- rev(ranks[seq_len(match(rank, ranks) - 1)])

  tree <- backbone$tree
  lk <- backbone$lookup
  nt <- ape::Ntip(tree)
  orig_labels <- tree$tip.label
  tree$tip.label <- paste0(".t", seq_len(nt))          # unique ids while pruning

  # placement units: OTUs grouped by their lowest known rank (see make_groups)
  if (is.null(groups)) groups <- make_groups(tax, rank)
  if (is.null(groups$single)) groups$single <- groups$group_rank == "none"
  tg <- unique(groups[, c("group", "group_rank", "group_taxon", "single")])
  tg <- tg[order(tg$group), ]
  targets <- tg$group
  members <- split(groups$OTU, groups$group)
  at_rank <- tg$group_rank == rank
  hit <- ifelse(at_rank, lk$node[match(tg$group_taxon, lk$name)], NA_integer_)
  first_tip <- first_descendant_tip(tree)

  # homonyms: a name match counts only if it lies inside the group's higher
  # taxa (check_ranks) wherever these are labelled nodes of the backbone
  rejected <- rep(NA_character_, length(targets))
  chk <- intersect(check_ranks, ranks)
  if (length(chk) && any(!is.na(hit))) {
    iv0 <- tip_intervals(tree)
    inside <- function(nd, r, v) {
      h <- lk$node[lk$name == v & !lk$is_tip]
      !length(h) || any(iv0$lo[h] <= iv0$lo[nd] & iv0$hi[h] >= iv0$hi[nd])
    }
    for (i in which(!is.na(hit))) {
      info <- tax[tax$OTU %in% members[[targets[i]]], chk, drop = FALSE]
      want <- vapply(chk, function(r) {
        v <- stats::na.omit(info[[r]]); if (length(v)) names(sort(table(v), decreasing = TRUE))[1] else NA_character_
      }, "")
      cand <- lk$node[lk$name == tg$group_taxon[i]]
      ok <- vapply(cand, function(nd) all(vapply(seq_along(chk), function(k)
        is.na(want[k]) || inside(nd, chk[k], want[k]), NA)), NA)
      if (any(ok)) {
        hit[i] <- cand[which(ok)[1]]
      } else {
        bad <- chk[vapply(seq_along(chk), function(k) !is.na(want[k]) && !inside(cand[1], chk[k], want[k]), NA)]
        rejected[i] <- paste0("name match outside its ", bad[1], " ", want[[bad[1]]])
        hit[i] <- NA
      }
    }
  }

  # taxa without a label of their own: MRCA of their lower-rank taxa in the backbone
  via_mrca <- rep(FALSE, length(targets))
  lower <- ranks[seq_along(ranks) > match(rank, ranks)]
  for (i in which(is.na(hit) & at_rank)) {
    rows <- tax$OTU %in% members[[targets[i]]]
    nms <- unique(stats::na.omit(unlist(tax[rows, lower, drop = FALSE])))
    nd <- unique(stats::na.omit(lk$node[match(nms, lk$name)]))
    if (length(nd) == 1) {
      hit[i] <- nd
    } else if (length(nd) > 1) {
      hit[i] <- mrca_nodes(tree, nd, first_tip)
    }
    via_mrca[i] <- !is.na(hit[i])
  }

  log <- data.frame(taxon = targets, rank = tg$group_rank, status = NA_character_,
                    attached_rank = NA_character_, attached_to = NA_character_,
                    note = rejected, stringsAsFactors = FALSE)
  rep_tip <- rep(NA_integer_, length(targets))
  used <- integer(0)

  # 1. taxa present in the backbone -------------------------------------------
  for (i in which(!is.na(hit))) {
    nd <- hit[i]
    if (nd <= nt) {
      cand <- nd
    } else {
      cand <- first_tip[c(nd, child_nodes(tree, nd))]
      cand <- setdiff(cand, used)
      if (!length(cand)) cand <- setdiff(descendant_tips(tree, nd), used)
    }
    cand <- setdiff(cand, used)
    if (length(cand)) {
      rep_tip[i] <- cand[1]
      used <- c(used, cand[1])
      log$status[i] <- if (via_mrca[i]) "backbone_lower_taxa" else
        if (nd <= nt) "backbone_tip" else "backbone_clade"
    } else {
      hit[i] <- NA   # shares its node with another taxon: attach as sister below
    }
  }

  # 2. where to attach the missing taxa ---------------------------------------
  att_node <- rep(NA_integer_, length(targets))
  if (mrca_attach) {
    # every taxonomy name (at any rank below the highest) found in the backbone,
    # with the tip interval of its node, to find MRCAs and check their purity
    iv <- tip_intervals(tree)
    low_ranks <- ranks[-1]
    found <- unique(do.call(rbind, lapply(low_ranks, function(lr) {
      v <- unique(stats::na.omit(tax[[lr]]))
      nd <- lk$node[match(v, lk$name)]
      if (!any(!is.na(nd))) return(NULL)
      data.frame(name = v[!is.na(nd)], rank = lr, node = nd[!is.na(nd)], stringsAsFactors = FALSE)
    })))
    # higher taxa of each found name (first matching taxonomy row)
    hi_tab <- tax[0, ranks, drop = FALSE]
    if (!is.null(found) && nrow(found)) {
      rr <- vapply(seq_len(nrow(found)), function(f) match(found$name[f], tax[[found$rank[f]]]), 0L)
      hi_tab <- tax[rr, ranks, drop = FALSE]
    }
    mrca_of_higher <- function(up, r) {
      if (is.null(found) || !nrow(found)) return(NA_integer_)
      lower <- match(found$rank, ranks) > match(r, ranks)
      own <- lower & !is.na(hi_tab[[r]]) & hi_tab[[r]] == up
      if (!any(own)) return(NA_integer_)
      nds <- unique(found$node[own])
      m <- mrca_nodes(tree, nds, first_tip)
      # purity: share of the found lower taxa under a node that belong to `up`
      known <- lower & !is.na(hi_tab[[r]])
      purity <- function(nd) {
        under <- known & iv$lo[found$node] >= iv$lo[nd] & iv$hi[found$node] <= iv$hi[nd]
        pur <- if (any(under)) mean(hi_tab[[r]][under] == up) else 0
        c(pur = pur, n_own = sum(under & hi_tab[[r]] == up))
      }
      pm <- purity(m)
      if (m != nt + 1 && pm[["pur"]] >= mrca_min_purity) return(m)
      # `up` is split up in the backbone: use its largest pure clade instead,
      # if that holds at least two of its taxa
      best <- NA_integer_; best_n <- 1
      for (nd in nds) {
        a <- nd
        repeat {
          pa <- parent[a]
          if (is.na(pa) || pa == nt + 1) break
          pp <- purity(pa)
          if (pp[["pur"]] < mrca_min_purity) break
          a <- pa
        }
        if (a > nt) {
          na <- purity(a)[["n_own"]]
          if (na > best_n) { best <- a; best_n <- na }
        }
      }
      if (!is.na(best)) attr(best, "clade") <- TRUE
      best
    }
    parent <- rep(NA_integer_, nt + tree$Nnode)
    parent[tree$edge[, 2]] <- tree$edge[, 1]
  }
  for (i in which(is.na(hit))) {
    rows <- tax$OTU %in% members[[targets[i]]]
    g_r <- tg$group_rank[i]
    # a group at `rank` that is not in the backbone starts at the next rank up;
    # a higher group (e.g. OTUs with a family but no genus) at its own rank
    ar <- if (g_r == rank) attach_at else if (g_r %in% ranks) rev(ranks[seq_len(match(g_r, ranks))]) else character(0)
    if (isTRUE(tg$single[i])) ar <- character(0)   # placed one by one by similarity
    ar <- setdiff(ar, c("kingdom", "domain", "superkingdom", "realm"))   # too broad to attach to
    for (r in ar) {
      up <- tax[[r]][rows]
      up <- up[!is.na(up)]
      if (!length(up)) next
      up <- names(sort(table(up), decreasing = TRUE))[1]
      nd <- lk$node[match(up, lk$name)]
      if (is.na(nd)) {
        # the higher taxon may itself be a target present in the tree
        j <- which(tg$group_rank == r & tg$group_taxon == up & !is.na(rep_tip))[1]
        if (!is.na(j)) nd <- rep_tip[j]
      }
      how <- paste0("attached_", r)
      if (is.na(nd) && mrca_attach) {
        # no label: MRCA of the backbone taxa that belong to `up` (by the taxonomy)
        nd <- mrca_of_higher(up, r)
        how <- paste0("attached_", r, if (isTRUE(attr(nd, "clade"))) "_clade" else "_mrca")
        nd <- as.vector(nd)
      }
      if (!is.na(nd) && nd == nt + 1) nd <- NA   # the root is no attachment point
      if (!is.na(nd)) {
        att_node[i] <- nd
        log$attached_rank[i] <- r
        log$attached_to[i] <- up
        log$status[i] <- how
        break
      }
    }
    if (is.na(att_node[i])) log$status[i] <- "not_in_backbone"
  }

  # 3. prune to a skeleton: representatives + one tip per child of each attach node
  helpers <- list()
  for (nd in unique(stats::na.omit(att_node))) {
    helpers[[as.character(nd)]] <- if (nd <= nt) nd else unique(first_tip[child_nodes(tree, nd)])
  }
  keep <- unique(c(stats::na.omit(rep_tip), unlist(helpers)))
  # all kept tips below each attach node: their MRCA is that node, also after
  # random resolution of polytomies
  span <- lapply(helpers, function(h) {
    if (length(h) == 1) return(h)
    nd <- ape::getMRCA(tree, h)
    intersect(keep, descendant_tips(tree, nd))
  })
  if (!length(keep)) stop("No taxon of rank '", rank, "' could be matched to the backbone.")
  tree <- ape::drop.tip(tree, setdiff(seq_len(nt), keep), collapse.singles = TRUE)
  ok <- !is.na(rep_tip)
  tree$tip.label[match(paste0(".t", rep_tip[ok]), tree$tip.label)] <- targets[ok]

  # backbone polytomies are resolved before attaching, so that the groups
  # attached to one node stay a polytomy
  if (resolve_polytomies) {
    if (!is.null(seed)) set.seed(seed)
    tree <- ape::multi2di(tree, random = TRUE)
  }

  # 4. attach missing taxa -----------------------------------------------------
  for (nd in unique(stats::na.omit(att_node))) {
    new <- targets[which(att_node == nd)]
    h <- paste0(".t", span[[as.character(nd)]])
    h <- ifelse(h %in% tree$tip.label, h, targets[match(as.integer(sub(".t", "", h, fixed = TRUE)), rep_tip)])
    for (k in seq_along(new)) {
      if (length(h) == 1 && k == 1) {
        # sister to a single tip
        tp <- match(h, tree$tip.label)
        el <- tree$edge.length[tree$edge[, 2] == tp]
        tree <- bind_tip(tree, new[k], where = tp, position = el / 2, edge.length = el / 2)
        h <- c(h, new[k])
      } else {
        mr <- ape::getMRCA(tree, h)
        tree <- bind_tip(tree, new[k], where = mr, edge.length = subtree_height(tree, mr))
      }
    }
  }
  tree <- ape::drop.tip(tree, grep("^\\.t[0-9]+$", tree$tip.label), collapse.singles = TRUE)

  # 5. finish ----------------------------------------------------------------
  tree <- set_guide_brlen(tree, brlen, grafen_power)

  log <- log[order(log$status, log$taxon), ]
  rownames(log) <- NULL
  structure(list(tree = tree, log = log, rank = rank, brlen = brlen,
                 grafen_power = grafen_power), class = "edna_guide")
}

#' @export
print.edna_guide <- function(x, ...) {
  cat("Guide tree at", x$rank, "level:", ape::Ntip(x$tree), "tips\n")
  print(table(x$log$status))
  invisible(x)
}

# helpers ----------------------------------------------------------------------

set_guide_brlen <- function(tree, brlen = "grafen", grafen_power = 1) {
  if (brlen == "grafen") {
    tree <- ape::compute.brlen(tree, power = grafen_power)
  } else {
    ok <- !is.na(tree$edge.length) & tree$edge.length > 0
    tree$edge.length[!ok] <- if (any(ok)) min(tree$edge.length[ok]) / 10 else 1e-6
  }
  tree
}

first_descendant_tip <- function(tree) {
  nt <- ape::Ntip(tree)
  ft <- c(seq_len(nt), rep(NA_integer_, tree$Nnode))
  po <- ape::reorder.phylo(tree, "postorder")$edge
  for (i in seq_len(nrow(po))) {
    p <- po[i, 1]
    if (is.na(ft[p])) ft[p] <- ft[po[i, 2]]
  }
  ft
}

# for each node, the interval of its descendant tips in cladewise tip order
tip_intervals <- function(tree) {
  nt <- ape::Ntip(tree)
  cw <- ape::reorder.phylo(tree, "cladewise")$edge[, 2]
  pos <- integer(nt); pos[cw[cw <= nt]] <- seq_len(nt)
  lo <- c(pos, rep(NA_integer_, tree$Nnode)); hi <- lo
  po <- ape::reorder.phylo(tree, "postorder")$edge
  for (i in seq_len(nrow(po))) {
    p <- po[i, 1]; ch <- po[i, 2]
    lo[p] <- min(lo[p], lo[ch], na.rm = TRUE); hi[p] <- max(hi[p], hi[ch], na.rm = TRUE)
  }
  list(lo = lo, hi = hi)
}

child_nodes <- function(tree, node) tree$edge[tree$edge[, 1] == node, 2]

descendant_tips <- function(tree, node) {
  nt <- ape::Ntip(tree)
  out <- integer(0)
  todo <- node
  while (length(todo)) {
    ch <- tree$edge[tree$edge[, 1] %in% todo, 2]
    out <- c(out, ch[ch <= nt])
    todo <- ch[ch > nt]
  }
  out
}

subtree_height <- function(tree, node) {
  if (node <= ape::Ntip(tree)) return(0)
  d <- ape::node.depth.edgelength(tree)
  tips <- descendant_tips(tree, node)
  max(d[tips]) - d[node]
}

# MRCA of a set of nodes (tips or internal), given each node's first tip;
# nested nodes can share their first tip, so use the second-to-first tips too
mrca_nodes <- function(tree, nds, first_tip) {
  nds <- unique(nds)
  if (length(nds) == 1) return(nds)
  nt <- ape::Ntip(tree)
  tips <- unique(unlist(lapply(nds, function(nd)
    if (nd <= nt) nd else first_tip[child_nodes(tree, nd)])))
  ape::getMRCA(tree, tips)
}
