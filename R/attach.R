# attach a rooted subtree (or a single tip label) next to `target`.
# Normally a new node is inserted halfway along the stem of `target`. If the
# parent of `target` is such a node already (all its other children contain
# only OTUs attached earlier, none of `anchored`), the new item joins that
# node as a polytomy instead of forming a ladder.
# The subtree is rescaled so its tips end at the depth of the target's tips.
attach_subtree <- function(tree, st, target, crown_fraction = 0.5, anchored = NULL) {
  shared <- attachment_parent(tree, target, anchored)
  if (!is.na(shared)) {
    where <- shared; position <- 0
    avail <- subtree_height(tree, shared)
  } else {
    el <- tree$edge.length[tree$edge[, 2] == target]
    where <- target; position <- el / 2
    avail <- subtree_height(tree, target) + el / 2
  }
  if (is.character(st))
    return(bind_tip(tree, st, where = where, position = position, edge.length = avail))
  sh <- max(ape::node.depth.edgelength(st))
  new_h <- crown_fraction * avail
  st$edge.length <- if (sh > 0) st$edge.length * new_h / sh else rep(new_h, length(st$edge.length))
  st$root.edge <- avail - new_h
  ape::bind.tree(tree, st, where = where, position = position)
}

attachment_parent <- function(tree, target, anchored) {
  if (is.null(anchored)) return(NA_integer_)
  nt <- ape::Ntip(tree)
  p <- tree$edge[tree$edge[, 2] == target, 1]
  if (!length(p) || p == nt + 1) return(NA_integer_)
  sib <- setdiff(tree$edge[tree$edge[, 1] == p, 2], target)
  for (s in sib) {
    tips <- if (s <= nt) s else descendant_tips(tree, s)
    if (any(tree$tip.label[tips] %in% anchored)) return(NA_integer_)
  }
  p
}

# add one tip; same result as phytools::bind.tip() but without its
# write/read round trip, which is very slow on large trees
bind_tip <- function(tree, label, where, position = 0, edge.length = 0) {
  y <- structure(list(edge = matrix(c(2L, 1L), 1, 2), tip.label = label, Nnode = 1L,
                      edge.length = edge.length), class = "phylo")
  ape::bind.tree(tree, y, where = where, position = position)
}
