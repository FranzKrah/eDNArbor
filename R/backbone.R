#' Split backbone labels into taxon names
#'
#' Default label parser. Handles plain names (`Mortierella`), rank-prefixed
#' names (`G_Mortierella`, `F_Mortierellaceae`, `g__Bacillus`), and GTDB-style
#' internal labels that combine support and several ranks
#' (`'100.0:f__Moraxellaceae; g__Psychrobacter'`).
#'
#' @param x Character vector of tip or node labels.
#' @param strip_suffix Remove GTDB placeholder suffixes such as `_A` in
#'   `Bacillus_A`.
#' @return A list with one character vector of taxon names per label.
#' @export
#' @examples
#' parse_labels(c("G_Mortierella", "'100.0-f_Moraxellaceae; g_Psychrobacter_A'"))
parse_labels <- function(x, strip_suffix = TRUE) {
  x[is.na(x)] <- ""
  x <- gsub("['\"]", "", x)
  # one entry per label part, cleaned in a vectorised way
  parts <- strsplit(x, "[;:|]")
  n <- lengths(parts)
  p <- trimws(unlist(parts, use.names = FALSE))
  p <- sub("^[0-9.]+-?", "", p)            # support values
  p <- sub("^[A-Za-z]{1,2}_{1,2}", "", p)  # rank prefixes
  if (strip_suffix) p <- sub("_[A-Z][0-9]*$", "", p)
  p <- trimws(p)
  out <- split(p, factor(rep(seq_along(x), n), levels = seq_along(x)))
  out <- lapply(out, function(v) unique(v[nzchar(v)]))
  unname(out)
}

#' Prepare a backbone phylogeny
#'
#' Reads (if needed) and checks the user's backbone tree and builds a lookup
#' from taxon names to tips and internal nodes. Taxa can appear as tip labels
#' (a genus-level backbone such as Tedersoo et al.), as internal node labels
#' (GTDB, where tips are genomes), or both.
#'
#' @param tree A `phylo` object or a path to a Newick file.
#' @param label_parser Function turning a character vector of labels into a
#'   list of taxon-name vectors; see [parse_labels()].
#' @param outgroup Optional taxon names to root the backbone on, e.g.
#'   `c("Ephemeroptera", "Odonata")` for insects. Names are looked up among
#'   the tip and node labels; names not found there (e.g. orders in a
#'   genus-level backbone) are resolved through `tax` to their genera or
#'   families in the backbone. The outgroup's tips must form one clade on the
#'   unrooted tree.
#' @param tax OTU taxonomy, only needed to resolve `outgroup` names that are
#'   not labels of the backbone.
#' @return An object of class `edna_backbone`: a list with the tree and a
#'   data frame `lookup` (columns `name`, `node`, `is_tip`).
#' @export
prepare_backbone <- function(tree, label_parser = parse_labels, outgroup = NULL, tax = NULL) {
  if (is.character(tree)) tree <- ape::read.tree(tree)
  if (!inherits(tree, "phylo")) stop("'tree' must be a phylo object or a Newick file.")
  if (is.null(tree$node.label)) tree$node.label <- rep("", tree$Nnode)
  if (is.null(tree$edge.length)) tree <- ape::compute.brlen(tree)
  if (!is.null(outgroup)) {
    tree <- root_on_outgroup(tree, outgroup, tax, label_parser)
  } else if (!ape::is.rooted(tree)) {
    warning("Backbone is unrooted; it is used as rooted at its first node. ",
            "Use 'outgroup' to root it.")
  }
  structure(list(tree = tree, lookup = label_lookup(tree, label_parser),
                 label_parser = label_parser),
            class = "edna_backbone")
}

label_lookup <- function(tree, label_parser = parse_labels) {
  labs <- c(tree$tip.label, tree$node.label)
  nm <- label_parser(labs)
  n <- lengths(nm)
  data.frame(name = unlist(nm, use.names = FALSE),
             node = rep(seq_along(labs), n),
             is_tip = rep(seq_along(labs) <= ape::Ntip(tree), n),
             stringsAsFactors = FALSE)
}

#' @export
print.edna_backbone <- function(x, ...) {
  cat("Backbone with", ape::Ntip(x$tree), "tips and", x$tree$Nnode,
      "internal nodes;", length(unique(x$lookup$name)), "distinct taxon names.\n")
  invisible(x)
}

# root a backbone on the tips of the outgroup taxa
root_on_outgroup <- function(tree, outgroup, tax = NULL, label_parser = parse_labels) {
  lk <- label_lookup(tree, label_parser)
  names_bb <- outgroup[outgroup %in% lk$name]
  miss <- setdiff(outgroup, names_bb)
  if (length(miss) && !is.null(tax)) {
    tx <- as.matrix(tax[, setdiff(names(tax), "OTU"), drop = FALSE])
    for (m in miss) {
      hit <- intersect(unique(stats::na.omit(as.vector(tx[rowSums(tx == m, na.rm = TRUE) > 0, ,
                                                           drop = FALSE]))), lk$name)
      if (length(hit)) { names_bb <- c(names_bb, hit); miss <- setdiff(miss, m) }
    }
  }
  if (length(miss)) warning("Outgroup taxa not found in the backbone: ", paste(miss, collapse = ", "))
  nodes <- unique(lk$node[lk$name %in% names_bb])
  if (!length(nodes)) stop("None of the outgroup taxa was found in the backbone.")
  nt <- ape::Ntip(tree)
  tips <- unique(unlist(lapply(nodes, function(nd)
    if (nd <= nt) nd else ape::extract.clade(tree, nd)$tip.label)))
  tips <- if (is.character(tips)) match(tips, tree$tip.label) else tips
  tips <- unique(c(tips[!is.na(tips)], nodes[nodes <= nt]))
  if (length(tips) >= nt) stop("The outgroup contains all tips of the backbone.")
  if (!ape::is.monophyletic(ape::unroot(tree), tips, reroot = TRUE))
    stop("The outgroup taxa do not form one clade in the backbone; choose other outgroup taxa.")
  ape::root(tree, outgroup = tips, resolve.root = TRUE, edgelabel = TRUE)
}
