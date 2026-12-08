#' Compare a backbone with the OTU taxonomy
#'
#' Reports how well a backbone covers the taxa in your data before you build
#' a tree: per rank, how many taxa are found as node labels and how many have
#' at least one genus in the backbone; how many OTUs have a genus in the
#' backbone; and which orders and families lack backbone genera.
#'
#' Tip labels are reduced to genus names by cleaning them with
#' [parse_labels()] (which removes rank prefixes such as `G_`) and keeping
#' the part before the first underscore (so `Genus_species` and rotl's
#' `Genus_species_ott123` become `Genus`). Node labels are cleaned with
#' [parse_labels()] as well.
#'
#' @param backbone A `phylo`, a Newick file or an `edna_backbone`.
#' @param tax OTU taxonomy from [read_taxonomy()].
#' @param ranks Ranks to report coverage for.
#' @return A list of class `edna_backbone_comparison` with elements
#'   `n_tips`, `n_node_labels`, `coverage` (matrix: taxa in the data, found as
#'   node label, with a genus in the backbone, and that as a percentage),
#'   `otu_status`, `missing_genera_by_order`,
#'   `families_without_backbone_genus` and `backbone_genera_not_in_data`.
#' @export
#' @examples
#' ex <- function(f) system.file("extdata", f, package = "eDNArbor")
#' compare_backbone(ex("its_backbone.tre"), read_taxonomy(ex("its_example.tax")))
compare_backbone <- function(backbone, tax, ranks = c("class", "order", "family", "genus")) {
  if (inherits(backbone, "edna_backbone")) backbone <- backbone$tree
  if (is.character(backbone)) backbone <- ape::read.tree(backbone)
  ranks <- intersect(ranks, names(tax))
  tips <- vapply(parse_labels(backbone$tip.label), function(x) if (length(x)) x[1] else "", "")
  bb_gen <- unique(sub("_.*$", "", tips))
  bb_nodes <- unique(unlist(parse_labels(backbone$node.label)))
  tax$gen_in_bb <- !is.na(tax$genus) & tax$genus %in% bb_gen

  cov <- t(sapply(ranks, function(r) {
    x <- tax[!is.na(tax[[r]]), ]
    t_r <- unique(x[[r]])
    via_label <- if (r == "genus") sum(t_r %in% bb_gen) else sum(t_r %in% bb_nodes)
    via_genus <- sum(tapply(x$gen_in_bb, x[[r]], any))
    c(in_tax = length(t_r), node_label = via_label, via_genus = via_genus,
      pct_via_genus = round(100 * via_genus / length(t_r), 1))
  }))

  status <- ifelse(is.na(tax$genus), "no genus",
                   ifelse(tax$gen_in_bb, "genus in backbone", "genus missing"))

  fam_hit <- tapply(tax$gen_in_bb, tax$family, any)
  fam_missing <- sort(table(tax$family[tax$family %in% names(fam_hit)[!fam_hit]]), decreasing = TRUE)

  miss <- tax[!is.na(tax$genus) & !tax$gen_in_bb, ]
  structure(list(
    n_tips = ape::Ntip(backbone), n_node_labels = length(bb_nodes),
    coverage = cov,
    otu_status = table(status),
    missing_genera_by_order = utils::head(sort(table(miss$order), decreasing = TRUE), 20),
    families_without_backbone_genus = utils::head(fam_missing, 20),
    backbone_genera_not_in_data = length(setdiff(bb_gen, tax$genus))
  ), class = "edna_backbone_comparison")
}

#' @export
print.edna_backbone_comparison <- function(x, ...) {
  cat("Backbone:", x$n_tips, "tips,", x$n_node_labels, "distinct node-label names,",
      x$backbone_genera_not_in_data, "backbone genera not in the data\n\n")
  cat("Coverage per rank:\n"); print(x$coverage)
  cat("\nOTUs:\n"); print(x$otu_status)
  if (length(x$missing_genera_by_order)) {
    cat("\nOrders with most OTUs whose genus is missing (top 20):\n"); print(x$missing_genera_by_order)
  }
  if (length(x$families_without_backbone_genus)) {
    cat("\nFamilies without any backbone genus, by OTU count (top 20):\n"); print(x$families_without_backbone_genus)
  }
  invisible(x)
}
