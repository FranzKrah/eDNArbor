#' eDNArbor: community phylogenies from a backbone tree and eDNA OTU sequences
#'
#' One rule places every OTU (see `vignette("methods")`). The steps are
#' exported functions, chained by [edna_arbor()]:
#'
#' 1. [read_taxonomy()], [read_otu_seqs()], [prepare_backbone()]: read inputs.
#' 2. [make_groups()]: group OTUs by their lowest known rank.
#' 3. [build_subtrees()]: one neighbour-joining tree per group.
#' 4. [build_guide_tree()] and [graft_subtrees()]: put each group at its own
#'    taxon in the backbone, or at the lowest higher rank found there.
#' 5. [place_by_similarity()]: groups with nothing in the backbone go next to
#'    the most similar clade within their order (falling back to class).
#' 6. [finalize_tree()]: drop non-OTU tips and optionally make the tree
#'    ultrametric.
#'
#' @keywords internal
#' @importFrom stats as.dist setNames
#' @importFrom utils head
"_PACKAGE"
