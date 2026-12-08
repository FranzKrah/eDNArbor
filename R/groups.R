#' Group OTUs by their lowest known rank
#'
#' The unit of placement in eDNArbor. Every OTU belongs to the group of its
#' lowest known rank at or above `rank`: its genus (in genus mode), or, if
#' the genus is unknown, its family, then order, and so on. OTUs without any
#' rank form a group of their own.
#'
#' Groups are formed only up to `max_rank` (default family). An OTU whose
#' lowest known rank is higher (e.g. known only as Diptera) forms a group of
#' its own (`single = TRUE`); such OTUs are not attached as one clade but
#' placed one by one next to their most similar clade ([place_by_similarity()]).
#' ([edna_arbor()] keeps them as one group if their taxon has no relatives in
#' the tree.)
#'
#' @param tax OTU taxonomy from [read_taxonomy()].
#' @param rank Lowest rank used, `"genus"` or `"family"`.
#' @param seqs Optional OTU sequences; if given, only OTUs with a sequence
#'   are grouped.
#' @param max_rank Highest rank at which OTUs are grouped (default
#'   `"family"`; `NULL` for no limit).
#' @return A data frame with one row per OTU: `OTU`, `group` (id: the taxon
#'   name for groups at `rank`, `"<rank>:<taxon>"` for higher groups),
#'   `group_rank`, `group_taxon` and `single` (`TRUE` for OTUs above
#'   `max_rank` or without any rank, which are placed one by one; their id is
#'   `"<rank>:<taxon>:<OTU>"`).
#' @export
#' @examples
#' tax <- data.frame(OTU = 1:3, order = "O1", family = c("F1", "F1", NA),
#'                   genus = c("G1", NA, NA))
#' make_groups(tax, "genus")
make_groups <- function(tax, rank = c("genus", "family"), seqs = NULL, max_rank = "family") {
  rank <- rank[1]
  ranks <- setdiff(names(tax), "OTU")
  if (!rank %in% ranks) stop("Rank '", rank, "' is not a column of the taxonomy.")
  up <- rev(ranks[seq_len(match(rank, ranks))])     # rank, then higher ranks
  if (!is.null(seqs)) tax <- tax[tax$OTU %in% names(seqs), , drop = FALSE]
  grank <- rep("none", nrow(tax)); gtax <- as.character(tax$OTU)
  todo <- rep(TRUE, nrow(tax))
  for (r in up) {
    ok <- todo & !is.na(tax[[r]])
    grank[ok] <- r; gtax[ok] <- tax[[r]][ok]; todo[ok] <- FALSE
  }
  id <- ifelse(grank == rank, gtax, paste0(grank, ":", gtax))
  single <- grank == "none"
  if (!is.null(max_rank) && max_rank %in% ranks) {
    above <- ranks[seq_len(match(max_rank, ranks) - 1)]
    single <- single | grank %in% above
    id[grank %in% above] <- paste0(id[grank %in% above], ":", tax$OTU[grank %in% above])
  }
  data.frame(OTU = as.character(tax$OTU), group = id, group_rank = grank, group_taxon = gtax,
             single = single, stringsAsFactors = FALSE)
}
