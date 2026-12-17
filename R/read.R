#' Read and clean an OTU taxonomy
#'
#' Reads a taxonomy file or takes an existing data frame, and returns one row
#' per OTU with one column per rank. Two file formats are recognised
#' automatically: a table with a header row (CSV, semicolon- or
#' tab-separated, e.g. `OTU,kingdom,phylum,...,species`), and SINTAX output
#' (as written by USEARCH/VSEARCH). Rank prefixes (`k:`, `p:`, `g__` ...) are removed, "Incertae sedis"
#' placeholders and unidentified names become `NA`.
#'
#' @param file Path to a taxonomy file: a table with a header row and one
#'   column per rank, or a SINTAX `.tax` file (tab-separated, OTU id in the
#'   first column, the taxonomy string in column `tax_col`).
#' @param format `"auto"` (default) detects the format from the first line;
#'   `"table"` or `"sintax"` force one. In a table the OTU column is the one
#'   named `OTU` (any case, also `OTU_ID`, `#OTU ID`, `id`), otherwise the
#'   first column; rank column names are converted to lower case.
#' @param data Alternatively a data frame with a column `OTU` and one column
#'   per rank.
#' @param tax_col Column of `file` holding the taxonomy string. SINTAX writes
#'   the confidence-annotated string in column 2 and the cut-off string in
#'   column 4.
#' @param ranks Named character vector mapping the one-letter SINTAX prefixes
#'   to rank names.
#' @param na_patterns Regular expressions; names matching any of them are set
#'   to `NA`.
#' @param rank_suffix For tables with several columns per rank (e.g.
#'   `genus`, `genus_boot`, `genus_80`): the suffix of the columns to use as
#'   ranks, e.g. `"_80"` for the names that passed an 80% bootstrap cut-off.
#'   `NULL` (default) uses the plain rank columns.
#' @return A data frame with column `OTU` followed by the rank columns
#'   (domain, kingdom, phylum, class, order, family, genus, species, as far
#'   as present). Other columns (e.g. strand, accession, bootstrap values)
#'   are dropped with a message.
#' @export
#' @examples
#' tax <- read_taxonomy(system.file("extdata", "its_example.tax", package = "eDNArbor"))
#' head(tax)
read_taxonomy <- function(file = NULL, data = NULL, format = c("auto", "table", "sintax"),
                          tax_col = 4,
                          ranks = c(k = "kingdom", d = "kingdom", p = "phylum",
                                    c = "class", o = "order", f = "family",
                                    g = "genus", s = "species"),
                          na_patterns = c("Incertae_sedis", "^unidentified",
                                          "^uncultured", "^unknown", "^$"),
                          rank_suffix = NULL) {
  rank_names <- unique(unname(ranks))
  format <- match.arg(format)
  if (!is.null(file) && format != "sintax") {
    first <- readLines(file, n = 1, warn = FALSE)
    is_table <- format == "table" ||
      grepl(paste0("(^|[\"',;\t ])(", paste(c(rank_names, "domain"), collapse = "|"),
                   ")([\"',;\t ]|$)"), tolower(first))
    if (is_table) {
      data <- read_tax_table(file, first)
      file <- NULL
    }
  }
  if (!is.null(file)) {
    lines <- readLines(file, warn = FALSE)
    lines <- lines[nzchar(lines)]
    fields <- strsplit(lines, "\t", fixed = TRUE)
    otu <- vapply(fields, `[`, "", 1)
    str <- vapply(fields, function(x) if (length(x) >= tax_col) x[tax_col] else "", "")
    out <- matrix(NA_character_, nrow = length(otu), ncol = length(rank_names),
                  dimnames = list(NULL, rank_names))
    for (i in seq_along(str)) {
      if (!nzchar(str[i])) next
      parts <- strsplit(str[i], ",", fixed = TRUE)[[1]]
      pre <- sub("^([A-Za-z]+)(:|__).*$", "\\1", parts)
      val <- sub("^[A-Za-z]+(:|__)", "", parts)
      val <- sub("\\([0-9.]+\\)$", "", val)
      rk <- ranks[pre]
      ok <- !is.na(rk)
      out[i, rk[ok]] <- val[ok]
    }
    data <- data.frame(OTU = otu, out, stringsAsFactors = FALSE,
                       check.names = FALSE)
  } else if (is.null(data)) {
    stop("Supply either 'file' or 'data'.")
  }
  if (!"OTU" %in% names(data)) stop("Taxonomy needs a column named 'OTU'.")
  data <- as.data.frame(data, stringsAsFactors = FALSE)
  # keep only rank columns, in taxonomic order
  known <- c("domain", "kingdom", "phylum", "class", "order", "family", "genus", "species")
  if (!is.null(rank_suffix)) {
    cols <- paste0(known, rank_suffix)
    if (!any(cols %in% names(data)))
      stop("No columns named <rank>", rank_suffix, " in the taxonomy.")
    data <- data.frame(OTU = data$OTU, data[, cols[cols %in% names(data)], drop = FALSE],
                       stringsAsFactors = FALSE, check.names = FALSE)
    names(data) <- c("OTU", known[cols %in% cols[cols %in% names(data)]])
  }
  extra <- setdiff(names(data), c("OTU", known))
  if (length(extra)) {
    message("Ignoring columns that are not ranks: ", paste(extra, collapse = ", "))
    data <- data[, c("OTU", intersect(known, names(data))), drop = FALSE]
  }
  data <- data[, c("OTU", intersect(known, names(data))), drop = FALSE]
  rk <- setdiff(names(data), "OTU")
  for (r in rk) {
    v <- as.character(data[[r]])
    v <- sub("^[a-z]{1,2}(:|__)", "", v)
    for (p in na_patterns) v[grepl(p, v)] <- NA
    data[[r]] <- v
  }
  # drop rank columns that are completely empty (e.g. 'kingdom' when 'd:' used)
  keep <- vapply(rk, function(r) any(!is.na(data[[r]])), TRUE)
  data <- data[, c("OTU", rk[keep]), drop = FALSE]
  data <- data[!is.na(data$OTU) & !duplicated(data$OTU), , drop = FALSE]
  rownames(data) <- NULL
  data
}

read_tax_table <- function(file, first) {
  seps <- c("\t", ";", ",")
  n <- vapply(seps, function(x) lengths(regmatches(first, gregexpr(x, first))), 0)
  sep <- if (any(n > 0)) seps[which.max(n)] else ""
  d <- utils::read.table(file, header = TRUE, sep = sep, quote = "\"'",
                         na.strings = c("NA", ""), colClasses = "character",
                         check.names = FALSE, comment.char = "", strip.white = TRUE)
  nm <- names(d)
  otu <- which(tolower(gsub("[^A-Za-z]", "", nm)) %in% c("otu", "otuid", "id", "seqid", "asv", "asvid"))[1]
  if (is.na(otu)) otu <- 1
  names(d)[otu] <- "OTU"
  rk <- setdiff(seq_along(nm), otu)
  names(d)[rk] <- tolower(nm[rk])
  names(d)[names(d) == "domain"] <- "kingdom"
  d[, c(otu, rk), drop = FALSE]
}

#' Read OTU sequences
#'
#' @param fasta Path to a FASTA file, or a `DNAStringSet` / `DNAbin` object.
#' @return A named `Biostrings::DNAStringSet`, gaps removed.
#' @export
read_otu_seqs <- function(fasta) {
  if (inherits(fasta, "DNAbin")) {
    seqs <- Biostrings::DNAStringSet(vapply(as.character(fasta), paste0, "", collapse = ""))
  } else if (inherits(fasta, "DNAStringSet")) {
    seqs <- fasta
  } else {
    seqs <- Biostrings::readDNAStringSet(fasta)
  }
  names(seqs) <- sub("[ ;].*$", "", names(seqs))
  seqs <- seqs[!is.na(names(seqs)) & !duplicated(names(seqs))]
  seqs <- Biostrings::DNAStringSet(gsub("[-.]", "", as.character(seqs)))
  seqs
}
