#' k-mer profiles, similarity and distance
#'
#' Counts all k-mers per sequence and compares the count vectors by cosine
#' similarity. This replaces `kmer_sim()` from the original scripts, which
#' compared the distribution of count values rather than the k-mers.
#'
#' @param x,y `DNAStringSet`s.
#' @param k k-mer length.
#' @return `kmer_similarity()`: matrix of cosine similarities (rows `x`,
#'   columns `y`). `kmer_distance()`: matrix `1 - similarity` among `x`.
#' @export
kmer_similarity <- function(x, y = x, k = 6) {
  px <- kmer_profile(x, k)
  py <- if (identical(x, y)) px else kmer_profile(y, k)
  s <- tcrossprod(px, py)
  dimnames(s) <- list(names(x), names(y))
  s
}

#' @rdname kmer_similarity
#' @export
kmer_distance <- function(x, k = 6) {
  d <- 1 - kmer_similarity(x, x, k)
  d[d < 0] <- 0
  diag(d) <- 0
  d
}

kmer_profile <- function(x, k) {
  m <- Biostrings::oligonucleotideFrequency(x, width = k)
  m <- m / sqrt(rowSums(m^2))
  m[!is.finite(m)] <- 0
  m
}

# per clade: each query's best similarity to an OTU of the clade, averaged
# over queries; candidates are processed in chunks to keep memory low
clade_scores <- function(q, cand, clade, k = 6, chunk = 2000) {
  colMeans(clade_best(q, cand, clade, k = k, chunk = chunk))
}

# matrix queries x clades: each query's best similarity to an OTU of the clade
clade_best <- function(q, cand, clade, k = 6, chunk = 2000) {
  pq <- kmer_profile(q, k)
  ucl <- unique(clade)
  best <- matrix(-Inf, length(q), length(ucl), dimnames = list(NULL, ucl))
  for (st in seq(1, length(cand), by = chunk)) {
    j <- st:min(st + chunk - 1, length(cand))
    s <- tcrossprod(pq, kmer_profile(cand[j], k))
    for (c in unique(clade[j])) {
      jj <- which(clade[j] == c)
      m <- if (length(jj) == 1) s[, jj] else apply(s[, jj, drop = FALSE], 1, max)
      best[, c] <- pmax(best[, c], m)
    }
  }
  best
}
