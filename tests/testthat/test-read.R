test_that("SINTAX taxonomy is parsed by rank prefix", {
  tax <- read_taxonomy(ex("its_example.tax"))
  expect_true(all(c("OTU", "phylum", "order", "family", "genus") %in% names(tax)))
  expect_false(any(grepl("^[a-z]:", unlist(tax[-1])), na.rm = TRUE))
  expect_false(any(grepl("Incertae_sedis", unlist(tax[-1])), na.rm = TRUE))
  expect_equal(anyDuplicated(tax$OTU), 0)
})

test_that("taxonomy data frames are cleaned too", {
  tax <- read_taxonomy(data = data.frame(OTU = c("a", "b"), genus = c("g__Bacillus", "unidentified")))
  expect_equal(tax$genus, c("Bacillus", NA))
})

test_that("sequences are read with clean names", {
  s <- read_otu_seqs(ex("its_example.fasta"))
  expect_s4_class(s, "DNAStringSet")
  expect_true(all(grepl("^OTU", names(s))))
})

test_that("backbone labels are split into taxon names", {
  p <- parse_labels(c("G_Mortierella", "'100.0:f__Moraxellaceae; g__Psychrobacter_A'", "100.0", NA))
  expect_equal(p[[1]], "Mortierella")
  expect_equal(p[[2]], c("Moraxellaceae", "Psychrobacter"))
  expect_length(p[[3]], 0)
  expect_length(p[[4]], 0)
})

test_that("CSV, semicolon and tab tables with a header are detected", {
  rows <- list(c("OTU", "kingdom", "phylum", "class", "order", "family", "genus", "species"),
               c("a1", "Eukaryota", "Arthropoda", "Insecta", "Coleoptera", "NA", "NA", "NA"),
               c("a2", "Eukaryota", "Arthropoda", "Insecta", "Diptera", "Heleomyzidae", "Suillia", "Suillia_quinquepunctata"))
  for (sep in c(",", ";", "\t")) {
    f <- tempfile(fileext = ".csv")
    q <- function(x) if (sep == ",") paste0('"', x, '"') else x
    writeLines(vapply(rows, function(r) paste(ifelse(r == "NA", "NA", q(r)), collapse = sep), ""), f)
    tax <- read_taxonomy(f)
    expect_equal(tax$OTU, c("a1", "a2"))
    expect_equal(tax$genus, c(NA, "Suillia"))
    expect_true(is.na(tax$family[1]))
    expect_true(all(c("order", "species") %in% names(tax)))
  }
})

test_that("SINTAX files are still detected", {
  tax <- read_taxonomy(ex("16s_example.tax"))
  expect_false(any(grepl(",", tax$OTU)))
  expect_true("genus" %in% names(tax))
})

test_that("read_taxonomy keeps only rank columns and can use suffixed ones", {
  f <- tempfile(fileext = ".tsv")
  writeLines(c("OTU_ID\tstrand\tkingdom\tgenus\tgenus_boot\tkingdom_80\tgenus_80",
               "a\t+\tFungi\tMortierella\t0.9\tFungi\tMortierella",
               "b\t+\tFungi\tPorpidia\t0.01\tFungi\tNA"), f)
  expect_message(t1 <- read_taxonomy(f), "not ranks")
  expect_equal(names(t1), c("OTU", "kingdom", "genus"))
  t2 <- suppressMessages(read_taxonomy(f, rank_suffix = "_80"))
  expect_equal(names(t2), c("OTU", "kingdom", "genus"))
  expect_equal(t2$genus, c("Mortierella", NA))
})
