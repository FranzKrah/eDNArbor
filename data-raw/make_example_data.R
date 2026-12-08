## Build the small example data in inst/extdata from the full ITS and 16S data
## (back2seq_beta4_joerg). Run from the package root with devtools::load_all().
devtools::load_all()
src <- Sys.getenv("EDNARBOR_SRC", "~/work/papers/phylo4eco/back2seq_beta4_joerg")
out <- "inst/extdata"
set.seed(42)

pick_otus <- function(tax, orders, n_per_order = 25) {
  unlist(lapply(orders, function(o) {
    t <- tax[!is.na(tax$order) & tax$order == o, ]
    # favour genera with several OTUs, keep some without genus
    g <- t[!is.na(t$genus), ]
    big <- names(sort(table(g$genus), decreasing = TRUE))[1:3]
    keep <- c(utils::head(g$OTU[g$genus %in% big], n_per_order - 8),
              utils::head(g$OTU[!g$genus %in% big], 5),
              utils::head(t$OTU[is.na(t$genus)], 3))
    unique(keep)
  }))
}

write_subset <- function(prefix, tax_file, fasta_file, otus) {
  lines <- readLines(tax_file)
  writeLines(lines[sub("\t.*$", "", lines) %in% otus], file.path(out, paste0(prefix, "_example.tax")))
  s <- read_otu_seqs(fasta_file)
  Biostrings::writeXStringSet(s[names(s) %in% otus], file.path(out, paste0(prefix, "_example.fasta")))
}

# reduce a backbone to the clades of the chosen orders, at most `n` tips per
# labelled clade, so the example stays small but keeps its node labels
prune_backbone <- function(tree, keep_names, n = 3) {
  lk <- label_lookup(tree)
  nodes <- unique(lk$node[lk$name %in% keep_names])
  keep <- unique(unlist(lapply(nodes, function(nd)
    if (nd <= ape::Ntip(tree)) nd else utils::head(descendant_tips(tree, nd), n))))
  ape::keep.tip(tree, tree$tip.label[keep])
}

## ITS -----------------------------------------------------------------------
tax <- read_taxonomy(file.path(src, "ITS/OTUs_final.tax"))
otus <- pick_otus(tax, c("Mortierellales", "Helotiales", "Agaricales", "Hypocreales"))
write_subset("its", file.path(src, "ITS/OTUs_final.tax"), file.path(src, "ITS/OTUs_final.fasta"), otus)
tr <- ape::read.tree(file.path(src, "Fungi_Tedbackbone_project_beta4joerg.tre"))
sub <- tax[tax$OTU %in% otus, ]
bb <- prune_backbone(tr, unique(c(sub$genus, sub$family, sub$order, "Pezizales", "Tremellales")), n = 4)
# leave out two genera so the example shows attachment at family level
gone <- utils::head(setdiff(intersect(sub$genus, bb$tip.label), NA), 2)
bb <- ape::drop.tip(bb, gone)
ape::write.tree(bb, file.path(out, "its_backbone.tre"))

## 16S -----------------------------------------------------------------------
tax <- read_taxonomy(file.path(src, "16S/OTUs_final.tax"))
otus <- pick_otus(tax, c("Pseudomonadales", "Enterobacterales", "Bacillales"))
write_subset("16s", file.path(src, "16S/OTUs_final.tax"), file.path(src, "16S/OTUs_final.fasta"), otus)
tr <- ape::read.tree(file.path(src, "Bacteria_GTDB_backbone_project_beta4joerg.tre"))
sub <- tax[tax$OTU %in% otus, ]
bb <- prune_backbone(tr, unique(c(sub$genus, sub$family, "Burkholderiales")), n = 2)
ape::write.tree(bb, file.path(out, "16s_backbone.tre"))

message("Example files: ", paste(list.files(out), collapse = ", "))
