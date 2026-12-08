# eDNArbor

Build phylogenies for eDNA / metabarcoding communities from a backbone tree
you supply, the OTU taxonomy and the OTU sequences.

One rule places every OTU (see `vignette("methods")` for the flowchart):

1. **Groups**: each OTU belongs to the group of its lowest known rank
   (genus; without genus its family, and so on).
2. **Subtrees**: each group becomes one neighbour-joining tree of its OTU
   sequences (DECIPHER alignment or k-mer distances).
3. **Taxonomy**: the subtree replaces the group's tip in the backbone, or is
   attached at the lowest higher rank found there (family, order, class,
   phylum; node label or MRCA). Groups at the same node form a polytomy.
4. **Similarity**: groups with nothing in the backbone go next to the most
   similar clade within their order (falling back to class, phylum, all).
5. **Finish**: drop non-OTU tips, make ultrametric (`chronos`, `extend`, or none).

Every OTU's route into the tree is logged in `res$placement`; `summary(res)`
starts with the backbone coverage (genera in the backbone vs added).

## Install

```r
install.packages("BiocManager")
BiocManager::install(c("Biostrings", "DECIPHER"))
devtools::install("~/work/R/pkgs/eDNArbor")   # or open eDNArbor.Rproj and Build > Install
```

## Use

```r
library(eDNArbor)
tax  <- read_taxonomy("ITS/OTUs_final.tax")
seqs <- read_otu_seqs("ITS/OTUs_final.fasta")
res  <- edna_arbor("tedersoo_backbone.txt", tax, seqs, graft_rank = "genus", seed = 1)
summary(res)
ape::write.tree(res$tree, "fungi_tree.tre")
```

See `vignette("eDNArbor")` for the step-by-step version.
