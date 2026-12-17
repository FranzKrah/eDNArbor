test_that("genus guide tree keeps backbone genera and attaches missing ones", {
  g <- build_guide_tree(toy_tree(), toy_tax(), "genus", resolve_polytomies = FALSE, brlen = "keep")
  # OTU7 (order only) and OTU8 (class only) are above family: they are
  # placed one by one in the similarity step, not in the guide tree
  expect_setequal(g$tree$tip.label, c("Alpha", "Beta", "Gamma", "Eps", "Newgenus"))
  st <- setNames(g$log$status, g$log$taxon)
  expect_equal(st[["order:Ordtwo:OTU7"]], "not_in_backbone")
  expect_equal(st[["class:Classone:OTU8"]], "not_in_backbone")
  expect_equal(st[["Newgenus"]], "attached_family")
  # Newgenus sits inside its family clade with Alpha and Beta, not with Gamma
  mr <- ape::getMRCA(g$tree, c("Alpha", "Beta", "Newgenus"))
  expect_false("Gamma" %in% g$tree$tip.label[descendant_tips(g$tree, mr)])
})

test_that("family guide tree has one tip per family", {
  g <- build_guide_tree(toy_tree(), toy_tax(), "family", seed = 1)
  expect_setequal(g$tree$tip.label, c("Famone", "Famtwo", "Famthree"))
  st <- setNames(g$log$status, g$log$taxon)
  expect_equal(st[["Famone"]], "backbone_clade")
  expect_equal(st[["Famthree"]], "backbone_lower_taxa")  # via its genus Eps
  expect_true(ape::is.binary(g$tree))
})

test_that("groups attached to the same node stay a polytomy", {
  tax <- toy_tax()
  extra <- data.frame(OTU = c("x1", "x2"), tax[rep(1, 2), setdiff(names(tax), "OTU")])
  extra$genus <- c("NewA", "NewB")
  tax <- rbind(tax, extra)
  for (s in 1:3) {
    g <- build_guide_tree(toy_tree(), tax, "genus", seed = s)
    # Famone node: Alpha and Beta plus three attached genera
    kids <- g$tree$edge[g$tree$edge[, 1] == ape::getMRCA(g$tree, c("Alpha", "Newgenus", "NewA", "NewB")), 2]
    expect_equal(length(kids), 5)
  }
})

test_that("GTDB-style backbones with genome tips and labelled nodes work", {
  tr <- ape::read.tree(text = "((((GB_1:1,GB_2:1)'100.0:g__Alpha':1,RS_3:1)'f__Famone':1,(RS_4:1,RS_5:1)'99.0:f__Famtwo; g__Gamma':1)o__Ordone:1,(RS_6:1,RS_7:1)'o__Ordtwo; f__Famthree; g__Eps_A':1);")
  g <- build_guide_tree(tr, toy_tax(), "genus", resolve_polytomies = FALSE, brlen = "keep")
  expect_true(all(c("Alpha", "Gamma", "Eps", "Beta", "Newgenus") %in% g$tree$tip.label))
  expect_false(any(grepl("^(GB|RS)_|^\\.t", g$tree$tip.label)))
})

test_that("a family without its own label is found through its genera", {
  tr <- ape::read.tree(text = "(((Alpha:1,Beta:1):1,(Gamma:1,Delta:1):1)O_Ordone:1,(Eps:1,Zeta:1)O_Ordtwo:1);")
  g <- build_guide_tree(tr, toy_tax(), "family", resolve_polytomies = FALSE)
  st <- setNames(g$log$status, g$log$taxon)
  expect_equal(st[["Famone"]], "backbone_lower_taxa")
})

test_that("missing taxa attach at the MRCA of their order when the order has no label", {
  tr <- ape::read.tree(text = "((((Alpha:1,Beta:1):1,(Gamma:1,Delta:1):1):1,(Eps:1,Zeta:1):1):1,Omega:1);")
  tax <- data.frame(OTU = paste0("o", 1:6), order = c("OrdA", "OrdA", "OrdA", "OrdB", "OrdB", "OrdA"),
                    family = c("F1", "F1", "F2", "F3", "F3", "F9"),
                    genus = c("Alpha", "Beta", "Gamma", "Eps", "Zeta", "Newgen"))
  g <- build_guide_tree(tr, tax, "genus", resolve_polytomies = FALSE, brlen = "keep")
  st <- setNames(g$log$status, g$log$taxon)
  expect_equal(st[["Newgen"]], "attached_order_mrca")
  mr <- ape::getMRCA(g$tree, c("Alpha", "Beta", "Gamma", "Newgen"))
  expect_false(any(c("Eps", "Zeta") %in% g$tree$tip.label[descendant_tips(g$tree, mr)]))
  # switched off: no label anywhere, so it is not placed
  g2 <- build_guide_tree(tr, tax, "genus", mrca_attach = FALSE, resolve_polytomies = FALSE)
  expect_equal(setNames(g2$log$status, g2$log$taxon)[["Newgen"]], "not_in_backbone")
})

test_that("a non-monophyletic order is not used as MRCA", {
  # OrdA genera are spread over the whole tree, so their MRCA is the root
  tr <- ape::read.tree(text = "(((Alpha:1,Eps:1):1,(Gamma:1,Zeta:1):1):1,Omega:1);")
  tax <- data.frame(OTU = paste0("o", 1:5), order = c("OrdA", "OrdA", "OrdB", "OrdB", "OrdA"),
                    genus = c("Alpha", "Gamma", "Eps", "Zeta", "Newgen"))
  g <- build_guide_tree(tr, tax, "genus", resolve_polytomies = FALSE)
  expect_equal(setNames(g$log$status, g$log$taxon)[["Newgen"]], "not_in_backbone")
})

test_that("a missing genus goes to its family's MRCA before the order", {
  tr <- ape::read.tree(text = "((((Alpha:1,Beta:1):1,(Gamma:1,Delta:1):1):1,(Eps:1,Zeta:1):1):1,Omega:1);")
  tax <- data.frame(OTU = paste0("o", 1:5), order = "OrdA",
                    family = c("F1", "F1", "F2", "F2", "F1"),
                    genus = c("Alpha", "Beta", "Gamma", "Delta", "Newgen"))
  g <- build_guide_tree(tr, tax, "genus", resolve_polytomies = FALSE, brlen = "keep")
  expect_equal(setNames(g$log$status, g$log$taxon)[["Newgen"]], "attached_family_mrca")
  # polytomy inside the family clade: Alpha, Beta and Newgen share one parent
  p <- function(x) g$tree$edge[g$tree$edge[, 2] == match(x, g$tree$tip.label), 1]
  expect_equal(p("Newgen"), p("Alpha"))
  expect_equal(p("Newgen"), p("Beta"))
})

test_that("OTUs without genus join their family; a missing family goes to its order", {
  tr <- ape::read.tree(text = "(((Alpha:1,Beta:1)F_Fa:1,(Gamma:1,Delta:1)F_Fb:1)O_Oa:1,(Eps:1,Zeta:1)O_Ob:1);")
  tax <- data.frame(OTU = paste0("o", 1:6), order = c("Oa", "Oa", "Oa", "Oa", "Ob", "Ob"),
                    family = c("Fa", "Fa", "Fa", "Fnew", "Fb2", "Fb2"),
                    genus = c("Alpha", NA, NA, NA, NA, NA))
  g <- build_guide_tree(tr, tax, "genus", resolve_polytomies = FALSE, brlen = "keep")
  st <- setNames(g$log$status, g$log$taxon)
  expect_equal(st[["family:Fa"]], "attached_family")     # 3a: joins its own family
  expect_equal(st[["family:Fnew"]], "attached_order")    # 3b: family missing -> order
  expect_equal(st[["family:Fb2"]], "attached_order")
  # family:Fa sits inside the Fa clade, as a polytomy with Alpha's lineage
  mr <- ape::getMRCA(g$tree, c("Alpha", "family:Fa"))
  expect_false("family:Fnew" %in% g$tree$tip.label[descendant_tips(g$tree, mr)])
})

test_that("OTUs known only above order are single groups placed one by one", {
  tax <- data.frame(OTU = paste0("o", 1:5), class = "C", order = c("O", "O", NA, NA, NA),
                    family = NA_character_, genus = c("G", "G", NA, NA, NA))
  g <- make_groups(tax, "genus")
  expect_equal(g$group, c("G", "G", "class:C:o3", "class:C:o4", "class:C:o5"))
  expect_equal(g$single, c(FALSE, FALSE, TRUE, TRUE, TRUE))
  expect_equal(make_groups(tax, "genus", max_rank = "order")$group[3], "class:C:o3")
  g2 <- make_groups(tax, "genus", max_rank = NULL)
  expect_equal(unique(g2$group[3:5]), "class:C")
})

test_that("a family split up in the backbone goes to its largest pure clade", {
  # family F: genera F1-F3 together, F4 nested in family X -> MRCA impure
  tr <- ape::read.tree(text = "((((F1:1,F2:1):1,F3:1):1,(X1:1,(X2:1,F4:1):1):1):1,(Y1:1,Y2:1):1);")
  tax <- data.frame(OTU = paste0("o", 1:9), order = "O",
                    family = c("F", "F", "F", "F", "X", "X", "Y", "Y", "F"),
                    genus = c("F1", "F2", "F3", "F4", "X1", "X2", "Y1", "Y2", "Fnew"))
  g <- build_guide_tree(tr, tax, "genus", resolve_polytomies = FALSE, brlen = "keep")
  st <- setNames(g$log$status, g$log$taxon)
  expect_equal(st[["Fnew"]], "attached_family_clade")
  mr <- ape::getMRCA(g$tree, c("F1", "F2", "F3", "Fnew"))
  expect_setequal(g$tree$tip.label[descendant_tips(g$tree, mr)], c("F1", "F2", "F3", "Fnew"))
})

test_that("the backbone can be rooted on an outgroup given by taxonomy", {
  tr <- ape::read.tree(text = "((A:1,B:1):1,((C:1,D:1):1,(E:1,F:1):1):1);")
  tax <- data.frame(OTU = 1:6, order = rep(c("O1", "O2", "O3"), each = 2),
                    genus = c("A", "B", "C", "D", "E", "F"))
  bb <- prepare_backbone(tr, outgroup = "O3", tax = tax)
  kids <- bb$tree$edge[bb$tree$edge[, 1] == ape::Ntip(bb$tree) + 1, 2]
  sides <- lapply(kids, function(k) if (k <= 6) bb$tree$tip.label[k] else
    ape::extract.clade(bb$tree, k)$tip.label)
  expect_true(any(vapply(sides, function(x) setequal(x, c("E", "F")), NA)))
  expect_error(prepare_backbone(tr, outgroup = c("A", "C")), "one clade")
})

test_that("MRCA of nested labelled nodes is the outer node", {
  tr <- ape::read.tree(text = "(((A:1,B:1)X:1,C:1)Y:1,(D:1,E:1)Z:1)R;")
  ft <- first_descendant_tip(tr)
  ny <- ape::Ntip(tr) + match("Y", tr$node.label); nx <- ape::Ntip(tr) + match("X", tr$node.label)
  expect_equal(mrca_nodes(tr, c(nx, ny), ft), ny)
})

test_that("a genus name match outside its phylum is rejected as homonym", {
  # backbone: Caudospora sits in phylum P_Rozello, but the OTUs are Ascomycota
  tr <- ape::read.tree(text = "((G_Caudospora:1,G_Rozella:1)P_Rozello:1,((G_Diaporthe:1,G_Valsa:1)F_Diap:1,G_Xylaria:1)P_Ascomycota:1)R;")
  tax <- data.frame(OTU = paste0("o", 1:4), phylum = c("Ascomycota", "Ascomycota", "Ascomycota", "Rozello"),
                    family = c("Diap", "Diap", "Xyl", NA), genus = c("Caudospora", "Diaporthe", "Xylaria", "Rozella"))
  g <- build_guide_tree(tr, tax, "genus", resolve_polytomies = FALSE, brlen = "keep")
  st <- setNames(g$log$status, g$log$taxon)
  expect_equal(st[["Caudospora"]], "attached_family")
  expect_match(g$log$note[g$log$taxon == "Caudospora"], "phylum Ascomycota")
  g2 <- build_guide_tree(tr, tax, "genus", resolve_polytomies = FALSE, brlen = "keep", check_ranks = NULL)
  expect_equal(g2$log$status[g2$log$taxon == "Caudospora"], "backbone_tip")
})
