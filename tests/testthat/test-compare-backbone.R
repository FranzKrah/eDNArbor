test_that("compare_backbone reports coverage consistently with the matching", {
  tr <- ape::read.tree(text = "(((G_Alpha:1,Beta_sp_ott12:1)F_Famone:1,(Gamma:1,Delta:1)F_Famtwo:1)O_Ordone:1,(Eps:1,Zeta:1)O_Ordtwo:1);")
  cb <- compare_backbone(tr, toy_tax())
  expect_s3_class(cb, "edna_backbone_comparison")
  expect_equal(cb$n_tips, 6)
  # genera in data: Alpha, Beta, Gamma, Newgenus, Eps -> 4 in backbone (prefix and ott suffix handled)
  expect_equal(unname(cb$coverage["genus", "in_tax"]), 5)
  expect_equal(unname(cb$coverage["genus", "node_label"]), 4)
  expect_equal(unname(cb$coverage["family", "node_label"]), 2)  # Famone, Famtwo
  expect_equal(unname(cb$otu_status[["genus missing"]]), 1)     # Newgenus
  expect_equal(unname(cb$otu_status[["no genus"]]), 2)
  expect_equal(cb$backbone_genera_not_in_data, 2)               # Delta, Zeta
  expect_output(print(cb), "Coverage per rank")
})
