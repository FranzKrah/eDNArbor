toy_tree <- function() {
  ape::read.tree(text = "(((Alpha:1,Beta:1)F_Famone:1,(Gamma:1,Delta:1)F_Famtwo:1)O_Ordone:1,(Eps:1,Zeta:1)O_Ordtwo:1)C_Classone;")
}
toy_tax <- function() {
  data.frame(OTU = paste0("OTU", 1:8),
             class  = "Classone",
             order  = c("Ordone", "Ordone", "Ordone", "Ordone", "Ordone", "Ordtwo", "Ordtwo", NA),
             family = c("Famone", "Famone", "Famone", "Famtwo", "Famone", "Famthree", NA, NA),
             genus  = c("Alpha", "Alpha", "Beta", "Gamma", "Newgenus", "Eps", NA, NA),
             stringsAsFactors = FALSE)
}
ex <- function(f) system.file("extdata", f, package = "eDNArbor")
