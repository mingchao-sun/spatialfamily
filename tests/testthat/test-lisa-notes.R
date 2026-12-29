test_that("local statistics: the p-value is defined, and Bonferroni's reach is stated", {
  # Columbus CRIME, 5 nearest neighbours, 999 permutations. The smallest possible two-sided p-value is 2 / 1000; with
  # Bonferroni over 49 units the smallest adjusted p-value is 0.098, above 0.05, so no unit can be significant, and at least
  # ceiling(2 x 49 / 0.05 - 1) = 1959 permutations are needed. Version 1.0.0 showed neither.
  d <- read.csv(sp_data("columbus.csv"))
  r <- run_analysis(lisa, d, var = "CRIME", xVar = "X", yVar = "Y", adjust = "bonferroni", nperm = 999)
  nt <- sp_notices(r)
  chk("Bonferroni warning", grepl("smallest possible Bonferroni-adjusted p-value is 0.098, above the significance level 0.05, so no unit can be significant. At least 1959 permutations", nt[[".bonferroni"]]))
  chk("note on the p-value", grepl("smallest possible p-value is 0.002", r$counts$notes$p$note))
  r2 <- run_analysis(lisa, d, var = "CRIME", xVar = "X", yVar = "Y", adjust = "bonferroni", nperm = 1999)
  chk("no warning with enough permutations", !".bonferroni" %in% names(sp_notices(r2)))
})
