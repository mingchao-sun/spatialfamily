# Runs the testthat suite of the installed package (R CMD check style or from the module folder).
library(testthat)
path <- if (dir.exists("tests/testthat")) "tests/testthat" else "testthat"
test_dir(path, package = "spatialfamily", load_package = "installed", stop_on_failure = TRUE)
