test_that("species metrics work without, or with unusable, IUCN categories", {
  set.seed(1)
  mk <- function(n) {
    X <- matrix(stats::rnorm(n * 3), n, dimnames = list(paste0("sp", seq_len(n)), NULL))
    structure(list(coords = X), class = "fs_space")
  }
  spaces <- list(A = mk(30), B = mk(30))
  m0 <- species_metrics_all(spaces)
  expect_false("FUSE" %in% names(m0))
  expect_error(compare_metrics(m0, "FUSE"), "IUCN")
  bad <- stats::setNames(rep("Least concern", 30), paste0("sp", 1:30))
  expect_warning(m1 <- species_metrics_all(spaces, iucn = bad), "No species has a recognised IUCN")
  expect_false("FUSE" %in% names(m1))
  part <- stats::setNames(c(rep("LC", 28), NA, "x"), paste0("sp", 1:30))
  expect_warning(m2 <- species_metrics_all(spaces, iucn = part), "2 species without")
  expect_equal(sum(is.na(m2$FUSE)), 4)
})
