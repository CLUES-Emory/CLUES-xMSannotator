# identify_isotopologues() compares the observed isotope / parent mean-intensity
# ratio with enviPat's. Before 1.9.7 a parent and isotope both at mean 0 (ratio
# NaN) or an NA mean stopped the run ("missing value where TRUE/FALSE needed",
# CLU0158 on the cluster), and a parent at 0 with an isotope above 0 (ratio Inf)
# was labelled "confirmed". Those rows are now mz_only.

caffeine_frame <- function(parent, isotope) {
  data.frame(
    compound_id = c("RYYVLZVUVIJVGH", "RYYVLZVUVIJVGH"),
    Formula = c("C8H10N4O2", "C8H10N4O2"),
    Adduct = c("M+H", "M+H_[+1]"),
    mz = c(195.087652, 196.091007),
    Module_RTclust = c("3_1", "3_1"),
    mean_int_vec = c(parent, isotope),
    stringsAsFactors = FALSE
  )
}

caffeine_adducts <- function() {
  data.frame(adduct = "M+H", charge = 1, factor = 1, mass = 1.007276)
}

quality <- function(parent, isotope) {
  out <- identify_isotopologues(caffeine_frame(parent, isotope), caffeine_adducts(),
                                isotope_mass_tolerance_ppm = 5)
  out$isotopologue_quality[2]
}

test_that("a ratio near the expected 13C abundance is confirmed", {
  expect_equal(quality(1e6, 9.0e4), "confirmed")
})

test_that("a ratio far from the expected abundance is mz_only", {
  expect_equal(quality(1e6, 5e5), "mz_only")
})

test_that("parent and isotope both at mean 0 give mz_only, not an error", {
  expect_no_error(q <- quality(0, 0))
  expect_equal(q, "mz_only")
})

test_that("an NA mean intensity gives mz_only, not an error", {
  expect_equal(quality(NA, 9.0e4), "mz_only")
  expect_equal(quality(1e6, NA), "mz_only")
})

test_that("a parent at mean 0 with an isotope above 0 is not confirmed", {
  expect_equal(quality(0, 9.0e4), "mz_only")
})

test_that("an isotope at mean 0 with a parent above 0 is mz_only", {
  expect_equal(quality(1e6, 0), "mz_only")
})

test_that("the isotopologue label is kept when the ratio cannot be checked", {
  out <- identify_isotopologues(caffeine_frame(0, 0), caffeine_adducts(),
                                isotope_mass_tolerance_ppm = 5)
  expect_match(out$isotopologue[2], "13C")
})

test_that("the log counts the rows whose ratio was not checked", {
  expect_output(quality(0, 0), "without abundance check .*: 1")
  expect_false(any(grepl("without abundance check",
                         capture.output(quality(1e6, 9.0e4)))))
})
