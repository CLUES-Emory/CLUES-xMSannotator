# group_by_rt_histv2() replaces Module_RTclust with an RT sub-cluster label. It
# used to drop column 11, which was Module_RTclust until 1.2.3 reordered the
# columns its caller (compute_chemical_score) selects; since then column 11 is
# mean_int_vec. Compounds whose rows in one module span more than max_diff_rt
# lost their intensities (NA in Stage 3) and carried two Module_RTclust columns,
# and the run stopped in identify_isotopologues() (CLU0158 C18pos, 1.9.6).

# The 12 columns in the order compute_chemical_score() selects them; values of
# the CLU0158 compound that failed (C8H13N3O, Step 1 feature group 90).
regroup_input <- function() {
  data.frame(
    mz = c(168.11309, 150.10254, 190.09506),
    time = c(11.72, 12.98, 9.96),
    MatchCategory = "Multiple",
    theoretical.mz = c(168.113138036, 150.102573036, 190.095083036),
    compound_id = "FMWWRALTYIWZEB",
    Name = "3,3-Dimethyl-1-(1H-1,2,4-triazol-1-yl)butan-2-one",
    Formula = "C8H13N3O",
    MonoisotopicMass = 167.105862036,
    Adduct = c("M+H", "M+H-H2O", "M+Na"),
    Module_RTclust = "90",
    mean_int_vec = c(5663643.58429859, 684767.959160266, 82322.8006834724),
    MD = c(0.12, 0.11, 0.10),
    stringsAsFactors = FALSE
  )
}

test_that("the input has mean_int_vec in column 11, as the caller builds it", {
  expect_equal(colnames(regroup_input())[11], "mean_int_vec")
})

test_that("mean intensities are kept, row by row", {
  input <- regroup_input()
  out <- group_by_rt_histv2(input, time_step = 1, max_diff_rt = 2.5, groupnum = "90")
  expect_true("mean_int_vec" %in% colnames(out))
  expect_false(anyNA(out$mean_int_vec))
  expect_equal(out$mean_int_vec[match(input$mz, out$mz)], input$mean_int_vec)
})

test_that("there is one Module_RTclust column, holding the new labels", {
  out <- group_by_rt_histv2(regroup_input(), time_step = 1, max_diff_rt = 2.5, groupnum = "90")
  expect_equal(sum(colnames(out) == "Module_RTclust"), 1L)
  expect_true(all(startsWith(as.character(out$Module_RTclust), "90_")))
})

test_that("the other columns are kept", {
  input <- regroup_input()
  out <- group_by_rt_histv2(input, time_step = 1, max_diff_rt = 2.5, groupnum = "90")
  expect_setequal(colnames(out), colnames(input))
  expect_equal(nrow(out), nrow(input))
})
