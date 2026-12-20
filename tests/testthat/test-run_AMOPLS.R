context("Testing run_AMOPLS function")

result <- run_AMOPLS(datamatrix = data_Ruiz2017$datamatrix,
                     samplemetadata = data_Ruiz2017$samplemetadata,
                     factor_names = c("Exposure time", "Dose"),
                     nb_compo_orthos = 1:2,
                     nb_perm = 10)


test_that("run_AMOPLS output str check", {
  ortho_keys <- grep("^orthoNb_", names(result), value = TRUE)
  expect_equal(ortho_keys, c("orthoNb_1", "orthoNb_2"))
  expect_true(all(names(result) %in% c(ortho_keys, "perm_dropped")))
  expect_equal(names(result[[1]]), c("general", "decompo_ANOVA", "kOPLS", "output", "perm_dropped"))
  expect_equal(names(result$perm_dropped), c("Effect", "n_dropped"))
  expect_type(result$perm_dropped$n_dropped, "integer")
})


