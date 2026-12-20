context("Dropped permutations (perm_dropped)")

## Run run_AMOPLS with koplsModel_custom replaced by a version that fails at
## EVERY tolerance for the chosen fun_kopls invocations.  Invocation 1 is the
## unpermuted fit (nb_compo_orthos = 1); invocations 2.. follow the
## permutation template CJ(Effect, PermI, Ortho), which data.table sorts, so
## the effect order is "1", "12", "2".
run_with_failures <- function(fail_inv, nb_perm = 10) {
  ns <- asNamespace("rAMOPLS")
  orig <- get("koplsModel_custom", envir = ns)
  on.exit(utils::assignInNamespace("koplsModel_custom", orig, ns = "rAMOPLS"), add = TRUE)
  inv <- 0
  utils::assignInNamespace("koplsModel_custom", function(K, Y, A, nox, preProcK = "mc", preProcY = "mc", tol = 1e-20) {
    if (tol == 1e-5) inv <<- inv + 1 # first tolerance = new fun_kopls invocation
    if (inv %in% fail_inv) stop("forced kopls failure")
    orig(K, Y, A, nox, preProcK, preProcY, tol)
  }, ns = "rAMOPLS")
  warns <- character()
  set.seed(1)
  res <- withCallingHandlers(
    suppressMessages(run_AMOPLS(data_Ruiz2017$datamatrix, data_Ruiz2017$samplemetadata,
                                factor_names = c("Exposure time", "Dose"),
                                nb_perm = nb_perm, nb_compo_orthos = 1)),
    warning = function(w) {warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning")})
  list(res = res, warns = warns)
}
## Effect of each permutation invocation (2 .. 1 + 3 * nb_perm)
inv_effect <- function(nb_perm = 10) {
  c(NA, data.table::CJ(Effect = c("1", "2", "12"), PermI = 1:nb_perm, Ortho = 1)$Effect)
}

test_that("forced permutation failures are counted per effect", {
  eff <- inv_effect()
  fail <- c(3, 7, 14)                        # two in effect "1", one in "12"
  expect_equal(eff[fail], c("1", "1", "12"))
  out <- run_with_failures(fail)
  pd <- out$res$perm_dropped
  expect_equal(names(pd), c("Effect", "n_dropped"))
  expect_type(pd$n_dropped, "integer")
  expect_equal(pd$Effect, c("1", "2", "12"))
  expect_equal(pd$n_dropped, c(2L, 0L, 1L))
  expect_equal(out$res$orthoNb_1$perm_dropped, pd)
  expect_length(out$warns[grepl("no permutation completed", out$warns)], 0)
})

test_that("p-values use N = nb_perm - n_dropped with a 1/N floor", {
  out <- run_with_failures(c(3, 7, 14))
  pd <- out$res$perm_dropped
  ps <- out$res$orthoNb_1$output$Permutation_result
  for (e in pd$Effect) {
    N <- 10 - pd$n_dropped[pd$Effect == e]
    for (col in c("RSS p-value", "RSR p-value", "R2Y p-value")) {
      p <- ps[as.character(Effect) == e][[col]]
      expect_equal(p * N, round(p * N), tolerance = 1e-9)   # a multiple of 1/N
      expect_gte(p, 1 / N - 1e-12)                          # floor at 1/N
      expect_lte(p, 1)
    }
  }
  ## PermNb still reports the requested nb_perm
  expect_equal(unique(ps$PermNb), 10)
})

test_that("an effect with every permutation dropped gets NA and a warning", {
  eff <- inv_effect()
  fail <- which(eff == "12")
  out <- run_with_failures(fail)
  pd <- out$res$perm_dropped
  expect_equal(pd$n_dropped, c(0L, 0L, 10L))
  ps <- out$res$orthoNb_1$output$Permutation_result
  expect_true(all(is.na(unlist(ps[as.character(Effect) == "12", c("RSS p-value", "RSR p-value", "R2Y p-value")]))))
  expect_false(any(is.na(unlist(ps[as.character(Effect) != "12", c("RSS p-value", "RSR p-value", "R2Y p-value")]))))
  expect_true(any(grepl("no permutation completed for effect 12", out$warns)))
})

test_that("all permutations dropped gives NA for every effect", {
  out <- run_with_failures(2:31)
  expect_equal(out$res$perm_dropped$n_dropped, c(10L, 10L, 10L))
  ps <- out$res$orthoNb_1$output$Permutation_result
  expect_true(all(is.na(unlist(ps[, c("RSS p-value", "RSR p-value", "R2Y p-value")]))))
  expect_true(any(grepl("no permutation completed", out$warns)))
})

test_that("a failed unpermuted fit stops with the collinearity message", {
  expect_error(run_with_failures(1:1000), "Resolve the collinearity problems in the data")
})

test_that("fun_kopls returns NULL without signalling an error", {
  ns <- asNamespace("rAMOPLS")
  orig <- get("koplsModel_custom", envir = ns)
  on.exit(utils::assignInNamespace("koplsModel_custom", orig, ns = "rAMOPLS"), add = TRUE)
  utils::assignInNamespace("koplsModel_custom", function(...) stop("forced"), ns = "rAMOPLS")
  r <- tryCatch(suppressMessages(rAMOPLS:::fun_kopls(diag(3), matrix(1:3), 1, 1)),
                error = function(e) "CAUGHT")
  expect_null(r)
})
