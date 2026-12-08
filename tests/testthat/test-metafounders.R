# Small pedigrees with four genotyped descendants.
ped_single <- pedigree(c(0, 1, 1, 2, 2, 4, 4), c(0, 1, 1, 3, 3, 5, 3), 1:7)
ped_multi <- pedigree(c(0, 0, 1, 2, 3, 3, 5, 5), c(0, 0, 1, 2, 4, 4, 6, 4), 1:8)
M <- matrix(c(0, 1, 2,
              1, 1, 0,
              2, 0, 1,
              1, 2, 1), nrow = 4, byrow = TRUE,
            dimnames = list(as.character(4:7), c("SNP1", "SNP2", "SNP3")))

test_that("a single metafounder has a finite gamma between zero and two", {
  fit <- getGammaL(ped_single, M, nmf = 1)

  expect_equal(dim(fit$gamma), c(1L, 1L))
  expect_identical(dimnames(fit$gamma), list("1", "1"))
  expect_true(is.finite(fit$gamma[1, 1]))
  expect_gte(fit$gamma[1, 1], 0)
  expect_lt(fit$gamma[1, 1], 2)
  expect_true(is.finite(fit$logLik))
  # This example reaches the lower boundary of the allowed range.
  expect_equal(as.numeric(fit$gamma), 0)
})

test_that("single-metafounder gamma maximises the likelihood", {
  # Dense reference: A22(gamma) = A22 (1 - gamma / 2) + gamma 11'.
  ped <- pedigree(c(0, 0, 0, 0, 1, 1, 3, 3, 5, 6, 7, 5),
                  c(0, 0, 0, 0, 2, 2, 4, 4, 7, 8, 8, 8), 1:12)
  ids <- as.character(5:12)
  A22 <- as.matrix(getA(ped))[ids, ids]
  simulate_genotypes <- function(gamma, nsnp = 2000L) {
    V <- (A22 * (1 - gamma / 2) + gamma) / 2
    Z <- crossprod(chol(V), matrix(rnorm(length(ids) * nsnp), length(ids)))
    M <- pmin(pmax(round(Z + 1), 0), 2)
    rownames(M) <- ids
    M
  }
  logLik <- function(gamma, M) {
    V <- A22 * (1 - gamma / 2) + gamma
    G <- 2 * tcrossprod(M - 1) / ncol(M)
    -ncol(M) / 2 * (as.numeric(determinant(V)$modulus) + sum(solve(V) * G))
  }

  set.seed(1)
  estimates <- vapply(c(0.4, 1.6), function(gamma) {
    M <- simulate_genotypes(gamma)
    fit <- getGammaL(ped, M, nmf = 1)
    best <- optimize(logLik, c(0, 2 - 1e-6), M = M, maximum = TRUE, tol = 1e-8)
    expect_equal(as.numeric(fit$gamma), best$maximum, tolerance = 1e-5)
    as.numeric(fit$gamma)
  }, numeric(1))
  # Cover one estimate on each side of the old upper limit of one.
  expect_lt(estimates[1], 1)
  expect_gt(estimates[2], 1)
})

test_that("two metafounders give a valid relationship matrix after five updates", {
  M_multi <- M
  rownames(M_multi) <- as.character(5:8)
  fit <- getGammaL(ped_multi, M_multi, nmf = 2, control = list(maxit = 5))

  expect_equal(dim(fit$gamma), c(2L, 2L))
  expect_identical(dimnames(fit$gamma), list(c("1", "2"), c("1", "2")))
  expect_true(all(is.finite(fit$gamma)))
  expect_true(isSymmetric(fit$gamma))
  expect_gte(min(eigen(fit$gamma, symmetric = TRUE)$values), -1e-8)
  expect_true(is.finite(fit$logLik))
  expect_true(is.finite(fit$diff))
})

test_that("Garcia-Baccino gives expected frequencies and relationships", {
  m <- matrix(c(0, 2, 2, 2, 1, 0), nrow = 3, byrow = TRUE,
              dimnames = list(c("a", "b", "c"), c("SNP1", "SNP2")))
  groups <- c(a = "A", b = "A", c = "B")
  fit <- getGammaGB(m, groups)

  # Group A has frequencies (0.5, 1); group B has (0.5, 0).
  expect_equal(unname(fit$alleleFrequencies),
               matrix(c(0.5, 1, 0.5, 0), nrow = 2, byrow = TRUE))
  expect_equal(unname(fit$gamma), matrix(c(1, -1, -1, 1), nrow = 2))
  expect_identical(dimnames(fit$gamma), list(c("A", "B"), c("A", "B")))
  # Matching uses animal IDs, so changing row order must not change the result.
  expect_equal(getGammaGB(m[c(2, 1, 3), ], groups), fit)
})

test_that("invalid genotypes and missing animal IDs are rejected", {
  M_bad <- M
  M_bad[1, 1] <- 3
  expect_error(getGammaL(ped_single, M_bad, nmf = 1), "0, 1, or 2")

  M_unnamed <- M
  rownames(M_unnamed) <- NULL
  expect_error(getGammaL(ped_single, M_unnamed, nmf = 1), "rownames")
})

test_that("metafounder labels can be text", {
  build <- function(labels) new("pedigree", sire = c(NA, NA, 1L, 2L, 3L),
                                dam = c(NA, NA, 1L, 2L, 4L), label = labels)
  gamma <- matrix(c(0.5, 0.1, 0.1, 0.6), 2)
  expect_silent(text <- inbreeding(build(c("MF_A", "MF_B", "x", "y", "z")), gamma))
  expect_equal(text, inbreeding(build(as.character(1:5)), gamma))
})
