# Self-contained fixtures: no external files or personal paths are required.

test_that("single-metafounder ML agrees with direct likelihood optimization", {
  p <- pedigree(c(0, 1, 1, 2, 2, 4, 4), c(0, 1, 1, 3, 3, 5, 3), 1:7)
  m <- matrix(c(0, 1, 2, 1, 1, 0, 2, 0, 1, 1, 2, 1), 4, byrow = TRUE,
              dimnames = list(as.character(4:7), NULL))
  # Remove the explicit metafounder to obtain the unrelated base population.
  base <- pedigree(c(0, 0, 2, 2, 4, 4), c(0, 0, 3, 3, 5, 3), 2:7)
  a <- as.matrix(getA(base))[rownames(m), rownames(m)]
  z <- m - 1
  likelihood <- function(g) {
    ag <- (1 - g / 2) * a + g
    -ncol(m) / 2 * as.numeric(determinant(ag, logarithm = TRUE)$modulus) -
      sum(z * solve(ag, z))
  }
  optimum <- optimize(likelihood, c(0, 1), maximum = TRUE)
  candidates <- c(0, optimum$maximum, 1)
  best <- candidates[which.max(vapply(candidates, likelihood, numeric(1)))]
  fit <- getGammaL(p, m, nmf = 1)
  expect_equal(as.numeric(fit$gamma), best, tolerance = 1e-5)
  expect_equal(fit$logLik, likelihood(best), tolerance = 1e-8)
  expect_equal(getGammaL(p, m, nmf = 1, epsilon = 10), fit)
  # A matrix-backed test double exercises the chunk dispatcher, not a real
  # bigmemory allocation. Use uneven chunks in the separate block tests.
  class(m) <- c("big.matrix", class(m))
  expect_equal(getGammaL(p, m, nmf = 1), fit)
})

test_that("getGammaL uses the boundary when the single-metafounder root is outside the parametric space", {
  ped_single <- pedigree(
    sire  = c(0, 1, 1, 2, 2, 4, 4),
    dam   = c(0, 1, 1, 3, 3, 5, 3),
    label = 1:7
  )
  M <- matrix(c(
    0, 1, 2,
    1, 1, 0,
    2, 0, 1,
    1, 2, 1
  ), nrow = 4, byrow = TRUE,
  dimnames = list(as.character(4:7), paste0("m", 1:3)))

  fit <- getGammaL(ped = ped_single, M = M, nmf = 1)

  expect_equal(as.numeric(fit$gamma[1, 1]), 0)
  expect_true(is.finite(fit$logLik))
})

test_that("getGammaL(nmf = 1) uses Z_legarra only for Legarra ML", {
  # Validates the one-metafounder likelihood path and output structure.
  ped_single <- pedigree(
    sire  = c(0, 1, 1, 2, 2, 4, 4),
    dam   = c(0, 1, 1, 3, 3, 5, 3),
    label = as.character(1:7)
  )
  M_raw <- matrix(c(
    0, 1, 2, 1,
    1, 1, 0, 2,
    2, 0, 1, 0,
    1, 2, 1, 2
  ), nrow = 4L, byrow = TRUE)
  rownames(M_raw) <- as.character(4:7)
  colnames(M_raw) <- paste0("m", seq_len(ncol(M_raw)))

  fit <- getGammaL(ped = ped_single, M = M_raw, nmf = 1)

  expect_equal(dim(fit$gamma), c(1L, 1L))
  expect_equal(rownames(fit$gamma), ped_single@label[1L])
  expect_equal(colnames(fit$gamma), ped_single@label[1L])
  expect_true(isSymmetric(fit$gamma))
  expect_gte(as.numeric(fit$gamma[1, 1]), 0)
  expect_lte(as.numeric(fit$gamma[1, 1]), 1)
  expect_true(is.finite(fit$logLik))
})


# ─── getGammaL — nmf > 1 (multiple metafounders) ──────────────────────────────

test_that("getGammaL uses the Legarra fixed-point path for two metafounders", {
  ped_multi <- pedigree(
    sire  = c(0, 0, 1, 2, 3, 3, 5, 5),
    dam   = c(0, 0, 1, 2, 4, 4, 6, 4),
    label = 1:8
  )
  M <- matrix(c(
    0, 1, 2,
    1, 1, 0,
    2, 0, 1,
    1, 2, 1
  ), nrow = 4, byrow = TRUE,
  dimnames = list(as.character(5:8), paste0("m", 1:3)))

  fit <- getGammaL(
    ped = ped_multi, M = M, nmf = 2,
    likelihood = "byIndividual",
    control = list(maxit = 5, tol = 1e-8, computeLogLik = TRUE)
  )
  fit_direct <- pedigreeTools:::getGammaMultipleLegarra(
    ped = ped_multi, M = M, nmf = 2,
    likelihood = "byIndividual",
    maxit = 5, tol = 1e-8, epsilon = 0.01, computeLogLik = TRUE
  )

  expect_equal(fit$gamma, fit_direct$gamma, tolerance = 1e-12)
  expect_true(isSymmetric(fit$gamma))
  expect_true(all(eigen(fit$gamma, symmetric = TRUE, only.values = TRUE)$values > 0))
  expect_true(is.finite(fit$logLik))
  expect_equal(names(fit), c("gamma", "logLik", "metafounders", "iterations", "diff"))
})

test_that("getGammaL(nmf > 1) pseudo-EM uses M_raw, not Z_legarra", {
  # Validates the multiple-metafounder fixed-point path and coding convention.
  ped <- pedigree(
    sire  = c(0, 0, 1, 2, 3, 3, 5, 5),
    dam   = c(0, 0, 1, 2, 4, 4, 6, 4),
    label = as.character(seq_len(8L))
  )
  M_raw <- matrix(c(
    0, 1, 2, 1, 2, 0, 1, 2,
    1, 1, 0, 2, 1, 0, 2, 1,
    2, 0, 1, 0, 2, 1, 1, 0,
    1, 2, 1, 2, 0, 2, 0, 1
  ), nrow = 4L, byrow = TRUE,
  dimnames = list(as.character(5:8), paste0("m", seq_len(8L))))

  Gamma_start <- matrix(c(0.10, 0.02, 0.02, 0.12), 2L, 2L, byrow = TRUE)
  rownames(Gamma_start) <- colnames(Gamma_start) <- ped@label[1:2]

  fit <- getGammaL(
    ped  = ped,
    M    = M_raw,
    nmf  = 2,
    control = list(start = Gamma_start, tol = 1e-12, maxit = 3L, computeLogLik = FALSE)
  )

  expect_equal(dim(fit$gamma), c(2L, 2L))
  expect_equal(rownames(fit$gamma), ped@label[1:2])
  expect_equal(colnames(fit$gamma), ped@label[1:2])
  expect_true(isSymmetric(fit$gamma))
  expect_gte(min(eigen(fit$gamma, symmetric = TRUE, only.values = TRUE)$values), -1e-8)
  expect_true(is.finite(fit$diff))
  expect_equal(fit$iterations, 3L)

  expect_error(
    pedigreeTools:::getGammaMultipleLegarra(
      ped  = ped,
      M    = M_raw - 1,
      nmf  = 2,
      maxit = 1L,
      computeLogLik = FALSE,
      start = Gamma_start
    ),
    "M.*coded as 0, 1, or 2"
  )
})

test_that("getGammaL exposes epsilon as a positive argument", {
  ped_multi <- pedigree(
    sire  = c(0, 0, 1, 2, 3, 3, 5, 5),
    dam   = c(0, 0, 1, 2, 4, 4, 6, 4),
    label = 1:8
  )
  M <- matrix(c(
    0, 1, 2,
    1, 1, 0,
    2, 0, 1,
    1, 2, 1
  ), nrow = 4, byrow = TRUE,
  dimnames = list(as.character(5:8), paste0("m", 1:3)))

  expect_error(
    getGammaL(ped = ped_multi, M = M, nmf = 2, epsilon = 0),
    "epsilon must be a single positive number"
  )
  expect_error(
    getGammaL(ped = ped_multi, M = M, nmf = 2, control = list(epsilon = 0.01)),
    "Unknown control entries: epsilon"
  )
  expect_error(
    getGammaL(ped = ped_multi, M = M, nmf = 2, control = list(centredGenotype = "observed")),
    "Unknown control entries: centredGenotype"
  )

  fit_default <- getGammaL(
    ped = ped_multi, M = M, nmf = 2,
    likelihood = "byIndividual",
    control = list(maxit = 5, tol = 1e-8, computeLogLik = FALSE)
  )
  fit_custom <- getGammaL(
    ped = ped_multi, M = M, nmf = 2,
    likelihood = "byIndividual",
    epsilon = 10,
    control = list(maxit = 5, tol = 1e-8, computeLogLik = FALSE)
  )
  fit_direct <- pedigreeTools:::getGammaMultipleLegarra(
    ped = ped_multi, M = M, nmf = 2,
    likelihood = "byIndividual",
    epsilon = 10, maxit = 5, tol = 1e-8, computeLogLik = FALSE
  )

  expect_false(isTRUE(all.equal(fit_default$gamma, fit_custom$gamma)))
  expect_equal(fit_custom$gamma, fit_direct$gamma, tolerance = 1e-12)
  expect_null(fit_custom$logLik)
  expect_null(fit_direct$logLik)
})


# ─── Invalid inputs ───────────────────────────────────────────────────────────

test_that("invalid genotype and pedigree inputs fail early", {
  # Validates structural input requirements before numerical algorithms run.
  ped <- pedigree(
    sire  = c(0, 0, 1, 2, 3, 3, 5, 5),
    dam   = c(0, 0, 1, 2, 4, 4, 6, 4),
    label = as.character(seq_len(8L))
  )
  M_raw <- matrix(c(
    0, 1, 2, 1, 2, 0, 1, 2,
    1, 1, 0, 2, 1, 0, 2, 1,
    2, 0, 1, 0, 2, 1, 1, 0,
    1, 2, 1, 2, 0, 2, 0, 1
  ), nrow = 4L, byrow = TRUE,
  dimnames = list(as.character(5:8), paste0("m", seq_len(8L))))

  M_no_names <- M_raw
  rownames(M_no_names) <- NULL
  expect_error(
    getGammaL(ped = ped, M = M_no_names, nmf = 1),
    "rownames\\(M\\)"
  )

  M_bad <- M_raw
  M_bad[1, 1] <- 3
  expect_error(
    getGammaL(ped = ped, M = M_bad, nmf = 2, control = list(computeLogLik = FALSE)),
    "0, 1, or 2"
  )

  M_extra_id <- rbind(M_raw, unknown = rep(0L, ncol(M_raw)))
  expect_error(
    getGammaL(ped = ped, M = M_extra_id, nmf = 2,
              control = list(computeLogLik = FALSE)),
    "present in ped@label"
  )
})

test_that("invalid Gamma starts fail for the multiple-metafounder path", {
  # Validates Gamma symmetry and PSD assumptions for pseudo-EM initialization.
  ped <- pedigree(
    sire  = c(0, 0, 1, 2, 3, 3, 5, 5),
    dam   = c(0, 0, 1, 2, 4, 4, 6, 4),
    label = as.character(seq_len(8L))
  )
  M_raw <- matrix(c(
    0, 1, 2, 1, 2, 0, 1, 2,
    1, 1, 0, 2, 1, 0, 2, 1,
    2, 0, 1, 0, 2, 1, 1, 0,
    1, 2, 1, 2, 0, 2, 0, 1
  ), nrow = 4L, byrow = TRUE,
  dimnames = list(as.character(5:8), paste0("m", seq_len(8L))))

  gamma_not_symmetric <- matrix(c(0.1, 0.03, 0.01, 0.1), 2L, 2L)
  expect_error(
    getGammaL(
      ped = ped, M = M_raw, nmf = 2,
      control = list(start = gamma_not_symmetric, computeLogLik = FALSE)
    ),
    "symmetric"
  )

  gamma_not_psd <- matrix(c(0.1, 0.3, 0.3, 0.1), 2L, 2L)
  expect_error(
    getGammaL(
      ped = ped, M = M_raw, nmf = 2,
      control = list(start = gamma_not_psd, computeLogLik = FALSE)
    ),
    "positive semidefinite"
  )
})

test_that("Garcia-Baccino returns hand calculated frequencies and gamma", {
  m <- matrix(c(0, 2, 2, 2, 1, 0), 3, byrow = TRUE,
              dimnames = list(c("a", "b", "c"), c("m1", "m2")))
  assignments <- c(c = "B", a = "A", b = "A")
  fit <- getGammaGB(m, assignments)
  frequencies <- matrix(c(.5, 1, .5, 0), 2, byrow = TRUE,
                        dimnames = list(c("A", "B"), colnames(m)))
  gamma <- matrix(c(1, -1, -1, 1), 2, dimnames = list(c("A", "B"), c("A", "B")))
  expect_named(fit, c("gamma", "alleleFrequencies", "pCentered", "metafounders"))
  expect_equal(fit$alleleFrequencies, frequencies)
  expect_equal(fit$pCentered, frequencies - .5)
  expect_equal(fit$gamma, gamma)
  expect_identical(fit$metafounders, c("A", "B"))
  expect_equal(getGammaGB(Matrix::Matrix(m, sparse = TRUE), assignments), fit)
  expect_equal(getGammaGB(m[c(2, 1, 3), ], assignments), fit)
  m[1, 1] <- NA
  expect_equal(getGammaGB(m, assignments)$alleleFrequencies["A", "m1"], 1)
  m[2, 1] <- NA
  expect_error(getGammaGB(m, assignments), "Non-finite")
})

test_that("Garcia-Baccino requires complete unambiguous group assignments", {
  m <- matrix(0:2, 3, dimnames = list(letters[1:3], "m1"))
  expect_error(getGammaGB(NULL, NULL), "M must be provided")
  expect_error(getGammaGB(m, NULL), "metMatch must be provided")
  expect_error(getGammaGB(m, character()), "at least one")
  expect_error(getGammaGB(m, rep("A", 3)), "named vector")
  expect_error(getGammaGB(m, c(a = "A", a = "B", c = "B")), "unique")
  expect_error(getGammaGB(m, c(a = "A", b = "B", unknown = "B")), "Unknown IDs")
  expect_error(getGammaGB(m, c(a = "A", b = "B")), "Missing IDs")
  expect_error(getGammaGB(m, c(a = "A", b = NA, c = "B")), "NA or empty")
  expect_error(getGammaGB(m, c(a = "A", b = "", c = "B")), "NA or empty")
})

test_that("log determinants and likelihoods agree with dense linear algebra", {
  p <- pedigree(c(0, 0, 1, 3), c(0, 0, 2, 2), 1:4)
  li <- getLInv(p)
  for (ids in list(c("4", "2"), p@label)) {
    a <- as.matrix(getA(p))[ids, ids, drop = FALSE]
    ld <- as.numeric(determinant(a, logarithm = TRUE)$modulus)
    expect_equal(pedigreeTools:::logdetA22FromLi(li, ids, setdiff(p@label, ids)), ld)
    expect_equal(pedigreeTools:::logdetBlockA22FromLi(li, ids), ld)
    z <- matrix(rep(c(-1, 0, 1), length.out = length(ids) * 3), length(ids))
    marker <- -ncol(z) / 2 * ld - sum(z * solve(a, z))
    expect_equal(pedigreeTools:::logLikeGamma(li, z, ids, "byMarker"), marker)
    individual <- marker - ncol(z) / 2 * .01 * sum(diag(solve(a)))
    expect_equal(pedigreeTools:::logLikeGamma(li, z, ids, "byIndividual"), individual)
  }
  expect_error(pedigreeTools:::logdetBlockA22FromLi(li, character()), "at least one")
  expect_error(pedigreeTools:::logdetBlockA22FromLi(li, "unknown"), "not present")
  dimnames(li) <- NULL
  expect_error(pedigreeTools:::logdetBlockA22FromLi(li, "1"), "rownames and colnames")
})

test_that("Legarra validates estimator selection and controls", {
  p <- pedigree(c(0, 0, 1, 2), c(0, 0, 1, 2), 1:4)
  m <- matrix(c(0, 1, 2, 1), 2, dimnames = list(c("3", "4"), NULL))
  expect_error(getGammaL(p), "M must be provided")
  for (nmf in list(NULL, 0, -1, 1.5, NA_real_, c(1, 2), "2")) {
    expect_error(getGammaL(p, m, nmf), "nmf must be")
  }
  expect_error(getGammaL(p, m, 2, control = list(1)), "named list")
  expect_error(getGammaL(p, m, 2, control = list(start = matrix(.1, 3, 3))), "nmf by nmf")
  expect_error(getGammaL(p, m, 2, control = list(start = matrix(NA_real_, 2, 2))), "finite numeric")
})
