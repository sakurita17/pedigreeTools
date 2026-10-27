# Three animals: two have identical genotypes, the third has opposite genotypes.
M <- matrix(c(0, 2, 0, 2, 2, 0), nrow = 3, byrow = TRUE,
            dimnames = list(c("3", "4", "5"), c("SNP1", "SNP2")))

test_that("G reflects identical and opposite genotypes", {
  # With allele frequencies of 0.5, relationships are 2 or -2.
  expected <- matrix(c(2.01, 2, -2,
                       2, 2.01, -2,
                       -2, -2, 2.01), nrow = 3, byrow = TRUE,
                     dimnames = list(rownames(M), rownames(M)))

  expect_equal(getG(M, method = "VR1"), expected)
  expect_equal(getG(M, method = "VR2"), expected)
})

test_that("G is symmetric and regularization increases only the diagonal", {
  G <- getG(M, centred = "observed")
  G_ridge <- getG(M, centred = "observed", epsilon = 0.11)

  expect_true(isSymmetric(G))
  expect_true(all(is.finite(G)))
  expect_true(all(eigen(G, symmetric = TRUE)$values > 0))
  expect_equal(unname(G_ridge - G), diag(0.1, 3))
  # Centering on observed frequencies makes each row sum to the ridge.
  expect_equal(unname(rowSums(G)), rep(0.01, 3))
})

test_that("getGx gives the same result as multiplying by G", {
  X <- matrix(1:6, nrow = 3, dimnames = list(rownames(M), NULL))

  expect_equal(getGx(M, X), getG(M) %*% X)
})

test_that("H preserves genomic relationships and an unrelated animal", {
  ped <- pedigree(c("0", "0", "3", "0"), c("0", "0", "4", "0"), c("3", "4", "5", "6"))
  H <- getH(ped, M)

  expect_identical(dimnames(H), list(ped@label, ped@label))
  expect_true(isSymmetric(H))
  expect_true(all(is.finite(H)))
  expect_equal(H[rownames(M), rownames(M)], getG(M))
  expect_equal(unname(H["6", ]), c(0, 0, 0, 1))
})

test_that("H preserves genomic relationships with one or two metafounders", {
  ped_single <- pedigree(c("0", "1", "1", "3"), c("0", "1", "1", "4"),
                         c("1", "3", "4", "5"))
  ped_two <- pedigree(c("0", "0", "1", "2", "3"),
                      c("0", "0", "1", "2", "4"),
                      c("1", "2", "3", "4", "5"))

  H_single <- getH(ped_single, M, gamma = matrix(0.2))
  H_two <- getH(ped_two, M, gamma = matrix(c(0.2, 0.05, 0.05, 0.2), 2))

  expect_identical(dimnames(H_single), list(ped_single@label, ped_single@label))
  expect_identical(dimnames(H_two), list(ped_two@label, ped_two@label))
  expect_true(isSymmetric(H_single))
  expect_true(isSymmetric(H_two))
  expect_true(all(is.finite(H_single)))
  expect_true(all(is.finite(H_two)))
  expect_equal(H_single[rownames(M), rownames(M)], getG(M))
  expect_equal(H_two[rownames(M), rownames(M)], getG(M))
})
