# ─── Shared test data ─────────────────────────────────────────────────────────

# 26-animal pedigree with 14 genotyped individuals
#  Animals 1-14: founders (sire = dam = 0).
#  Animals 15-26: have parents from 1-14.
#  Animals 13-26: genotyped (10 SNPs).

# Pedigree without metafounders 
ped <- pedigree(
  sire  = c(rep(0, 14), 13, 15, 15, 14, 14, 14,  1, 14, 14, 14, 14, 14),
  dam   = c(rep(0, 14),  4,  2,  5,  6,  9,  9,  3,  8, 11, 10,  7, 12),
  label = as.character(1:26)
)

# Pedigree with single metafounder
ped_single <- pedigree(
  sire  = c(0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 13, 15, 15, 14, 14, 14,  1, 14, 14, 14, 14, 14),
  dam   = c(0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 4,  2,  5,  6,  9,  9,  3,  8, 11, 10,  7, 12),
  label = as.character(1:27)
)

# Pedigree with two metafounders
ped_two <- pedigree(
  sire  = c(0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 13, 15, 15, 14, 14, 14,  1, 14, 14, 14, 14, 14),
  dam   = c(0, 0, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 4,  2,  5,  6,  9,  9,  3,  8, 11, 10,  7, 12),
  label = as.character(1:28)
)

M <- matrix(c(
  2, 0, 1, 1, 0, 0, 0, 2, 1, 2,  
  1, 0, 0, 0, 0, 2, 0, 2, 1, 0,  
  1, 1, 2, 1, 1, 0, 0, 2, 1, 2,  
  0, 0, 2, 1, 0, 1, 0, 2, 2, 1,  
  0, 1, 1, 2, 0, 0, 0, 2, 1, 2,  
  1, 1, 0, 1, 0, 2, 0, 2, 2, 1,  
  0, 0, 1, 1, 0, 2, 0, 2, 2, 0,  
  0, 1, 1, 0, 0, 1, 0, 2, 2, 0,  
  2, 0, 0, 0, 0, 1, 2, 2, 1, 2,  
  0, 0, 0, 1, 1, 2, 0, 2, 0, 0,  
  0, 1, 1, 0, 0, 1, 0, 2, 2, 1,  
  1, 0, 0, 0, 1, 1, 0, 2, 0, 0,  
  0, 0, 0, 1, 1, 2, 0, 2, 1, 0,  
  1, 0, 1, 1, 0, 2, 0, 1, 0, 0   
), nrow = 14L, byrow = TRUE,
dimnames = list(as.character(13:26), paste0("SNP", 1:10)))


# single gamma
gamma_single <- matrix(0.2)
gamma_two <- matrix(c(0.01, 0.05, 0.05, 0.02), 2, 2)



# Legarra's Julia code 
#function computeG(M::Array{<:AbstractFloat,2})
#    nsnp=size(M,2)
#    nanim=size(M,1)
#    observed=fill(0,nanim)
#    for i in 1:nanim
#        observed[i]=count(M[i,:].<2.5)
#    end
#    Mtemp=M .- 1.0
#    # missing 
#    Mtemp[M .> 2.5] .= 0.0
#    G=(Mtemp)*(Mtemp)'
#    for i in 1:nanim
#        for j in 1:nanim
#            G[i,j]=G[i,j]*sqrt((2.0/observed[i])*(2.0/observed[j]))
#        end
#    end
#    G
#end

genotyped     <- as.character(13:26)
non_genotyped <- as.character(1:12)


# ─── getG ──────────────────────────────────────────────────────────────────────

test_that("getG and getGx matches Legarra's Julia code", {

  method <- "VR1"
  centred <- "0.5"
  epsilon <- 0.01
  G <- getG(M, method = method, centred = centred, epsilon = epsilon)
  GExp <- matrix(c(
  1.4000, 0.4000, 0.8000, 0.6000, 0.8000, 0.4000, 0.2000, 0.2000, 0.8000, 0.0000, 0.4000, 0.4000, 0.0000, 0.2000,      
  0.4000, 1.6000, -0.2000, 0.6000, 0.0000, 1.0000, 1.2000, 1.0000, 0.6000, 1.2000, 0.8000, 1.2000, 1.2000, 1.0000,   
  0.8000, -0.2000, 1.0000, 0.6000, 0.8000, 0.0000, 0.0000, 0.2000, 0.0000, -0.2000, 0.4000, 0.0000, -0.2000, -0.2000,  
  0.6000, 0.6000, 0.6000, 1.4000, 0.8000, 0.6000, 1.2000, 1.0000, 0.0000, 0.4000, 1.0000, 0.2000, 0.6000, 0.4000,     
  0.8000, 0.0000, 0.8000, 0.8000, 1.4000, 0.4000, 0.4000, 0.4000, 0.0000, 0.2000, 0.6000, 0.0000, 0.2000, 0.0000,      
  0.4000, 1.0000, 0.0000, 0.6000, 0.4000, 1.2000, 1.0000, 0.8000, 0.4000, 0.6000, 0.8000, 0.4000, 0.8000, 0.4000,      
  0.2000, 1.2000, 0.0000, 1.2000, 0.4000, 1.0000, 1.6000, 1.2000, 0.0000, 1.0000, 1.0000, 0.6000, 1.2000, 0.8000,      
  0.2000, 1.0000, 0.2000, 1.0000, 0.4000, 0.8000, 1.2000, 1.4000, 0.0000, 0.6000, 1.2000, 0.6000, 0.8000, 0.4000,  
  0.8000, 0.6000, 0.0000, 0.0000, 0.0000, 0.4000, 0.0000, 0.0000, 1.6000, 0.0000, 0.2000, 0.4000, 0.0000, 0.0000,  
  0.0000, 1.2000, -0.2000, 0.4000, 0.2000, 0.6000, 1.0000, 0.6000, 0.0000, 1.6000, 0.4000, 1.2000, 1.4000, 1.0000,  
  0.4000, 0.8000, 0.4000, 1.0000, 0.6000, 0.8000, 1.0000, 1.2000, 0.2000, 0.4000, 1.2000, 0.4000, 0.6000, 0.2000,  
  0.4000, 1.2000, 0.0000, 0.2000, 0.0000, 0.4000, 0.6000, 0.6000, 0.4000, 1.2000, 0.4000, 1.4000, 1.0000, 0.8000, 
  0.0000, 1.2000, -0.2000, 0.6000, 0.2000, 0.8000, 1.2000, 0.8000, 0.0000, 1.4000, 0.6000, 1.0000, 1.4000, 0.8000,  
  0.2000, 1.0000, -0.2000, 0.4000, 0.0000, 0.4000, 0.8000, 0.4000, 0.0000, 1.0000, 0.2000, 0.8000, 0.8000, 1.2000  
  ), nrow = 14L, ncol = 14L, dimnames = list(as.character(13:26), as.character(13:26)))
  diag(GExp) <- diag(GExp) + epsilon

  set.seed(20240520)
  X <- matrix(rnorm(nrow(M) * 3L), nrow = nrow(M), dimnames = list(rownames(M), NULL))
  GxExplicit <- G %*% X
  GxImplicit <- pedigreeTools:::getGx(M, X, centred = centred, epsilon = epsilon)

  expect_equal(unname(G), unname(GExp), tolerance = 1e-8)
  expect_equal(GxImplicit,  GxExplicit, tolerance = 1e-10)
  expect_identical(rownames(G), rownames(M))
  expect_identical(colnames(G), rownames(M))
})

# ─── getH and getHx ──────────────────────────────────────────────────────────────────────

test_that("getH without gamma", {

  epsilon <- 0.01

  A   <- as.matrix(getA(ped))
  A22 <- A[genotyped, genotyped, drop = FALSE]
  G   <- getG(M, centred = "0.5", method = "VR1", epsilon = epsilon)

  H <- A +
    A[, genotyped, drop = FALSE] %*%
    solve(A22) %*%
    (G - A22) %*%
    solve(A22) %*%
    A[genotyped, , drop = FALSE]
  dimnames(H) <- list(ped@label, ped@label)

  HExplicit <- getH(ped, M, gamma = NULL, centred = "0.5", epsilon = epsilon)

  expect_equal(H, HExplicit, tolerance = 1e-8)
  expect_identical(rownames(HExplicit), ped@label)
  expect_identical(colnames(HExplicit), ped@label)
})

test_that("getH with single gamma", {

  epsilon <- 0.01

  A   <- as.matrix(getA(ped_single, gamma_single))
  A22 <- A[genotyped, genotyped, drop = FALSE]
  G   <- getG(M, centred = "0.5", method = "VR1", epsilon = epsilon)

  H <- A +
    A[, genotyped, drop = FALSE] %*%
    solve(A22) %*%
    (G - A22) %*%
    solve(A22) %*%
    A[genotyped, , drop = FALSE]
  dimnames(H) <- list(ped_single@label, ped_single@label)

  HExplicit <- getH(ped_single, M, gamma = gamma_single, centred = "0.5", epsilon = epsilon)

  expect_equal(H, HExplicit, tolerance = 1e-8)
  expect_identical(rownames(HExplicit), ped_single@label)
  expect_identical(colnames(HExplicit), ped_single@label)
})


test_that("getH with two metafounders", {

  epsilon <- 0.01

  A   <- as.matrix(getA(ped_two, gamma_two))
  A22 <- A[genotyped, genotyped, drop = FALSE]
  G   <- getG(M, centred = "0.5", method = "VR1", epsilon = epsilon)

  H <- A +
    A[, genotyped, drop = FALSE] %*%
    solve(A22) %*%
    (G - A22) %*%
    solve(A22) %*%
    A[genotyped, , drop = FALSE]
  dimnames(H) <- list(ped_two@label, ped_two@label)

  HExplicit <- getH(ped_two, M, gamma = gamma_two, centred = "0.5", epsilon = epsilon)

  expect_equal(H, HExplicit, tolerance = 1e-8)
  expect_identical(rownames(HExplicit), ped_two@label)
  expect_identical(colnames(HExplicit), ped_two@label)
})


test_that("VR1 and VR2 match independent marker-wise calculations", {
  m <- matrix(c(0, 1, 2, 2, 1, 1, 0, 0, 2), 3,
              dimnames = list(letters[1:3], NULL))
  for (centering in c("0.5", "observed", "alleleFreq")) {
    p <- switch(centering, "0.5" = rep(.5, 3), observed = colMeans(m) / 2,
                alleleFreq = c(.2, .4, .7))
    args <- list(M = m, centred = centering, epsilon = .03)
    if (centering == "alleleFreq") args$alleleFreq <- p
    z <- sweep(m, 2, 2 * p)
    for (method in c("VR1", "VR2")) {
      expected <- matrix(0, 3, 3)
      for (j in 1:3) {
        scale <- if (method == "VR1") 2 * sum(p * (1 - p)) else 6 * p[j] * (1 - p[j])
        expected <- expected + outer(z[, j], z[, j]) / scale
      }
      diag(expected) <- diag(expected) + .03
      dimnames(expected) <- list(rownames(m), rownames(m))
      expect_equal(do.call(getG, c(args, list(method = method))), expected)
    }
    x <- matrix(1:6, 3, dimnames = list(rownames(m), c("x", "y")))
    expect_equal(do.call(getGx, c(args, list(X = x))), do.call(getG, args) %*% x)
  }
  expect_equal(getG(m, alleleFreq = c(.2, .4, .7)),
               getG(m, centred = "alleleFreq", alleleFreq = c(.2, .4, .7)))
  expect_null(rownames(getG(unname(m))))
  expect_null(colnames(getG(unname(m))))
  expect_equal(getG(m[, 1, drop = FALSE]),
               2 * tcrossprod(m[, 1, drop = FALSE] - 1) + diag(.01, 3))
})

test_that("getGx handles vectors, sparse matrices and mean-imputed missing values", {
  m <- matrix(c(0, NA, 2, 1, 2, 0), 3, dimnames = list(letters[1:3], NULL))
  x <- c(1, 2, 4)
  for (centering in c("0.5", "observed")) {
    p <- if (centering == "0.5") rep(.5, 2) else colMeans(m, na.rm = TRUE) / 2
    z <- sweep(m, 2, 2 * p)
    z[is.na(z)] <- 0
    expected <- (tcrossprod(z) / (2 * sum(p * (1 - p))) + diag(.01, 3)) %*% x
    expect_equal(getGx(m, x, centred = centering), expected)
    expect_equal(getGx(Matrix::Matrix(m, sparse = TRUE), x, centred = centering), expected)
  }
  expect_error(getGx(m, x, na.rm = FALSE), "NA values")
  expect_error(getGx(m, x, centred = "observed", na.rm = FALSE), "NA values")
  m[, 1] <- NA
  expect_error(getGx(m, x, centred = "observed"), "frequencies contain NA")
})

test_that("genomic input validation rejects invalid coding, frequencies and dimensions", {
  m <- matrix(c(0, 1, 2, 1), 2, dimnames = list(c("a", "b"), NULL))
  for (fun in list(function(...) getG(...), function(...) getGx(..., X = diag(2)))) {
    expect_error(fun(m, centred = "alleleFreq"), "must be supplied")
    expect_error(fun(m, alleleFreq = "bad"), "numeric vector")
    expect_error(fun(m, centred = "observed", alleleFreq = c(.2, .3)), "centred must be")
    expect_error(fun(m, alleleFreq = .2), "length")
    expect_error(fun(m, alleleFreq = c(-.1, .2)), "between 0 and 1")
    expect_error(fun(m, alleleFreq = c(NA, .2)), "NA|between 0 and 1")
    expect_error(fun(m, alleleFreq = c(0, 0)), "positive scaling denominator")
    for (eps in list(0, -1, NA_real_, c(.1, .2), "bad")) {
      expect_error(fun(m, epsilon = eps), "epsilon")
    }
    bad <- m
    bad[1, 1] <- 3
    expect_error(fun(bad), "coded as 0, 1, or 2")
  }
  expect_error(getG(m, method = "VR2", alleleFreq = c(0, .5)), "strictly between")
  expect_error(getG(matrix("a", 2, 2)), "numeric matrix")
  m[1, 1] <- NA
  expect_error(getG(m), "NA values")
  expect_error(getGx(m, 1:3), "must match")
  expect_error(getGx(m, 1:2, na.rm = NA), "na.rm")
  for (ids in list(c("a", "a"), c("", "b"), c(NA, "b"))) {
    rownames(m) <- ids
    expect_error(getG(m), "rownames")
  }
})

test_that("getHx matches explicit H for partial and complete genotyping", {
  p <- pedigree(c(0, 0, 1, 3), c(0, 0, 2, 2), 1:4)
  m <- matrix(c(0, 1, 2, 1, 2, 0, 1, 2, 0, 2, 1, 1), 4,
              dimnames = list(p@label, NULL))
  x <- matrix(seq_len(8), 4, dimnames = list(p@label, c("x", "y")))
  for (ids in list(c("4", "2"), p@label, "3")) {
    for (centering in c("0.5", "observed", "alleleFreq")) {
      args <- list(centred = centering)
      if (centering == "alleleFreq") args$alleleFreq <- c(.2, .4, .7)
      geno <- m[ids, , drop = FALSE]
      h <- do.call(getH, c(list(ped = p, M = geno), args))
      hx <- do.call(getHx, c(list(Li = getLInv(p), M = geno, X = x,
                                 genotyped = ids, non_genotyped = setdiff(p@label, ids)), args))
      expect_equal(hx, h %*% x, tolerance = 1e-10)
      expect_equal(h[ids, ids, drop = FALSE], do.call(getG, c(list(M = geno), args)))
      expect_equal(h, t(h))
    }
  }
  expect_equal(getHx(getLInv(p), m, 1:4, p@label, character()), getH(p, m) %*% (1:4))
  expect_error(getH(p, NULL), "M must be provided")
  expect_error(getH(p, unname(m)), "rownames")
  rownames(m)[1] <- "unknown"
  expect_error(getH(p, m), "Unknown IDs")
  expect_error(getHx(getLInv(p), m, matrix(1, 3, 1), p@label, character()), "nrow")
  rownames(x) <- rev(p@label)
  expect_error(getHx(getLInv(p), m, x, p@label, character()), "identical")
})

test_that("marker chunks including a short last block preserve genomic results", {
  m <- matrix(rep(c(0, 1, 2, 1, 0), 3), 3,
              dimnames = list(letters[1:3], NULL))
  x <- matrix(1:6, 3)
  # Matrix-backed test double for the file-backed dispatch; it deliberately
  # retains matrix indexing so no optional bigmemory dependency is required.
  blocked <- m
  class(blocked) <- c("big.matrix", class(m))
  wrapped <- pedigreeTools:::block_genotype_matrix(blocked, rownames(m), ncol(m))
  for (size in c(1L, 2L, 10L)) {
    for (centering in c("0.5", "observed")) {
      for (method in c("VR1", "VR2")) {
        expect_equal(getG(blocked, centred = centering, method = method, blockSize = size),
                     getG(m, centred = centering, method = method))
      }
      expect_equal(getGx(wrapped, x, centred = centering, blockSize = size),
                   getG(m, centred = centering) %*% x)
    }
  }
})

test_that("getHx agrees with H for positive definite metafounder relationships", {
  for (nmf in 1:2) {
    p <- if (nmf == 1) pedigree(c(0, 1, 1, 2), c(0, 1, 1, 3), 1:4) else
      pedigree(c(0, 0, 1, 2, 3), c(0, 0, 1, 2, 4), 1:5)
    gamma <- if (nmf == 1) matrix(.3) else matrix(c(.4, .1, .1, .3), 2)
    ids <- tail(p@label, 2)
    m <- matrix(c(0, 1, 2, 1, 2, 0), 2, dimnames = list(ids, NULL))
    x <- matrix(seq_len(length(p@label) * 2), length(p@label),
                dimnames = list(p@label, c("x", "y")))
    expect_equal(getHx(getLInv(p, gamma), m, x, ids, setdiff(p@label, ids)),
                 getH(p, m, gamma) %*% x, tolerance = 1e-10)
  }
})
