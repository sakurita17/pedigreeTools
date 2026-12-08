test_that("ordinary and sparse matrices honor block sizes and global scaling", {
    set.seed(13)
    M <- matrix(sample(0:2, 9*17, TRUE), 9, 17,
                dimnames=list(paste0("a",1:9),NULL))
    seen <- list()
    blockOperation(M,function(block,cols) {seen[[length(seen)+1L]] <<- cols},5L)
    expect_equal(lengths(seen),c(5L,5L,5L,2L))
    expect_identical(unlist(seen,use.names=FALSE),seq_len(ncol(M)))
    sparse <- Matrix::Matrix(M,sparse=TRUE)
    widths <- integer()
    blockOperation(sparse,function(block,cols) {widths <<- c(widths,ncol(block));expect_true(is.matrix(block))},5L)
    expect_identical(widths,c(5L,5L,5L,2L))
    X <- matrix(rnorm(9*3),9,3)
    expect_equal(getGx(M,X,blockSize=5L),getG(M,blockSize=7L)%*%X,tolerance=1e-12)
    for (bad in list(0,-1,NA,Inf,1.5,c(1,2)))
        expect_error(blockOperation(M,function(...) NULL,bad),"block_size")
})

test_that("getGx matches the explicit formula for every centring rule", {
    set.seed(123)
    M <- matrix(sample(0:2, 9 * 17, TRUE), 9, 17, dimnames = list(letters[1:9], NULL))
    X <- matrix(rnorm(9 * 3), 9, 3)
    freq <- seq(0.1, 0.9, length.out = 17)
    for (rule in c("0.5", "observed", "alleleFreq")) {
        p <- switch(rule, "0.5" = rep(0.5, 17), observed = colMeans(M) / 2, alleleFreq = freq)
        Z <- sweep(M, 2, 2 * p)
        G <- tcrossprod(Z) / (2 * sum(p * (1 - p))) + diag(0.01, 9)
        for (block in c(1L, 5L, 17L))
            expect_equal(getGx(M, X, centred = rule, blockSize = block,
                               alleleFreq = if (rule == "alleleFreq") freq),
                         G %*% X, tolerance = 1e-12, ignore_attr = TRUE)
    }
})
