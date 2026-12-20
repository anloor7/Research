
# Function to obtain the bandwidth parameter in the Gaussian kernel using the median heuristic

select_sigma_fts <- function(FTS, lags = 1, max_obs = 1000) {

  p <- ncol(FTS[[1]])

  # Trapezoidal integration weights
  w <- c(0.5, rep(1, p - 2), 0.5)/(p - 1)

  distances <- lapply(lags, function(l) {

    # Pool lagged functional pairs from all FTS
    Z <- do.call(rbind, lapply(FTS, function(X) {

      T <- nrow(X)

      cbind(X[(l+1):T, , drop = FALSE],
            X[1:(T-l), , drop = FALSE])
    }))

    # Random subsampling to reduce computational cost
    if (nrow(Z) > max_obs) {
      Z <- Z[sample(nrow(Z), max_obs), , drop = FALSE]
    }

    # Incorporate trapezoidal integration weights
    Z <- sweep(Z, 2, rep(sqrt(w), 2), "*")

    # Pairwise L2 distances
    as.vector(dist(Z))
  })

  # Median heuristic
  sigma <- median(unlist(distances))

  return(sigma)
}


d_l_squared <- function(X, Y, l, sigma) {

  T1 <- nrow(X)
  T2 <- nrow(Y)
  p <- ncol(X)

  # Trapezoidal integration weights

  w <- c(0.5, rep(1, p - 2), 0.5) / (p - 1)

  # Weighted functional observations

  Xw <- sweep(X, 2, sqrt(w), "*")
  Yw <- sweep(Y, 2, sqrt(w), "*")

  # Precompute squared norms

  sx <- rowSums(Xw^2)
  sy <- rowSums(Yw^2)

  # Univariate Gaussian kernel matrices

  KXX <- exp(-pmax(outer(sx, sx, "+") -
                   2 * tcrossprod(Xw), 0) / (2 * sigma^2))

  KYY <- exp(-pmax(outer(sy, sy, "+") -
                   2 * tcrossprod(Yw), 0) / (2 * sigma^2))

  KXY <- exp(-pmax(outer(sx, sy, "+") -
                   2 * tcrossprod(Xw, Yw), 0) / (2 * sigma^2))

  # Compute squared MMD for each lag

  d2 <- vapply(l, function(h) {

    # Indices of lagged observations

    i <- (h + 1):T1
    j <- (h + 1):T2

    # Within-series terms

    term1 <- mean(KXX[i, i] * KXX[i - h, i - h])

    term2 <- mean(KYY[j, j] * KYY[j - h, j - h])

    # Between-series term

    term3 <- mean(KXY[i, j] * KXY[i - h, j - h])

    return(max(term1 + term2 - 2 * term3, 0))

  }, numeric(1))

  return(d2)

}
