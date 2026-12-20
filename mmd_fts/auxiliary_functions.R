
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

  w <- rep(1 / (p - 1), p)
  w[c(1, p)] <- 1 / (2 * (p - 1))

  # Weighted functional observations

  Xw <- sweep(X, 2, sqrt(w), "*")
  Yw <- sweep(Y, 2, sqrt(w), "*")

  # Function for computing Gaussian kernel matrices

  gaussian_matrix <- function(A, B) {

    D <- outer(rowSums(A^2), rowSums(B^2), "+") -
         2 * tcrossprod(A, B)

    return(exp(-pmax(D, 0) / (2 * sigma^2)))
  }

  # Univariate Gaussian kernel matrices

  KXX <- gaussian_matrix(Xw, Xw)
  KYY <- gaussian_matrix(Yw, Yw)
  KXY <- gaussian_matrix(Xw, Yw)

  # Indices of lagged observations

  i <- (l + 1):T1
  j <- (l + 1):T2

  # First term: within X

  term1 <- mean(KXX[i, i] * KXX[i - l, i - l])

  # Second term: within Y

  term2 <- mean(KYY[j, j] * KYY[j - l, j - l])

  # Third term: between X and Y

  term3 <- mean(KXY[i, j] * KXY[i - l, j - l])

  # Squared MMD at lag l

  d2 <- term1 + term2 - 2 * term3

  return(max(d2, 0))
  
}
