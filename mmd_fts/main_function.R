
# This function computes the MMD-based dissimilarity between two functional time series
#
# Input parameters:
# X, Y: matrices representing two functional time series, with rows
# corresponding to time points and columns to discretization points
# lags: vector of lags of interest
# sigma: bandwidth parameter of the Gaussian kernel
#
# Output:
# MMD-based dissimilarity between X and Y

mmd_distance <- function(X, Y, lags, sigma) {

  # Squared MMD discrepancies at each lag

  d2 <- vapply(lags, function(l) {
    d_l_squared(X, Y, l, sigma)
  }, numeric(1))

  # Aggregate the lag-specific discrepancies

  return(sqrt(mean(d2)))

}

# Note: To implement the proposed clustering approach, the pairwise
# dissimilarity matrix computed using mmd_distance() should be supplied
# as input to the pam() function from the cluster package, with diss = TRUE
