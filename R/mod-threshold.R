
#' Estimate optimal classification thresholds from data
#'
#' Uses kernel density estimation to find the antimode (valley) between
#' the low-probability (canonical) and high-probability (modified) peaks.
#'
#' @param x A data.frame with a 'probability' column, or numeric vector of probabilities
#' @param method Method to use: "density" (kernel density antimode) or "quantile" (simple quantile-based)
#' @param min_sep Minimum separation between meth_thresh and can_thresh (prevents overfitting)
#' @return A list with meth_thresh and can_thresh values
#' @keywords internal
auto_threshold <- function(x, method = "density", min_sep = 0.2) {
  probs <- if (is.data.frame(x)) x$probability else x
  probs <- probs[!is.na(probs)]

  if (length(probs) < 50) {
    warning("Insufficient data for auto-threshold (< 50 points), using defaults")
    return(list(meth_thresh = 0.8, can_thresh = 0.8))
  }

  if (method == "density") {
    dens <- density(probs, from = 0, to = 1, n = 512)
    y <- dens$y
    x_vals <- dens$x

    local_minima <- which(diff(sign(diff(y))) > 0) + 1

    if (length(local_minima) < 1) {
      warning("Could not find bimodal distribution, using default thresholds")
      return(list(meth_thresh = 0.8, can_thresh = 0.8))
    }

    deepest_minima <- local_minima[which.min(y[local_minima])]
    antimode <- x_vals[deepest_minima]

    left_minima <- local_minima[local_minima < deepest_minima]
    if (length(left_minima) > 0) {
      left_deepest <- left_minima[which.min(y[left_minima])]
      # Select the more conservative (leftmost) of the two valley-derived
      # thresholds.  Previously used max() which was a no-op since left_minima
      # always has smaller x-values than deepest_minima.
      antimode <- min(antimode, x_vals[left_deepest])
    }

  } else {
    q25 <- quantile(probs, 0.25)
    q75 <- quantile(probs, 0.75)
    antimode <- unname(q25 + 0.5 * (q75 - q25))
  }

  # Place an ambiguous band of width `min_sep` symmetrically around the
  # antimode. Classification uses: canonical if prob <= 1 - can_thresh,
  # modified if prob >= meth_thresh. So the canonical upper edge is
  # antimode - min_sep/2 and the modified lower edge is antimode + min_sep/2.
  half <- min_sep / 2
  meth_thresh <- antimode + half
  can_thresh  <- 1 - (antimode - half)

  meth_thresh <- max(0.5, min(0.99, meth_thresh))
  can_thresh <- max(0.5, min(0.99, can_thresh))

  list(meth_thresh = meth_thresh, can_thresh = can_thresh)
}
