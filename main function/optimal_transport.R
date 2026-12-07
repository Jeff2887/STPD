## Description: basic functions for the paper Spherically Embedded Time Series with Unknown Trend and Periodic Components

#############################################################################################
#############################################################################################
## Basic functions for optimal transport
#############################################################################################
#############################################################################################

# - usage: SpheGeoDist(a,b)
# - Description: geodesic distance between two vectors after projecting to the sphere
# - Inputs:
#    a, b: vectors
# - Output: numeric scalar.
# - Assumptions: 'a' and 'b' have the same length.

SpheGeoDist <- function(y1,y2) {
  if (abs(length(y1) - length(y2)) > 0) {
    stop("y1 and y2 should be of the same length.")
  }
  if ( !isTRUE( all.equal(l2norm(y1),1) ) ) {
    stop("y1 is not a unit vector.")
  }
  if ( !isTRUE( all.equal(l2norm(y2),1) ) ) {
    stop("y2 is not a unit vector.")
  }
  y1 = y1 / l2norm(y1)
  y2 = y2 / l2norm(y2)
  if (sum(y1 * y2) > 1){
    return(0)
  } else if (sum(y1*y2) < -1){
    return(pi)
  } else return(acos(sum(y1 * y2)))
}

# - usage: unit_norm(a)
# - Description: project the vector to the sphere
# - Inputs:
#    a: numeric vector.
# - Output: numeric spherical vector.
# - Assumptions: NULL.

unit_norm <- function(x) x / sqrt(sum(x^2))

# - usage: geo_dist(a,b)
# - Description: geodesic distance between two spherical vectors
# - Inputs:
#    a, b: spherical vectors
# - Output: numeric scalar.
# - Assumptions: 'a' and 'b' have the same length.

geo_dist <- function(u, v) {
  val <- sum(u * v)
  val <- min(1, max(-1, val))
  acos(val)
}

# - usage: log_rotation(a,b,c)
# - Description: rotation operator given in (2.1) of the paper
# - Inputs:
#    a, b: spherical vectors
#    c: tolerance
# - Output: list of rotation operator, angle for the rotation, and basis of span. 
# - Assumptions: 'a' and 'b' have the same length.


log_rotation <- function(x, y, tol = 1e-12) { ## move x to y, mimic y-x
  x <- as.numeric(x); y <- as.numeric(y)
  stopifnot(length(x) == length(y))
  
  # ensure unit length
  x <- x / sqrt(sum(x^2))
  y <- y / sqrt(sum(y^2))
  
  cxy <- sum(x * y)
  cxy <- max(min(cxy, 1), -1)
  
  # identical or antipodal cases
  if (1 - abs(cxy) < tol) {
    if (cxy > 0) {
      return(list(L = matrix(0, length(x), length(x)), theta = 0, u1 = x, u2 = NA))
    } else {
      # antipodal: choose any unit u2 perpendicular to x
      j <- which.min(abs(x))
      e <- rep(0, length(x)); e[j] <- 1
      v <- e - sum(e * x) * x
      vn <- sqrt(sum(v^2))
      if (vn < tol) {
        if (length(x) < 2) stop("Need dimension >= 2 for antipodal case")
        v <- c(-x[2], x[1], if (length(x) > 2) rep(0, length(x) - 2) else NULL)
        vn <- sqrt(sum(v^2))
      }
      u2 <- v / vn
      theta <- pi
      Q <- tcrossprod(u2, x) - tcrossprod(x, u2)
      return(list(L = theta * Q, theta = theta, u1 = x, u2 = u2))
    }
  }
  
  # general case
  u1 <- x
  v <- y - cxy * u1
  u2 <- v / sqrt(sum(v^2))
  theta <- acos(cxy)
  Q <- tcrossprod(u2, u1) - tcrossprod(u1, u2)
  
  list(L = theta * Q, theta = theta, u1 = u1, u2 = u2)
}

# - usage: exp_from_log_rotation_predict(a,b)
# - Description: exponential operator given in (2.2) of the paper
# - Inputs:
#    a: rotation operator
#    b: angle for the rotation
# - Output: exponential map 
# - Assumptions: 'a' and 'b' have the same length.

exp_from_log_rotation_predict <- function(q,theta) {
  th <- theta
  L <- q
  if (is.null(th)) {
    eig <- eigen(L, symmetric = FALSE)
    V <- eig$vectors; D <- diag(exp(eig$values))
    Re(V %*% D %*% solve(V))
  } else {
    I <- diag(nrow(L))
    K <- L / max(th, 1e-16)
    I + sin(th) * K + (1 - cos(th)) * (K %*% K)
  }
}
