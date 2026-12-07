## Description: basic functions for the paper Spherically Embedded Time Series with Unknown Trend and Periodic Components

#############################################################################################
#############################################################################################
## Basic functions for simulated data generation
#############################################################################################
#############################################################################################

# - usage: rSkewSym(a,b)
# - Description: random rotation operator generation
# - Inputs:
#    a: dimension of sphere
#    b: concertration parameter for von-Mises Fisher distribution
# - Output: rotation operator
# - Assumptions: NULL.

rSkewSym <- function(d,kappa) {
  m2 <- c(1:d) / sqrt(sum((c(1:d))^2))
  m1 <- rmovMF(1, kappa*m2)
  opt_trans <- log_rotation(m2,m1) 
  M <- opt_trans$L
  return(M)
}


# - usage: AR_generate_function_plot(a,b,c,d,e)
# - Description: spherical AR generation for the data generation plot based on (3.8) in the paper 
# - Inputs:
#    a: seed
#    b: sample size
#    c: dimension of sphere
#    d: AR coefficient
#    e: burnin number
# - Output: list of skew-symmetric operators 
# - Assumptions: NULL.

AR_generate_function_plot <- function(seed_set, sample_size, d, coef,burnin=500) {
  set.seed(seed_set)
  matrix_mean <- 0 
  matrix_list <- lapply(1:3, function(i) rSkewSym(d, d^3))
  for (t in 4:(sample_size + burnin + 3)) {
    matrix_list[[t]] <- matrix_mean + coef[1] * (matrix_list[[t-1]] - matrix_mean) +
      coef[2] * (matrix_list[[t-2]] - matrix_mean) + coef[3] * (matrix_list[[t - 3]] - matrix_mean) + rSkewSym(d, d^4)
  }
  return(matrix_list[(4 + burnin):(sample_size + burnin + 3)])
}

# - usage: AR_generate_function(a,b,c,d,e)
# - Description: spherical AR generation for the simulation based on (3.8) in the paper 
# - Inputs:
#    a: seed
#    b: sample size
#    c: dimension of sphere
#    d: AR coefficient
#    e: burnin number
# - Output: list of skew-symmetric operators 
# - Assumptions: NULL.

AR_generate_function <- function(seed_set, sample_size, d, coef,burnin=500) {
  set.seed(seed_set)
  matrix_mean <- 0 
  matrix_list <- lapply(1:length(coef), function(i) rSkewSym(d, 5*d))
  for (t in (length(coef)+1):(sample_size + burnin + length(coef))) {
    matrix_save <- matrix_mean
    for (coef_num in 1:length(coef)) {
      matrix_save <- matrix_save + coef[coef_num] * (matrix_list[[t-coef_num]] - matrix_mean)
    }
    matrix_list[[t]] <- matrix_save + rSkewSym(d, 20*d)
  }
  return(matrix_list[(length(coef) + 1 + burnin):(sample_size + burnin + length(coef))])
}


# - usage: intrinsic_mean_sphere(a,b,c)
# - Description: Frechet mean calculation
# - Inputs:
#    a: matrix of spherical data
#    b: tolerence
#    c: maximum number of iterations
# - Output: numeric spherical vector
# - Assumptions: NULL. 

intrinsic_mean_sphere <- function(y, tol = 1e-8, max_iter = 1000) {
  n <- nrow(y)
  d <- ncol(y)
  
  # Initialize with extrinsic mean
  mu <- colSums(y)
  mu <- mu / sqrt(sum(mu^2))
  
  for (iter in 1:max_iter) {
    tangent_sum <- rep(0, d)
    for (i in 1:n) {
      theta <- acos(sum(mu * y[i,]))
      if (theta > 1e-12) {
        tangent <- (theta / sin(theta)) * (y[i,] - cos(theta) * mu)
        tangent_sum <- tangent_sum + tangent
      }
    }
    tangent_mean <- tangent_sum / n
    norm_t <- sqrt(sum(tangent_mean^2))
    
    # Check convergence
    if (norm_t < tol) break
    
    # Update mu using exponential map
    mu <- cos(norm_t) * mu + sin(norm_t) * (tangent_mean / norm_t)
  }
  
  return(mu)
}

# - usage: norm_vec(a)
# - Description: spherical norm calculation
# - Inputs:
#    a: numeric spherical vector.
# - Output: numeric scalar.
# - Assumptions: NULL.

norm_vec <- function(x) {
  sqrt(sum(x^2))
}


# - usage: get_rotation_matrix(a,b)
# - Description: rotation operator given in (2.1) of the paper
# - Inputs:
#    a, b: spherical vectors
# - Output: rotation operator
# - Assumptions: 'a' and 'b' have the same length.

get_rotation_matrix <- function(g1, g3) { ## g3-g1
  p <- length(g1)
  theta <- geo_dist(g1, g3)
  
  # If g1 and g3 are effectively the same, return Identity
  if (theta < 1e-10) {
    return(diag(p))
  }
  
  u1 <- g1
  proj <- g3 - sum(g3 * u1) * u1
  u2 <- proj / norm_vec(proj)
  Q <- (u2 %*% t(u1)) - (u1 %*% t(u2))
  Q2 <- Q %*% Q
  I <- diag(p)
  R <- I + sin(theta) * Q + (1 - cos(theta)) * Q2
  
  return(R)
}

# - usage: periodic_component_function(a,b,c)
# - Description: periodic component generation for simulation
# - Inputs:
#    a: sample size
#    b: dimension of sphere
#    c: period
# - Output: numeric matrix 
# - Assumptions: NULL.

periodic_component_function <- function(sample_size,d,period){
  ## ensure the intrinsice mean of g(t) over a period is exactly mu
  mu <- c(1:d) / sqrt(sum((c(1:d))^2))
  
  raw_basis <- pracma::nullspace(t(mu))
  u <- raw_basis[, 1]
  v <- raw_basis[, 2]
  theta <- 0.3 
  
  # 4. Construct the points g(1)...g(12)
  g_period <- matrix(0, nrow = period, ncol = d)
  for (t in 1:period) {
    phi <- 2 * pi * (t / period)
    g_period[t, ] <- cos(theta) * mu + sin(theta) * (cos(phi) * u + sin(phi) * v)
  }
  return(g_period)
}

# - usage: period_generate_funtion(a)
# - Description: periodic spherical time series generation
# - Inputs:
#    a: list of skew-symmetric operators 
# - Output: numeric matrix 
# - Assumptions: NULL.

period_generate_funtion <- function(AR_list){
  sample_size <- length(AR_list)
  d <- dim(AR_list[[1]])[1]
  sphere_matrix <- matrix(NA,nrow = sample_size,ncol = d)
  mu <- c(1:d) / sqrt(sum((c(1:d))^2))
  
  ## get R_t^{(2)}
  for (t in 1:sample_size) {
    angle_n <- sqrt(sum((AR_list[[t]] %*% mu)^2))
    sphere_matrix[t,] <- exp_from_log_rotation_predict(AR_list[[t]] ,angle_n) %*% mu
  }
  
  ## get R_t^{(1)}
  periodic_function_matrix <- periodic_component_function(sample_size,d,period=12)
  
  for (t in 1:sample_size) {
    current_ind <- t + 12 - floor((t + 12 - 1)/12) * 12
    sphere_matrix[t,] <- get_rotation_matrix(mu,periodic_function_matrix[current_ind,]) %*% sphere_matrix[t,]
  }
  
  return(sphere_matrix)
}

# - usage: trend_component_function(a,b,c,d)
# - Description: trend component generation
# - Inputs:
#    a: scaled time point
#    b: sphere dimension
#    c: spherical vector indices for trend generation
#    d: scale of trend
# - Output: spherical vector
# - Assumptions: NULL.

trend_component_function <- function(u, d, inc_idx = c(1,2,3), A = 0.6) {
  # intrinsic mean
  mu <- c(1:d) / sqrt(sum((c(1:d))^2))
  
  # project onto tangent space at mu
  proj_tangent <- function(v) {
    v - sum(v * mu) * mu
  }
  
  # trend direction: increasing in inc_idx
  trend_raw <- rep(0, d)
  trend_raw[inc_idx] <- 1
  v_dir <- proj_tangent(trend_raw)
  v_dir <- v_dir / sqrt(sum(v_dir^2))
  
  v <- A * (u - 0.5) * v_dir
  
  # exponential map on sphere
  nv <- sqrt(sum(v^2))
  if (nv < 1e-10) return(mu)
  
  cos(nv) * mu + sin(nv) * v / nv
}

# - usage: trend_generate_funtion(a)
# - Description: spherical time series with trend generation
# - Inputs:
#    a: numeric matrix of spherical data
# - Output: numeric matrix 
# - Assumptions: NULL.

trend_generate_funtion <- function(period_matrix){
  sample_size <- nrow(period_matrix)
  d <- ncol(period_matrix)
  
  mu <- c(1:d) / sqrt(sum((c(1:d))^2))
  
  u_grid <- (1:sample_size) / sample_size
  
  trend_function_matrix <- t(sapply(u_grid, trend_component_function,
                                    d,
                                    inc_idx = c(1,2,3),
                                    A = 0.6))
  
  
  y_matrix <- matrix(NA,nrow = sample_size,ncol = d)
  for (t in 1:sample_size) {
    y_matrix[t,] <- get_rotation_matrix(mu,trend_function_matrix[t,]) %*% period_matrix[t,]
  }
  
  return(y_matrix)
}

