## Description: basic functions for the paper Spherically Embedded Time Series with Unknown Trend and Periodic Components

#############################################################################################
#############################################################################################
## AR model fitting
#############################################################################################
#############################################################################################

# - usage: get_spherical_residuals(a,b,c)
# - Description: spherical residual based on spherical removal operation
# - Inputs:
#    a,b,c: numric spherical vector
# - Output: numric spherical vector
# - Assumptions: lengths of a and b are the same

get_spherical_residuals <- function(Y, M1, mu = NULL) {
  
  if (is.null(mu)) {
    mu <- intrinsic_mean_sphere(Y)
  }
  
  n <- nrow(Y)
  p <- ncol(Y)
  residuals <- matrix(NA, nrow = n, ncol = p)
  
  for (t in 1:n) {
    y_t <- Y[t, ]
    m_t <- M1[t, ]
    
    R <- get_rotation_matrix(g1 = m_t, g3 = mu)
    
    res_t <- R %*% y_t
    
    residuals[t, ] <- as.vector(res_t)
  }
  
  return(list(residuals = residuals, mu = mu))
}




# - usage: AR_fit_function(a,b)
# - Description: spherical AR coefficient estimation
# - Inputs:
#    a: numeric matric of spherical data
#    b: spherical AR order
# - Output: list of AR coefficient estimation and the intercept estimation
# - Assumptions: NULL


AR_fit_function <- function(residual_sphere_matrix,AR_order){
  sample_size <- nrow(residual_sphere_matrix)
  d <- ncol(residual_sphere_matrix)
  
  mu <- intrinsic_mean_sphere(residual_sphere_matrix)
  T_list <- list()
  for (t in 1:sample_size) {
    opt_trans <- log_rotation(mu,residual_sphere_matrix[t,]) ## m1-m2
    T_list[[t]] <- opt_trans$L
  }
  # 1. Estimate the sample mean operator
  mu_T_hat <- Reduce("+", T_list) / sample_size
  T_centered <- lapply(T_list, function(x) x - mu_T_hat)
  # 2. Compute sample autocovariances lambda_k
  get_lambda_k <- function(k) {
    if (k == 0) {
      sum_val <- sum(sapply(T_centered, function(x) sum(x * x)))
      return(sum_val / sample_size)
    }
    
    sum_val <- 0
    for (t in 1:(sample_size - k)) {
      sum_val <- sum_val + sum(T_centered[[t]] * T_centered[[t + k]])
    }
    return(sum_val / (sample_size - k))
  }
  
  # Compute lambdas from 0 to p
  lambdas <- sapply(0:AR_order, get_lambda_k)
  
  # 3. Construct the Yule-Walker system
  Gamma_matrix <- matrix(0, nrow = AR_order, ncol = AR_order)
  for (i in 1:AR_order) {
    for (j in 1:AR_order) {
      Gamma_matrix[i, j] <- lambdas[abs(i - j) + 1]
    }
  }
  
  rhs_vector <- lambdas[2:(AR_order + 1)]
  
  # 4. Solve for alpha coefficients
  alpha_hat <- solve(Gamma_matrix) %*% rhs_vector
  return(list(alpha_hat,mu_T_hat))
}

# - usage: difference_AR_fit_function(a,b)
# - Description: differencing-based spherical AR coefficient estimation
# - Inputs:
#    a: numeric matric of spherical data
#    b: spherical AR order
# - Output: list of AR coefficient estimation and the intercept estimation
# - Assumptions: NULL

difference_AR_fit_function <- function(residual_sphere_matrix,AR_order){
  sample_size <- nrow(residual_sphere_matrix)-1
  d <- ncol(residual_sphere_matrix)
  
  T_list <- list()
  for (t in 1:sample_size) {
    opt_trans <- log_rotation(residual_sphere_matrix[t,],residual_sphere_matrix[(t+1),]) ## m1-m2
    T_list[[t]] <- opt_trans$L
  }
  # 1. Estimate the sample mean operator
  mu_T_hat <- Reduce("+", T_list) / sample_size
  T_centered <- lapply(T_list, function(x) x - mu_T_hat)
  # 2. Compute sample autocovariances lambda_k
  # Using the Frobenius inner product for matrices (corresponds to H \otimes H)
  # cite: 137, 209
  get_lambda_k <- function(k) {
    if (k == 0) {
      sum_val <- sum(sapply(T_centered, function(x) sum(x * x)))
      return(sum_val / sample_size)
    }
    
    sum_val <- 0
    for (t in 1:(sample_size - k)) {
      sum_val <- sum_val + sum(T_centered[[t]] * T_centered[[t + k]])
    }
    return(sum_val / (sample_size - k))
  }
  
  # Compute lambdas from 0 to p
  lambdas <- sapply(0:AR_order, get_lambda_k)
  
  # 3. Construct the Yule-Walker system
  Gamma_matrix <- matrix(0, nrow = AR_order, ncol = AR_order)
  for (i in 1:AR_order) {
    for (j in 1:AR_order) {
      Gamma_matrix[i, j] <- lambdas[abs(i - j) + 1]
    }
  }
  
  rhs_vector <- lambdas[2:(AR_order + 1)]
  
  # 4. Solve for alpha coefficients
  alpha_hat <- solve(Gamma_matrix) %*% rhs_vector
  return(list(alpha_hat,mu_T_hat))
}


# - usage: order_select_function(a,b,c)
# - Description: spherical AR order selection
# - Inputs:
#    a: numeric matrix of spherical data
#    b: spherical AR order candidates
#    c: number of steps ahead
# - Output: optimal order
# - Assumptions: NULL

order_select_function <- function(residual_sphere_matrix, candidate.order=c(1:10), predict.step.num){
  sample_size <- nrow(residual_sphere_matrix)
  train_num <- round(sample_size*0.7) ## 0.6,0.7,0.8
  test_num <- sample_size - train_num
  test_round_num <- floor(test_num/predict.step.num)
  test_num <- test_round_num*predict.step.num
  train_num <- sample_size - test_num
  
  test_results <- NULL
  for (p_candidate in candidate.order) {
    rolling_predict_angle_save <- NULL
    
    for (i in 1:test_round_num) {
      
      train_select <- ((i-1)*predict.step.num + 1):((i-1)*predict.step.num + train_num)
      train_sphere <- residual_sphere_matrix[train_select,]
      mean_est <- intrinsic_mean_sphere(train_sphere)
      
      AR_fit_results <- AR_fit_function(train_sphere, p_candidate)
      AR_coef_est <- as.vector(AR_fit_results[[1]])
      intercept <- AR_fit_results[[2]] 
      
      prediction_buffer <- train_sphere[(nrow(train_sphere) - length(AR_coef_est) + 1):nrow(train_sphere), , drop = FALSE]
      
      for (l in 1:predict.step.num) {
        predict_proj <- intercept
        for (k in 1:length(AR_coef_est)) {
          prev_point <- prediction_buffer[(nrow(prediction_buffer) - k + 1), ]
          opt_trans <- log_rotation(mean_est, prev_point)
          
          predict_proj <- predict_proj + AR_coef_est[k] * (opt_trans$L - intercept)
        }
        angle_n <- sqrt(sum(predict_proj^2))
        sphere_predict <- exp_from_log_rotation_predict(predict_proj, angle_n) %*% mean_est
        
        current_test_idx <- train_num + (i-1)*predict.step.num + l
        
        actual_val <- residual_sphere_matrix[current_test_idx, ]
        rolling_predict_angle_save <- c(rolling_predict_angle_save, acos(pmin(pmax(sum(actual_val * sphere_predict), -1), 1)))
        
        prediction_buffer <- rbind(prediction_buffer[-1, ], as.vector(sphere_predict))
      }
    }
    
    test_results <- c(test_results,mean(rolling_predict_angle_save))
  }
  min_ind <- which(test_results==min(test_results))
  return(candidate.order[min_ind])
}

# - usage: difference_order_select_function(a,b,c)
# - Description: differencing-based spherical AR order selection
# - Inputs:
#    a: numeric matrix of spherical data
#    b: spherical AR order candidates
#    c: number of steps ahead
# - Output: optimal order
# - Assumptions: NULL

difference_order_select_function <- function(residual_sphere_matrix, candidate.order=c(1:10), predict.step.num){
  sample_size <- nrow(residual_sphere_matrix)
  train_num <- round(sample_size*0.7) ## 0.6,0.7,0.8
  test_num <- sample_size - train_num
  test_round_num <- floor(test_num/predict.step.num)
  test_num <- test_round_num*predict.step.num
  train_num <- sample_size - test_num
  
  test_results <- NULL
  for (p_candidate in candidate.order) {
    rolling_predict_angle_save <- NULL
    
    
    for (i in 1:test_round_num) {
      train_select <- ((i-1)*predict.step.num + 1):((i-1)*predict.step.num + train_num)
      train_sphere <- residual_sphere_matrix[train_select,]
      
      AR_fit_results <- difference_AR_fit_function(train_sphere, p_candidate)
      AR_coef_est <- as.vector(AR_fit_results[[1]])
      intercept <- AR_fit_results[[2]]
      
      prediction_buffer <- train_sphere[(nrow(train_sphere) - length(AR_coef_est)):nrow(train_sphere), , drop = FALSE]
      
      for (l in 1:predict.step.num) {
        predict_proj <- intercept
        for (k in 1:length(AR_coef_est)) {
          p_prev <- prediction_buffer[nrow(prediction_buffer) - k, ]
          p_curr <- prediction_buffer[nrow(prediction_buffer) - k + 1, ]
          opt_trans <- log_rotation(p_prev, p_curr)
          predict_proj <- predict_proj + AR_coef_est[k] * (opt_trans$L - intercept)
        }
        
        base_point <- prediction_buffer[nrow(prediction_buffer), ]
        angle_n <- sqrt(sum((predict_proj %*% base_point)^2))
        sphere_predict <- exp_from_log_rotation_predict(predict_proj, angle_n) %*% base_point
        
        idx <- ((i-1)*predict.step.num + l)
        rolling_predict_angle_save <- c(rolling_predict_angle_save, acos(pmin(pmax(sum(residual_sphere_matrix[train_num + idx, ] * sphere_predict), -1), 1)))
        
        prediction_buffer <- rbind(prediction_buffer[-1, ], as.vector(sphere_predict))
      }
    }
    
    test_results <- c(test_results,mean(rolling_predict_angle_save))
  }
  min_ind <- which(test_results==min(test_results))
  return(candidate.order[min_ind])
}