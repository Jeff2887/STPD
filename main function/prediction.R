## Description: basic functions for the paper Spherically Embedded Time Series with Unknown Trend and Periodic Components

#############################################################################################
#############################################################################################
## basic functions for prediction
#############################################################################################
#############################################################################################

# - usage: KL(a,b)
# - Description: KL divergence
# - Inputs:
#    a, b: two distributional vector
# - Output: numeric scalar
# - Assumptions: lengths of a and b are the same

KL <- function(p, q) {
  # Only indices where p > 0
  idx <- which(p > 0)
  sum(p[idx] * log(p[idx] / q[idx]))
}

# - usage: JSD(a,b)
# - Description: JSD divergence
# - Inputs:
#    a, b: two distributional vector
# - Output: numeric scalar
# - Assumptions: lengths of a and b are the same

JSD <- function(p, q) {
  m <- 0.5 * (p + q)
  0.5 * KL(p, m) + 0.5 * KL(q, m)
}

# - usage: stationary_AR_predict_function(a,b,c,d,e,f)
# - Description: prediction based on spherical AR model
# - Inputs:
#    a: numeric matrix of spherical data
#    b: spherical AR order candidates
#    c: test number
#    d: number of steps ahead
#    e: choice for moving window or expanding window validation
#    f: distance measure for prediction error
# - Output: list of prediction errors, predictions, and selected AR order
# - Assumptions: NULL

stationary_AR_predict_function <- function(data,
                                           candidate.order = c(1:20),
                                           test.num,
                                           predict.step.num,
                                           eval.method,
                                           error.measure = "sphere") {
  
  sample_size <- nrow(data)
  test_round_num <- test.num/predict.step.num
  test_num <- test.num
  train_num <- sample_size - test_num
  
  test_results <- NULL
  sphere_predict_matrix <- matrix(NA, nrow = test_num, ncol = ncol(data))
  order_select_vec <- NULL
  
  for (i in 1:test_round_num) {
    print(paste("Round:", i))
    
    # Define training set for this window
    if (eval.method=='moving'){
      ## moving window
      train_select <- ((i-1)*predict.step.num + 1):((i-1)*predict.step.num + train_num)
    } else{
      ## expanding window
      train_select <- 1:((i-1)*predict.step.num + train_num)
    }
    
    train_sphere <- data[train_select,]
    mean_est <- intrinsic_mean_sphere(train_sphere)
    
    # Model Estimation
    select_order <- order_select_function(train_sphere, candidate.order, predict.step.num)
    order_select_vec <- c(order_select_vec,select_order)
    AR_fit_results <- AR_fit_function(train_sphere, select_order)
    AR_coef_est <- as.vector(AR_fit_results[[1]])
    intercept <- AR_fit_results[[2]] 
    
    # k-step recursive prediction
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
      sphere_predict_matrix[((i-1)*predict.step.num + l), ] <- sphere_predict
      
      actual_val <- data[current_test_idx, ]
      
      if (error.measure=='JCD'){
        predict_error_current <- JSD(sphere_predict^2,actual_val^2)
      } else{
        predict_error_current <- acos(pmin(pmax(sum(actual_val * sphere_predict), -1), 1))
      }
      
      test_results <- c(test_results, predict_error_current)
      prediction_buffer <- rbind(prediction_buffer[-1, ], as.vector(sphere_predict))
    }
  }
  
  return(list(errors = test_results, predictions = sphere_predict_matrix,order = order_select_vec))
}

# - usage: difference_AR_predict_function(a,b,c,d,e,f)
# - Description: prediction based on differenncing-based spherical AR model
# - Inputs:
#    a: numeric matrix of spherical data
#    b: spherical AR order candidates
#    c: test number
#    d: number of steps ahead
#    e: choice for moving window or expanding window validation
#    f: distance measure for prediction error
# - Output: list of prediction errors, predictions, and selected AR order
# - Assumptions: NULL

difference_AR_predict_function <- function(data,
                                           candidate.order = c(1:20),
                                           test.num,
                                           predict.step.num,
                                           eval.method,
                                           error.measure = "sphere") {
  
  sample_size <- nrow(data)
  test_round_num <- test.num/predict.step.num
  test_num <- test.num
  train_num <- sample_size - test_num
  
  test_results <- NULL
  sphere_predict_matrix <- matrix(NA, nrow = test_num, ncol = ncol(data))
  order_select_vec <- NULL
  
  for (i in 1:test_round_num) {
    print(paste("Round:", i))
    
    # Define training set for this window
    if (eval.method=='moving'){
      ## moving window
      train_select <- ((i-1)*predict.step.num + 1):((i-1)*predict.step.num + train_num)
    } else{
      ## expanding window
      train_select <- 1:((i-1)*predict.step.num + train_num)
    }
    train_sphere <- data[train_select,]
    
    select_order <- difference_order_select_function(train_sphere, candidate.order, predict.step.num)
    order_select_vec <- c(order_select_vec,select_order)
    AR_fit_results <- difference_AR_fit_function(train_sphere, select_order)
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
      
      # Storage and recursive update
      idx <- ((i-1)*predict.step.num + l)
      sphere_predict_matrix[idx, ] <- sphere_predict
      
      if (error.measure=='JCD'){
        predict_error_current <- JSD(sphere_predict^2,(data[train_num + idx, ])^2)
      } else{
        predict_error_current <- acos(pmin(pmax(sum(data[train_num + idx, ] * sphere_predict), -1), 1))
      }
      
      test_results <- c(test_results, predict_error_current)
      
      prediction_buffer <- rbind(prediction_buffer[-1, ], as.vector(sphere_predict))
    }
  }
  return(list(errors = test_results, predictions = sphere_predict_matrix,order = order_select_vec))
}

# - usage: PTAR_predict_function(a,b,c,d,e,f,g)
# - Description: prediction based on peridic-trend-spherical AR model
# - Inputs:
#    a: numeric matrix of spherical data
#    b: period
#    c: spherical AR order candidates
#    d: test number
#    e: number of steps ahead
#    f: choice for moving window or expanding window validation
#    g: distance measure for prediction error
# - Output: list of prediction errors, predictions, and selected AR order
# - Assumptions: NULL

PTAR_predict_function <- function(data,
                                  period_est,
                                  candidate.order = c(1:20),
                                  test.num,
                                  predict.step.num,
                                  eval.method,
                                  error.measure = "sphere") {
  
  sample_size <- nrow(data)
  test_round_num <- test.num/predict.step.num
  test_num <- test.num
  train_num <- sample_size - test_num
  
  test_results <- NULL
  sphere_predict_matrix <- matrix(NA, nrow = test_num, ncol = ncol(data))
  order_select_vec <- NULL
  
  for (i in 1:test_round_num) {
    print(paste("Round:", i))
    
    if (eval.method=='moving'){
      train_select <- ((i-1)*predict.step.num + 1):((i-1)*predict.step.num + train_num)
    } else{
      train_select <- 1:((i-1)*predict.step.num + train_num)
    }
    train_sphere <- data[train_select,]
    current_train_num <- length(train_select)
    
    x_input_full <- c(1:(current_train_num + predict.step.num)) / (current_train_num)
    trend_comp <- LocSpheReg(xin = x_input_full[1:current_train_num], yin = train_sphere, xout = x_input_full)$yout
    
    mu_Y <- intrinsic_mean_sphere(train_sphere)
    rem_trend <- get_spherical_residuals(train_sphere, trend_comp[1:current_train_num,], mu = mu_Y)
    mean_est1 <- intrinsic_mean_sphere(rem_trend$residuals)
    
    x_per <- covariate_function(period_est, (current_train_num + predict.step.num))
    periodic_comp <- GloSpheGeoReg(xin = x_per[1:current_train_num,], yin = rem_trend$residuals, xout = x_per)
    
    final_resid_train <- get_spherical_residuals(rem_trend$residuals, periodic_comp[1:current_train_num,])$residuals
    mean_est2 <- intrinsic_mean_sphere(final_resid_train)
    
    select_order <- order_select_function(final_resid_train, candidate.order, predict.step.num)
    order_select_vec <- c(order_select_vec,select_order)
    AR_fit <- AR_fit_function(final_resid_train, select_order)
    AR_coef <- as.vector(AR_fit[[1]])
    intercept <- AR_fit[[2]]
    
    resid_buffer <- final_resid_train[(nrow(final_resid_train) - length(AR_coef) + 1):nrow(final_resid_train), ,  drop = FALSE]
    
    
    for (l in 1:predict.step.num) {
      predict_proj <- intercept
      for (k in 1:length(AR_coef)) {
        opt_trans <- log_rotation(mean_est2, resid_buffer[(nrow(resid_buffer) - k + 1), ])
        predict_proj <- predict_proj + AR_coef[k] * (opt_trans$L - intercept)
      }
      
      angle_n <- sqrt(sum((predict_proj %*% mean_est2)^2))
      resid_pred <- exp_from_log_rotation_predict(predict_proj, angle_n) %*% mean_est2
      
      plus_per <- get_rotation_matrix(mean_est1, periodic_comp[current_train_num + l, ]) %*% resid_pred
      sphere_pred <- get_rotation_matrix(mu_Y, trend_comp[current_train_num + l, ]) %*% plus_per
      
      # Storage and Update
      idx <- ((i-1)*predict.step.num + l)
      sphere_predict_matrix[idx, ] <- sphere_pred
      
      if (error.measure=='JCD'){
        predict_error_current <- JSD(sphere_pred^2,(data[train_num + idx, ])^2)
      } else{
        predict_error_current <- acos(pmin(pmax(sum(data[train_num + idx, ] * sphere_pred), -1), 1))
      }
      
      test_results <- c(test_results, predict_error_current)
      
      resid_buffer <- rbind(resid_buffer[-1, ], as.vector(resid_pred))
    }
  }
  return(list(errors = test_results, predictions = sphere_predict_matrix,order = order_select_vec))
}


