## Description: basic functions for the paper Spherically Embedded Time Series with Unknown Trend and Periodic Components

#############################################################################################
#############################################################################################
## estimation simulation workflow
#############################################################################################
#############################################################################################

# - usage: full_workflow_simulation_function(a,b,c)
# - Description: estimation simulation workflow
# - Inputs:
#    a: numeric matrix of spherical data
#    b: upper bound of spherical AR order candidates
#    c: upper bound of period candidates
# - Output: list of estimated trend component, periodic component, final residuals, AR coefficients, 
#           penalized RSS for de-trended time series, penalized RSS for final residuals, selected bandwidth
# - Assumptions: NULL

full_workflow_simulation_function <- function(y_matrix,AR_order,period_upper){
  sample_size <- nrow(y_matrix)
  d <- ncol(y_matrix) 
  
  ## local fit
  x_input <- c(1:sample_size)/sample_size
  trend_component <- LocSpheReg(xin = x_input, yin = y_matrix)
  bw_current <- trend_component$optns$bw
  trend_component <- trend_component$yout
  
  mu <- intrinsic_mean_sphere(y_matrix)
  remove_trend_result <- get_spherical_residuals(y_matrix, trend_component,mu = mu)
  remove_trend_data <- remove_trend_result$residuals
  
  ## period est
  loss_vec_save_np <- period_est_sphere_function(remove_trend_data,period_upper,sample_size,0)
  
  ## remove periodic component
  x <- covariate_function(12,sample_size)
  periodic_component <- GloSpheGeoReg(xin = x, yin = remove_trend_data)
  
  final_result <- get_spherical_residuals(remove_trend_data, periodic_component)
  final_resid_data <- final_result$residuals
  
  ## check whether period=1
  loss_vec_save_np_1 <- period_est_sphere_function(final_resid_data,period_upper,sample_size,0)
  
  ## AR modeling
  AR_coef <- AR_fit_function(final_resid_data,AR_order)
  AR_coef <- as.vector(AR_coef[[1]])
  
  return(list(trend_component,periodic_component,final_resid_data,AR_coef,loss_vec_save_np,loss_vec_save_np_1,bw_current))
}

# - usage: extrinsic_full_workflow_simulation_function(a,b)
# - Description: extrinsic estimation simulation workflow
# - Inputs:
#    a: numeric matrix of spherical data
#    b: upper bound of spherical AR order candidates
# - Output: list of estimated periodic component, final residuals, AR coefficient
# - Assumptions: NULL

extrinsic_full_workflow_simulation_function <- function(y_matrix,AR_order){
  sample_size <- nrow(y_matrix)
  d <- ncol(y_matrix) 
  
  ## remove periodic component
  x <- covariate_function(12,sample_size)
  periodic_component <- GloSpheGeoReg(xin = x, yin = y_matrix)
  
  final_result <- y_matrix-periodic_component
  row_norms <- sqrt(rowSums(final_result^2))
  final_resid_data <- final_result/row_norms
  
  ## AR modeling
  AR_coef <- AR_fit_function(final_resid_data,AR_order)
  AR_coef <- as.vector(AR_coef[[1]])
  return(list(periodic_component,final_resid_data,AR_coef))
}

# - usage: full_workflow_MSE_function(a,b,c,d,e)
# - Description: estimation simulation workflow to get MSE
# - Inputs:
#    a: sample size
#    b: seed
#    c: true spherical AR coefficients
#    d: upper bound of period candidates
#    e: sphere dimension 
# - Output: list of MSEs of estimated trend component, periodic component, final residuals, AR coefficients, 
#           penalized RSS for de-trended time series, penalized RSS for final residuals, selected bandwidth
# - Assumptions: NULL

full_workflow_MSE_function <- function(sample.size,rep,true_AR_coef,period_upper,d_set = 7){
  
  AR_list <- AR_generate_function(seed_set=rep,sample_size=sample.size,d=d_set,coef=true_AR_coef)
  
  sphere_matrix <- matrix(NA,nrow = sample.size,ncol = d_set)
  for (t in 1:sample.size) {
    mu <- c(1:d_set) / sqrt(sum((c(1:d_set))^2))
    angle_n <- sqrt(sum((AR_list[[t]] %*% mu)^2))
    sphere_matrix[t,] <- exp_from_log_rotation_predict(AR_list[[t]] ,angle_n) %*% mu
  }
  
  period_matrix <- period_generate_funtion(AR_list)
  trend_matrix <- trend_generate_funtion(period_matrix)
  
  output_list <- full_workflow_simulation_function(trend_matrix,AR_order=length(true_AR_coef),period_upper)
  
  
  ## true trend and periodic component
  
  u_grid <- (1:sample.size) / sample.size
  
  trend_function_matrix <- t(sapply(u_grid, trend_component_function,
                                    d=d_set,
                                    inc_idx = c(1,2,3),
                                    A = 0.6))
  
  periodic_function_matrix <- periodic_component_function(sample.size,d=d_set,period=12)
  
  trend_MSE_save <- NULL
  periodic_MSE_save <- NULL
  residual_MSE_save <- NULL
  
  for (k in 1:sample.size) {
    trend_MSE_save <- c(trend_MSE_save,(acos(t(trend_function_matrix[k,]) %*% output_list[[1]][k,]))^2)
    current_ind <- k + 12 - floor((k + 12 - 1)/12) * 12
    periodic_MSE_save <- c(periodic_MSE_save,(acos(t(periodic_function_matrix[current_ind,]) %*% output_list[[2]][k,]))^2)
    residual_MSE_save <- c(residual_MSE_save,(acos(t(sphere_matrix[k,]) %*% output_list[[3]][k,]))^2)
  }
  
  results_vec <- c(mean(trend_MSE_save),mean(periodic_MSE_save),mean(residual_MSE_save))
  
  return(list(results_vec,output_list[[4]],output_list[[5]],output_list[[6]],output_list[[7]]))
}

# - usage: extrinsic_full_workflow_MSE_function(a,b,c,d)
# - Description: extrinsic estimation simulation workflow to get MSE
# - Inputs:
#    a: sample size
#    b: seed
#    c: true spherical AR coefficients
#    e: sphere dimension 
# - Output: list of MSEs of estimated periodic component, final residuals, and AR coefficients.
# - Assumptions: NULL

extrinsic_full_workflow_MSE_function <- function(sample.size,rep,true_AR_coef,d_set = 7){
  
  AR_list <- AR_generate_function(seed_set=rep,sample_size=sample.size,d=d_set,coef=true_AR_coef)
  
  sphere_matrix <- matrix(NA,nrow = sample.size,ncol = d_set)
  for (t in 1:sample.size) {
    mu <- c(1:d_set) / sqrt(sum((c(1:d_set))^2))
    angle_n <- sqrt(sum((AR_list[[t]] %*% mu)^2))
    sphere_matrix[t,] <- exp_from_log_rotation_predict(AR_list[[t]] ,angle_n) %*% mu
  }
  
  period_matrix <- period_generate_funtion(AR_list)
  trend_matrix <- trend_generate_funtion(period_matrix)
  
  ## true trend and periodic component
  
  u_grid <- (1:sample.size) / sample.size
  
  trend_function_matrix <- t(sapply(u_grid, trend_component_function,
                                    d=d_set,
                                    inc_idx = c(1,2,3),
                                    A = 0.6))
  
  periodic_function_matrix <- periodic_component_function(sample.size,d=d_set,period=12)
  
  final_result <- trend_matrix-trend_function_matrix
  row_norms <- sqrt(rowSums(final_result^2))
  period_matrix <- final_result/row_norms
  
  output_list <- extrinsic_full_workflow_simulation_function(period_matrix,AR_order=length(true_AR_coef))
  
  
  
  
  periodic_MSE_save <- NULL
  residual_MSE_save <- NULL
  
  for (k in 1:sample.size) {
    current_ind <- k + 12 - floor((k + 12 - 1)/12) * 12
    periodic_MSE_save <- c(periodic_MSE_save,(acos(t(periodic_function_matrix[current_ind,]) %*% output_list[[1]][k,]))^2)
    residual_MSE_save <- c(residual_MSE_save,(acos(t(sphere_matrix[k,]) %*% output_list[[2]][k,]))^2)
  }
  
  results_vec <- c(mean(periodic_MSE_save),mean(residual_MSE_save))
  
  return(list(results_vec,output_list[[3]]))
}


