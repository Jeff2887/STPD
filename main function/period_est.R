## Description: basic functions for the paper Spherically Embedded Time Series with Unknown Trend and Periodic Components

#############################################################################################
#############################################################################################
## period estimation
#############################################################################################
#############################################################################################

# - usage: covariate_function(a,b)
# - Description: covariate matrix for period estimation, given by (3.4) in the paper
# - Inputs:
#    a: period
#    b: sample size
# - Output: numeric matrix 
# - Assumptions: NULL

covariate_function <- function(period,sample_size){
  x_matrix <- rep(0,period)
  x_matrix[1] <- 1
  for (i in 2:sample_size) {
    x_vec <- rep(0,period)
    current_ind <- i + period - floor((i + period -1)/period) * period
    x_vec[current_ind] <- 1
    x_matrix <- rbind(x_matrix,x_vec)
  }
  return(x_matrix)
}

# - usage: period_est_sphere_function(a,b,c,d)
# - Description: period estimation for spherical time series
# - Inputs:
#    a: numeric matrix of spherical data
#    b: upper bound of period candidates
#    c: sample size
#    d: tuning parameter for the penalty term
# - Output: Vector of penalized RSS in (3.2) of the paper
# - Assumptions: NULL

period_est_sphere_function <- function(data,period_max,sample_size,lambda){
  y_matrix <- data
  
  loss_vec <- rep(0,period_max)
  for (p in 1:period_max) {
    x <- covariate_function(p,sample_size)
    
    res <- GloSpheGeoReg(xin = x, yin = y_matrix)
    
    loss_value <- 0
    for (i in 1:sample_size) {
      single_diff <- acos(t(y_matrix[i,]) %*% res[i,])
      
      loss_value <- loss_value + single_diff
    }
    loss_vec[p] <- loss_value + lambda * p
    print(paste('Period',p,': loss',loss_vec[p]))
  }
  return(loss_vec)
}

# - usage: BIC_function_new(a,b,c,d,e)
# - Description: BIC function for tuning parameter selection
# - Inputs:
#    a: RSS vector
#    b: sequence of tuning parameter
#    c: sample size
#    d: selected bandwidth
#    e: constant in penalty 
# - Output: Vector of BIC values
# - Assumptions: NULL

BIC_function_new <- function(loss_seq,lambda_seq,sample_size,bw,cst_set){
  
  BIC_vec <- NULL
  for (lambda in lambda_seq) {
    loss_vec_now <- loss_seq
    loss_vec_now <- loss_vec_now + seq(1,length(loss_seq)) * lambda
    p <- which(loss_vec_now==min(loss_vec_now))
    
    loss_mean <- loss_seq[p] / sample_size
    
    select_rate <- max(bw^2*log(1/bw),sqrt((log(1/bw))^2/(sample_size*bw)))
    
    current_BIC <- log(loss_mean) + p * select_rate / cst_set 
    BIC_vec <- c(BIC_vec,current_BIC)
    
  }
  
  return(BIC_vec)
}
