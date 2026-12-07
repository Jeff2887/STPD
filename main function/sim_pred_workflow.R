## Description: basic functions for the paper Spherically Embedded Time Series with Unknown Trend and Periodic Components

#############################################################################################
#############################################################################################
## prediction simulation workflow
#############################################################################################
#############################################################################################

# - usage: full_workflow_prediction_function(a,b,c,d,e)
# - Description: prediction simulation workflow
# - Inputs:
#    a: sample size
#    b: seed 
#    c: true spherical AR coefficients
#    d: upper bound of spherical AR order candidates
#    e: sphere dimension
# - Output: numeric matrix of prediction errors
# - Assumptions: NULL

full_workflow_prediction_function <- function(sample.size,rep,true_AR_coef,order_upper_set=c(1:20),d_set=7){
  
  ## data generation
  AR_list <- AR_generate_function(seed_set=rep,sample_size=sample.size,d=d_set,coef=true_AR_coef)
  
  sphere_matrix <- matrix(NA,nrow = sample.size,ncol = d_set)
  for (t in 1:sample.size) {
    mu <- c(1:d_set) / sqrt(sum((c(1:d_set))^2))
    angle_n <- sqrt(sum((AR_list[[t]] %*% mu)^2))
    sphere_matrix[t,] <- exp_from_log_rotation_predict(AR_list[[t]] ,angle_n) %*% mu
  }
  
  period_matrix <- period_generate_funtion(AR_list)
  y_matrix <- trend_generate_funtion(period_matrix)
  
  ## prediction procedure
  test_num <- round(sample.size*0.1)
  prediction_error_matrix <- matrix(NA,nrow = 3,ncol = test_num)
  
  for (i in 1:test_num) {
    y_matrix_current <- y_matrix[i:nrow(y_matrix),]
    zhu_AR_predict <- stationary_AR_predict_function(
      data = y_matrix_current,
      candidate.order = order_upper_set,
      test.num = (test_num+1-i),
      predict.step.num = (test_num+1-i),
      eval.method = 'moving'
    )
    zhu_DAR_predict <- difference_AR_predict_function(
      data = y_matrix_current,
      candidate.order = order_upper_set,
      test.num = (test_num+1-i),
      predict.step.num = (test_num+1-i),
      eval.method = 'moving'
    )
    PTAR_predict <- PTAR_predict_function(
      data = y_matrix_current,
      period_est = 12,
      candidate.order = order_upper_set,
      test.num = (test_num+1-i),
      predict.step.num = (test_num+1-i),
      eval.method = 'moving'
    )
    prediction_error_matrix[1,i] <- mean(zhu_AR_predict[[1]]) 
    prediction_error_matrix[2,i] <- mean(zhu_DAR_predict[[1]]) 
    prediction_error_matrix[3,i] <- mean(PTAR_predict[[1]]) 
  }
  
  
  return(prediction_error_matrix)
}




