## Description: basic functions for the paper Spherically Embedded Time Series with Unknown Trend and Periodic Components

#############################################################################################
#############################################################################################
## Basic functions for global and local Frechet regression, 
## mostly downloaded from <https://github.com/functionaldata/tFrechet>
#############################################################################################
#############################################################################################


# - Description: same with the function in <https://github.com/functionaldata/tFrechet>

l2norm <- function(x){
  as.numeric(sqrt(crossprod(x)))
}

# - Description: same with the function in <https://github.com/functionaldata/tFrechet>

SpheGeoGrad <- function(x, y, tol=1e-8) {
  dot <- sum(x * y)
  dot <- max(min(dot, 1), -1)  # clamp
  tmp <- 1 - dot^2
  
  # if nearly coincident or antipodal, return 0 gradient
  if (tmp < tol) {
    return(rep(0, length(x)))
  }
  
  return(-(1/sqrt(tmp)) * x)
}

# - Description: same with the function in <https://github.com/functionaldata/tFrechet>

SpheGeoHess <- function(x, y, tol=1e-8) {
  dot <- sum(x * y)
  dot <- max(min(dot, 1), -1)
  tmp <- 1 - dot^2
  p <- length(x)
  
  # near coincident points: limit exists
  if (tmp < tol) {
    return(2 * (diag(p) - outer(y, y)))
  }
  
  return(- dot * (tmp)^(-1.5) * (x %*% t(x)))
}


## local Frechet regression using moving window cross validation

# - Description: same with the function in <https://github.com/functionaldata/tFrechet>

SetBwRange <- function(xin, xout, kernel_type) {
  xinSt <- unique(sort(xin))
  bw.min <- max(diff(xinSt), xinSt[2] - min(xout), max(xout) -
                  xinSt[length(xin)-1])*1.1 / (ifelse(kernel_type == "gauss", 3, 1) *
                                                 ifelse(kernel_type == "gausvar", 2.5, 1))
  bw.max <- diff(range(xin))/3
  if (bw.max < bw.min) {
    if (bw.min > bw.max*3/2) {
      bw.max <- bw.min*1.01
    } else bw.max <- bw.max*3/2
  }
  return(list(min=bw.min, max = bw.max))
}

# - Description: same with the function in <https://github.com/functionaldata/tFrechet>

kerFctn <- function(kernel_type){
  if (kernel_type=='gauss'){
    ker <- function(x){
      dnorm(x)
    }
  } else if(kernel_type=='rect'){
    ker <- function(x){
      as.numeric((x<=1) & (x>=-1))
    }
  } else if(kernel_type=='epan'){
    ker <- function(x){
      n <- 1
      (2*n+1) / (4*n) * (1-x^(2*n)) * (abs(x)<=1)
    }
  } else if(kernel_type=='gausvar'){
    ker <- function(x) {
      dnorm(x)*(1.25-0.25*x^2)
    }
  } else if(kernel_type=='quar'){
    ker <- function(x) {
      (15/16)*(1-x^2)^2 * (abs(x)<=1)
    }
  } else {
    stop('Unavailable kernel')
  }
  return(ker)
}

# - Description: same with the function in <https://github.com/functionaldata/tFrechet>

LocSpheReg <- function(xin=NULL, yin=NULL, xout=NULL, optns=list()){
  
  if (is.null(xin))
    stop ("xin has no default and must be input by users.")
  if (is.null(yin))
    stop ("yin has no default and must be input by users.")
  if (is.null(xout))
    xout <- xin
  if (!is.vector(xin) | !is.numeric(xin))
    stop("xin should be a numerical vector.")
  if (!is.matrix(yin) | !is.numeric(yin))
    stop("yin should be a numerical matrix.")
  if (!is.vector(xout) | !is.numeric(xout))
    stop("xout should be a numerical vector.")
  if (length(xin)!=nrow(yin))
    stop("The length of xin should be the same as the number of rows in yin.")
  if (sum(abs(rowSums(yin^2) - rep(1,nrow(yin))) > 1e-6)){
    yin = yin / sqrt(rowSums(yin^2))
    warning("Each row of yin has been standardized to enforce sum of squares equal to 1.")
  }
  
  if (is.null(optns$bw)){
    optns$bw <- "CV" #max(sort(xin)[-1] - sort(xin)[-length(xin)]) * 1.2
  }
  if (is.character(optns$bw)) {
    if (optns$bw != "CV") {
      warning("Incorrect input for optns$bw.")
    }
  } else if (!is.numeric(optns$bw)) {
    stop("Mis-specified optns$bw.")
  }
  if (length(optns$bw) > 1)
    stop("bw should be of length 1.")
  
  if (is.null(optns$kernel))
    optns$kernel <- "gauss"
  
  if (is.numeric(optns$bw)) {
    bwRange <- SetBwRange(xin = xin, xout = xout, kernel_type = optns$kernel)
    if (optns$bw < bwRange$min | optns$bw > bwRange$max) {
      optns$bw <- "CV"
      warning("optns$bw is too small or too large; reset to be chosen by CV.")
    }
  } 
  if (optns$bw == "CV") {
    optns$bw <- bwCV_sphe_moving_window(xin = xin, yin = yin, xout = xout, optns = optns)
  }
  yout <- LocSpheGeoReg(xin = xin, yin = yin, xout = xout, optns = optns)
  res <- list(xout = xout, yout = yout, xin = xin, yin = yin, optns = optns)
  class(res) <- "spheReg"
  return(res)
}

# - Description: same with the function in <https://github.com/functionaldata/tFrechet>

LocSpheGeoReg <- function(xin, yin, xout, optns = list()) {
  k = length(xout)
  n = length(xin)
  m = ncol(yin)
  
  bw <- optns$bw
  ker <- kerFctn(optns$kernel)
  
  yout = sapply(1:k, function(j){
    mu0 = mean(ker((xout[j] - xin) / bw))
    mu1 = mean(ker((xout[j] - xin) / bw) * (xin - xout[j]))
    mu2 = mean(ker((xout[j] - xin) / bw) * (xin - xout[j])^2)
    s = ker((xout[j] - xin) / bw) * (mu2 - mu1 * (xin - xout[j])) /
      (mu0 * mu2 - mu1^2)
    
    # initial guess
    y0 = colMeans(yin*s)
    y0 = y0 / l2norm(y0)
    if (sum(sapply(1:n, function(i) sum(yin[i,]*y0))[ker((xout[j] - xin) / bw)>0] > 1-1e-8)){
      y0 = y0 + rnorm(3) * 1e-3
      y0 = y0 / l2norm(y0)
    }
    
    objFctn = function(y){
      if ( ! isTRUE( all.equal(l2norm(y),1) ) ) {
        return(list(value = Inf))
      }
      f = mean(s * sapply(1:n, function(i) SpheGeoDist(yin[i,], y)^2))
      g = 2 * colMeans(t(sapply(1:n, function(i) SpheGeoDist(yin[i,], y) * SpheGeoGrad(yin[i,], y))) * s)
      res = sapply(1:n, function(i){
        grad_i = SpheGeoGrad(yin[i,], y)
        return((grad_i %*% t(grad_i) + SpheGeoDist(yin[i,], y) * SpheGeoHess(yin[i,], y)) * s[i])
      }, simplify = "array")
      h = 2 * apply(res, 1:2, mean)
      return(list(value=f, gradient=g, hessian=h))
    }
    res = trust::trust(objFctn, y0, 0.1, 1e5)
    return(res$argument / l2norm(res$argument))
  })
  return(t(yout))
}

# - Description: same with the function in <https://github.com/functionaldata/tFrechet>

bwCV_sphe <- function(xin, yin, xout, optns) {
  yin <- yin[order(xin),]
  xin <- sort(xin)
  compareRange <- (xin > min(xin) + diff(range(xin))/5) & (xin < max(xin) - diff(range(xin))/5)
  
  objFctn <- function(bw) {
    optns1 <- optns
    optns1$bw <- bw
    folds <- numeric(length(xin))
    n <- sum(compareRange)
    numFolds <- ifelse(n > 30, 10, sum(compareRange))
    
    tmp <- c(sapply(1:ceiling(n/numFolds), function(i)
      sample(x = seq_len(numFolds), size = numFolds, replace = FALSE)))
    tmp <- tmp[1:n]
    repIdx <- which(diff(tmp) == 0)
    for (i in which(diff(tmp) == 0)) {
      s <- tmp[i]
      tmp[i] <- tmp[i-1]
      tmp[i-1] <- s
    }
    
    
    folds[compareRange] <- tmp
    
    yout <- lapply(seq_len(numFolds), function(foldidx) {
      testidx <- which(folds == foldidx)
      res <- LocSpheGeoReg(xin = xin[-testidx], yin = yin[-testidx,], xout = xin[testidx], optns = optns1)
      res # each row is a spherical vector
    })
    yout <- do.call(rbind, yout)
    yinMatch <- yin[which(compareRange)[order(tmp)],]
    mean(sapply(1:nrow(yout), function(i) SpheGeoDist(yout[i,], yinMatch[i,])^2))
  }
  bwRange <- SetBwRange(xin = xin, xout = xout, kernel_type = optns$ker)
  
  res <- optimize(f = objFctn, interval = c(bwRange$min, bwRange$max))
  res$minimum
}

# - usage: bwCV_sphe_moving_window(a,b,c,d)
# - Description: rolling-window cross validation for local Frechet regression
# - Inputs:
#    a: numeric matrix for scaled time indices
#    b: numeric matrix for spherical data
#    c: numeric matrix for scaled time indices for fitted model
#    d: option for kernel choice
# - Output: numeric scalar for the chosen bandwidth 
# - Assumptions: length of a should be equal to the row number of b

bwCV_sphe_moving_window <- function(xin, yin, xout, optns) {
  ord <- order(xin)
  yin <- yin[ord, ]
  xin <- xin[ord]
  
  n <- length(xin)
  
  window_size <- ceiling(n * 0.7) 
  
  objFctn <- function(bw) {
    optns1 <- optns
    optns1$bw <- bw
    
    test_indices <- (window_size + 1):n
    
    errors <- sapply(test_indices, function(i) {
      train_idx <- (i - window_size):(i - 1)
      test_idx <- i
      res <- LocSpheGeoReg(
        xin = xin[train_idx], 
        yin = yin[train_idx, , drop = FALSE], 
        xout = xin[test_idx], 
        optns = optns1
      )
      geo_dist(res, yin[test_idx, ])^2
    })
    
    mean(errors)
  }
  
  # Set bandwidth search range
  bwRange <- SetBwRange(xin = xin, xout = xout, kernel_type = optns$ker)
  
  # Optimize bandwidth
  res <- optimize(f = objFctn, interval = c(bwRange$min, bwRange$max))
  
  return(res$minimum)
}



# - Description: same with the function in <https://github.com/functionaldata/tFrechet>

GloSpheGeoReg <- function(xin, yin, xout = NULL) {
  if (is.null(xout))
    xout <- xin
  
  k = nrow(xout)
  n = nrow(xin)
  m = ncol(yin)
  
  xbar <- colMeans(xin)
  invSigma <- diag(1/xbar) + rep(1,length(xbar)) %*% t(rep(1,length(xbar))) / length(xbar)
  
  
  yout = sapply(1:k, function(j){
    s <- 1 + t(t(xin) - xbar) %*% invSigma %*% (xout[j,] - xbar)
    s <- as.vector(s)
    
    # initial guess
    y0 = colMeans(yin*s)
    y0 = y0 / l2norm(y0)
    if ( any( sapply( 1:n, function(i) isTRUE( all.equal( sum(yin[i,]*y0), 1 ) ) ) ) ){
      y0[1] = y0[1] + 1e-3
      y0 = y0 / l2norm(y0)
    }
    
    objFctn = function(y){
      if ( ! isTRUE( all.equal(l2norm(y),1) ) ) {
        return(list(value = Inf))
      }
      f = mean(s * sapply(1:n, function(i) SpheGeoDist(yin[i,], y)^2))
      g = 2 * colMeans(t(sapply(1:n, function(i) SpheGeoDist(yin[i,], y) * SpheGeoGrad(yin[i,], y))) * s)
      res = sapply(1:n, function(i){
        grad_i = SpheGeoGrad(yin[i,], y)
        return((grad_i %*% t(grad_i) + SpheGeoDist(yin[i,], y) * SpheGeoHess(yin[i,], y)) * s[i])
      }, simplify = "array")
      h = 2 * apply(res, 1:2, mean)
      return(list(value=f, gradient=g, hessian=h))
    }
    res = trust::trust(objFctn, y0, 0.1, 1)
    return(res$argument)
  })
  return(t(yout))
}
