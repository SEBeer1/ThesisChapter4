################################################################################
# gallop functions
################################################################################

# baseline
gallop_function1 = function(phenoData, SNP.matrix, SNP.names, mod1, k = 6){
  
  colnames(phenoData) = c("ID", "Sex", "Time", "Height", "Weight")
  
  phenoData$Time = phenoData$Time - mean(phenoData$Time, na.rm=T)  # centre time to "To deal with potential multicolinearity caused by adding interaction effect of SNP x time"
  phenoData = phenoData[,-1] # remove ID column
  phenoData[is.na(phenoData)] <- 0 # set NAs as 0, as per GALLOP paper
  
  ## start time here
  start.time = Sys.time()
  
  # Extract variance components and compute penalty matrix (P)
  varcor = nlme::VarCorr(mod1)
  G = diag(as.numeric(varcor[1:2,1]))
  sig = as.numeric(varcor[3,2])
  P = solve(G / sig ^ 2)
  
  # Put data in convenient arrays and vector
  TT =  cbind(1, phenoData[, "Time"]) # matrix with column of ones and time at each measurement
  nxy = ncol(phenoData)
  X = as.matrix(cbind(1, phenoData[ , -nxy])) # data matrix with no ID or outcome column
  nx = ncol(X)
  y = phenoData[ , nxy] # outcome
  
  # Compute components of block-diagonal system with covariates  (without SNP)
  # Additionally compute and store object SS = Rot %*% Si, which is used later on
  ncov = 2 # number of covariates
  n = nrow(SNP.matrix) # number of individuals
  k = k # maximum number of outcome measurements for an individual
  
  A21 = matrix(NA, 2 * n , 2 + ncov)
  q2  = rep(NA, 2 * n)
  SS = matrix(NA, 2 * n , 2)
  
  for (i in 1 : n ) {
    
    uk = (i - 1) * k + (1 : k)
    u2 = (i - 1) * 2 + (1 : 2)
    Ti = TT[uk, ]
    Si = crossprod(Ti, Ti)
    sv = svd(Si + P)
    Rot = sqrt(1 /sv$d) * sv$u
    Q = Rot %*% t(Ti)
    SS[u2, ] = Rot %*% Si
    A21[u2, ] = Q %*% X[uk,  ]
    q2[u2] = Q %*% y[uk]
  }
  
  q1 = crossprod(X, y)
  A11 = crossprod(X)
  # Solve the system (20)
  Q = A11 - crossprod(A21)
  q = q1 - crossprod(A21, q2)
  sol = solve(Q, q)
  blups = q2 - A21 %*% sol
  
  # Compute sums of products per subject involved in the crossprod(X, G), crossprod(G) and crossprod(G, y). We use row-wise Kronecker product to avoid repeating SNP vector k times
  ex = matrix(1, 1, ncov + 2)
  et = matrix(1, 1, 2)
  XTk = kronecker(et, X) * kronecker(TT, ex) ## check here for how GALLOP handles TVC
  TTk = kronecker(et, TT) * kronecker(TT, et)
  Tyk = y * TT
  XTs = matrix(0, n, ncol(XTk))
  TTs = matrix(0, n, ncol(TTk))
  Tys = matrix(0, n, 2)
  AtS = matrix(0, n, 2 * nx)
  for (i in 1:n) {
    uk = (i - 1) * k + (1 : k)
    XTs[i, ] = apply(XTk[uk, ], 2, sum)
    TTs[i, ] = apply(TTk[uk, ], 2, sum)
    Tys[i, ] = apply(Tyk[uk, ], 2, sum)
    u2 = (i - 1) * 2 + (1 : 2)
    AtS[i, ] = c(crossprod(A21[u2, ], SS[u2, ]))
  }
  
  ## SNPs start here
  end.oneoff.time = Sys.time()
  
  SNPS = SNP.matrix
  ns = ncol(SNPS)
  
  # Add SNPs one by one and solve
  Theta = D = matrix(NA, ns, 2)
  for (i in 1 : ns) {
    si = SNPS[, i]
    snp2 = rep(si, each = 2)
    H1 = matrix(crossprod(si, XTs), nx, 2)
    H2 = snp2 * SS
    AtH = matrix(crossprod(si, AtS), nx, 2)
    R = H1 - AtH
    Cfix = solve(Q, R)
    Cran = H2 - A21 %*% Cfix
    GtG = matrix(crossprod(si ^ 2, TTs), 2, 2)
    Gty = matrix(crossprod(si, Tys), 2, 1)
    V = GtG - crossprod(H1, Cfix) - crossprod(H2, Cran)
    v = Gty - crossprod(H1, sol) - crossprod(H2, blups)
    Theta[i , ] = solve(V, v)
    D[i, ] = diag(solve(V))
  }
  
  SE = sqrt(sig**2) * sqrt(D)
  Pval = 2 * pnorm(-abs(Theta / SE))
  
  ## end time here
  end.time = Sys.time()
  
  # create output dataframe
  gallop.out.df = data.frame(
    SNP = SNP.names,
    cs.est = Theta[,1],
    cs.se = SE[,1],
    cs.t = Theta[,1] / SE[,1],
    cs.pval = Pval[,1],
    lon.est = Theta[,2],
    lon.se = SE[,2],
    lon.t = Theta[,2] / SE[,2],
    lon.pval = Pval[,2],
    method = rep("GALLOP", length(SNP.names))
  )
  
  out.list = list(
    output = gallop.out.df,
    time.taken.oneoff = end.oneoff.time - start.time,
    time.taken.SNPs = end.time - end.oneoff.time,
    time.taken.total = end.time - start.time
  )
  return(out.list)
  
}

# missing data
gallop_function1_missing_data = function(phenoData, SNP.matrix, SNP.names, mod1, k = 6){
  
  colnames(phenoData) = c("ID", "Sex", "Time", "Height", "Weight")
  
  phenoData$Time = phenoData$Time - mean(phenoData$Time, na.rm=T)  # centre time to "To deal with potential multicolinearity caused by adding interaction effect of SNP x time"
  phenoData$Sex = phenoData$Sex - mean(phenoData$Sex, na.rm=T)
  phenoData$Height = phenoData$Height - mean(phenoData$Height, na.rm=T)
  phenoData = phenoData[,-1] # remove ID column
  
  ## start time here
  start.time = Sys.time()
  
  # Extract variance components and compute penalty matrix (P)
  varcor = nlme::VarCorr(mod1)
  G = diag(as.numeric(varcor[1:2,1]))
  sig = as.numeric(varcor[3,2])
  P = solve(G / sig ^ 2)
  
  ## introduced to handle missing data
  missing.array = 1 - is.na(phenoData$Time)*1
  phenoData[is.na(phenoData)] <- 0 # set NAs as 0, as per GALLOP paper
  
  # Put data in convenient arrays and vector
  TT =  cbind(missing.array, phenoData[, "Time"]) # matrix with column of ones and time at each measurement
  nxy = ncol(phenoData)
  X = as.matrix(cbind(missing.array, phenoData[ , -nxy])) # data matrix with no ID or outcome column
  nx = ncol(X)
  y = phenoData[ , nxy] # outcome
  
  # Compute components of block-diagonal system with covariates  (without SNP)
  # Additionally compute and store object SS = Rot %*% Si, which is used later on
  ncov = 2 # number of covariates
  n = nrow(SNP.matrix) # number of individuals
  k = k # maximum number of outcome measurements for an individual
  
  A21 = matrix(NA, 2 * n , 2 + ncov)
  q2  = rep(NA, 2 * n)
  SS = matrix(NA, 2 * n , 2)
  
  for (i in 1 : n ) {
    
    uk = (i - 1) * k + (1 : k)
    u2 = (i - 1) * 2 + (1 : 2)
    Ti = TT[uk, ]
    Si = crossprod(Ti, Ti)
    sv = svd(Si + P)
    Rot = sqrt(1 /sv$d) * sv$u
    Q = Rot %*% t(Ti)
    SS[u2, ] = Rot %*% Si
    A21[u2, ] = Q %*% X[uk,  ]
    q2[u2] = Q %*% y[uk]
  }
  
  q1 = crossprod(X, y)
  A11 = crossprod(X)
  # Solve the system (20)
  Q = A11 - crossprod(A21)
  q = q1 - crossprod(A21, q2)
  sol = solve(Q, q)
  blups = q2 - A21 %*% sol
  
  # Compute sums of products per subject involved in the crossprod(X, G), crossprod(G) and crossprod(G, y). We use row-wise Kronecker product to avoid repeating SNP vector k times
  ex = matrix(1, 1, ncov + 2)
  et = matrix(1, 1, 2)
  XTk = kronecker(et, X) * kronecker(TT, ex) ## check here for how GALLOP handles TVC
  TTk = kronecker(et, TT) * kronecker(TT, et)
  Tyk = y * TT
  XTs = matrix(0, n, ncol(XTk))
  TTs = matrix(0, n, ncol(TTk))
  Tys = matrix(0, n, 2)
  AtS = matrix(0, n, 2 * nx)
  for (i in 1:n) {
    uk = (i - 1) * k + (1 : k)
    XTs[i, ] = apply(XTk[uk, ], 2, sum)
    TTs[i, ] = apply(TTk[uk, ], 2, sum)
    Tys[i, ] = apply(Tyk[uk, ], 2, sum)
    u2 = (i - 1) * 2 + (1 : 2)
    AtS[i, ] = c(crossprod(A21[u2, ], SS[u2, ]))
  }
  
  ## SNPs start here
  end.oneoff.time = Sys.time()
  
  SNPS = SNP.matrix
  ns = ncol(SNPS)
  
  # Add SNPs one by one and solve
  Theta = D = matrix(NA, ns, 2)
  for (i in 1 : ns) {
    si = SNPS[, i]
    snp2 = rep(si, each = 2)
    H1 = matrix(crossprod(si, XTs), nx, 2)
    H2 = snp2 * SS
    AtH = matrix(crossprod(si, AtS), nx, 2)
    R = H1 - AtH
    Cfix = solve(Q, R)
    Cran = H2 - A21 %*% Cfix
    GtG = matrix(crossprod(si ^ 2, TTs), 2, 2)
    Gty = matrix(crossprod(si, Tys), 2, 1)
    V = GtG - crossprod(H1, Cfix) - crossprod(H2, Cran)
    v = Gty - crossprod(H1, sol) - crossprod(H2, blups)
    Theta[i , ] = solve(V, v)
    D[i, ] = diag(solve(V))
  }
  
  # sig2 is sigma squared
  
  SE = sqrt(sig**2) * sqrt(D)
  Pval = 2 * pnorm(-abs(Theta / SE))
  
  ## end time here
  end.time = Sys.time()
  
  # create output dataframe
  gallop.out.df = data.frame(
    SNP = SNP.names,
    cs.est = Theta[,1],
    cs.se = SE[,1],
    cs.t = Theta[,1] / SE[,1],
    cs.pval = Pval[,1],
    lon.est = Theta[,2],
    lon.se = SE[,2],
    lon.t = Theta[,2] / SE[,2],
    lon.pval = Pval[,2],
    method = rep("GALLOP", length(SNP.names))
  )
  
  out.list = list(
    output = gallop.out.df,
    time.taken.oneoff = end.oneoff.time - start.time,
    time.taken.SNPs = end.time - end.oneoff.time,
    time.taken.total = end.time - start.time
  )
  return(out.list)
  
}

# tvc
gallop_function2 = function(phenoData, SNP.matrix, SNP.names, mod1, k = 6){
  
  colnames(phenoData) = c("ID", "Sex", "tvc", "Time", "Height", "Weight")
  phenoData$Time = phenoData$Time - mean(phenoData$Time, na.rm=T)  # centre time to "To deal with potential multicolinearity caused by adding interaction effect of SNP x time"
  phenoData = phenoData[,-1] # remove ID column
  
  ## start time here
  start.time = Sys.time()
  
  # Extract variance components and compute penalty matrix (P)
  varcor = nlme::VarCorr(mod1)
  G = diag(as.numeric(varcor[1:2,1]))
  sig = as.numeric(varcor[3,2])
  P = solve(G / sig ^ 2)
  
  # Put data in convenient arrays and vector
  TT =  cbind(1, phenoData[, "Time"]) # matrix with column of ones and time at each measurement
  nxy = ncol(phenoData)
  X = as.matrix(cbind(1, phenoData[ , -nxy])) # data matrix with no ID or outcome column
  nx = ncol(X)
  y = phenoData[ , nxy] # outcome
  
  # Compute components of block-diagonal system with covariates  (without SNP)
  # Additionally compute and store object SS = Rot %*% Si, which is used later on
  ncov = 3 # number of covariates
  n = nrow(SNP.matrix) # number of individuals
  k = k # maximum number of outcome measurements for an individual
  
  A21 = matrix(NA, 2 * n , 2 + ncov)
  q2  = rep(NA, 2 * n)
  SS = matrix(NA, 2 * n , 2)
  
  for (i in 1 : n ) {
    
    uk = (i - 1) * k + (1 : k)
    u2 = (i - 1) * 2 + (1 : 2)
    Ti = TT[uk, ]
    Si = crossprod(Ti, Ti)
    sv = svd(Si + P)
    Rot = sqrt(1 /sv$d) * sv$u
    Q = Rot %*% t(Ti)
    SS[u2, ] = Rot %*% Si
    A21[u2, ] = Q %*% X[uk,  ]
    q2[u2] = Q %*% y[uk]
  }
  
  q1 = crossprod(X, y)
  A11 = crossprod(X)
  # Solve the system (20)
  Q = A11 - crossprod(A21)
  q = q1 - crossprod(A21, q2)
  sol = solve(Q, q)
  blups = q2 - A21 %*% sol
  
  # Compute sums of products per subject involved in the crossprod(X, G), crossprod(G) and crossprod(G, y). We use row-wise Kronecker product to avoid repeating SNP vector k times
  ex = matrix(1, 1, ncov + 2)
  et = matrix(1, 1, 2)
  XTk = kronecker(et, X) * kronecker(TT, ex) ## check here for how GALLOP handles TVC
  TTk = kronecker(et, TT) * kronecker(TT, et)
  Tyk = y * TT
  XTs = matrix(0, n, ncol(XTk))
  TTs = matrix(0, n, ncol(TTk))
  Tys = matrix(0, n, 2)
  AtS = matrix(0, n, 2 * nx)
  for (i in 1:n) {
    uk = (i - 1) * k + (1 : k)
    XTs[i, ] = apply(XTk[uk, ], 2, sum)
    TTs[i, ] = apply(TTk[uk, ], 2, sum)
    Tys[i, ] = apply(Tyk[uk, ], 2, sum)
    u2 = (i - 1) * 2 + (1 : 2)
    AtS[i, ] = c(crossprod(A21[u2, ], SS[u2, ]))
  }
  
  # SNPs start here
  end.oneoff.time = Sys.time()
  
  SNPS = SNP.matrix
  ns = ncol(SNPS)
  
  # Add SNPs one by one and solve
  Theta = D = matrix(NA, ns, 2)
  for (i in 1 : ns) {
    si = SNPS[, i]
    snp2 = rep(si, each = 2)
    H1 = matrix(crossprod(si, XTs), nx, 2)
    H2 = snp2 * SS
    AtH = matrix(crossprod(si, AtS), nx, 2)
    R = H1 - AtH
    Cfix = solve(Q, R)
    Cran = H2 - A21 %*% Cfix
    GtG = matrix(crossprod(si ^ 2, TTs), 2, 2)
    Gty = matrix(crossprod(si, Tys), 2, 1)
    V = GtG - crossprod(H1, Cfix) - crossprod(H2, Cran)
    v = Gty - crossprod(H1, sol) - crossprod(H2, blups)
    Theta[i , ] = solve(V, v)
    D[i, ] = diag(solve(V))
  }
  
  # sig2 is sigma squared
  
  SE = sqrt(sig**2) * sqrt(D)
  Pval = 2 * pnorm(-abs(Theta / SE))
  
  ## end time here
  end.time = Sys.time()
  
  # create output dataframe
  gallop.out.df = data.frame(
    SNP = SNP.names,
    cs.est = Theta[,1],
    cs.se = SE[,1],
    cs.t = Theta[,1] / SE[,1],
    cs.pval = Pval[,1],
    lon.est = Theta[,2],
    lon.se = SE[,2],
    lon.t = Theta[,2] / SE[,2],
    lon.pval = Pval[,2],
    method = rep("GALLOP", length(SNP.names))
  )
  
  out.list = list(
    output = gallop.out.df,
    time.taken.oneoff = end.oneoff.time - start.time,
    time.taken.SNPs = end.time - end.oneoff.time,
    time.taken.total = end.time - start.time
  )
  return(out.list)
  
}

# tvc
gallop_function2 = function(phenoData, SNP.matrix, SNP.names, mod1, k = 6){
  
  colnames(phenoData) = c("ID", "Sex", "tvc", "Time", "Height", "Weight")
  phenoData$Time = phenoData$Time - mean(phenoData$Time, na.rm=T)  # centre time to "To deal with potential multicolinearity caused by adding interaction effect of SNP x time"
  phenoData = phenoData[,-1] # remove ID column
  
  ## start time here
  start.time = Sys.time()
  
  # Extract variance components and compute penalty matrix (P)
  varcor = nlme::VarCorr(mod1)
  G = diag(as.numeric(varcor[1:2,1]))
  sig = as.numeric(varcor[3,2])
  P = solve(G / sig ^ 2)
  
  # Put data in convenient arrays and vector
  TT =  cbind(1, phenoData[, "Time"]) # matrix with column of ones and time at each measurement
  nxy = ncol(phenoData)
  X = as.matrix(cbind(1, phenoData[ , -nxy])) # data matrix with no ID or outcome column
  nx = ncol(X)
  y = phenoData[ , nxy] # outcome
  
  # Compute components of block-diagonal system with covariates  (without SNP)
  # Additionally compute and store object SS = Rot %*% Si, which is used later on
  ncov = 3 # number of covariates
  n = nrow(SNP.matrix) # number of individuals
  k = k # maximum number of outcome measurements for an individual
  
  A21 = matrix(NA, 2 * n , 2 + ncov)
  q2  = rep(NA, 2 * n)
  SS = matrix(NA, 2 * n , 2)
  
  for (i in 1 : n ) {
    
    uk = (i - 1) * k + (1 : k)
    u2 = (i - 1) * 2 + (1 : 2)
    Ti = TT[uk, ]
    Si = crossprod(Ti, Ti)
    sv = svd(Si + P)
    Rot = sqrt(1 /sv$d) * sv$u
    Q = Rot %*% t(Ti)
    SS[u2, ] = Rot %*% Si
    A21[u2, ] = Q %*% X[uk,  ]
    q2[u2] = Q %*% y[uk]
  }
  
  q1 = crossprod(X, y)
  A11 = crossprod(X)
  # Solve the system (20)
  Q = A11 - crossprod(A21)
  q = q1 - crossprod(A21, q2)
  sol = solve(Q, q)
  blups = q2 - A21 %*% sol
  
  # Compute sums of products per subject involved in the crossprod(X, G), crossprod(G) and crossprod(G, y). We use row-wise Kronecker product to avoid repeating SNP vector k times
  ex = matrix(1, 1, ncov + 2)
  et = matrix(1, 1, 2)
  XTk = kronecker(et, X) * kronecker(TT, ex) ## check here for how GALLOP handles TVC
  TTk = kronecker(et, TT) * kronecker(TT, et)
  Tyk = y * TT
  XTs = matrix(0, n, ncol(XTk))
  TTs = matrix(0, n, ncol(TTk))
  Tys = matrix(0, n, 2)
  AtS = matrix(0, n, 2 * nx)
  for (i in 1:n) {
    uk = (i - 1) * k + (1 : k)
    XTs[i, ] = apply(XTk[uk, ], 2, sum)
    TTs[i, ] = apply(TTk[uk, ], 2, sum)
    Tys[i, ] = apply(Tyk[uk, ], 2, sum)
    u2 = (i - 1) * 2 + (1 : 2)
    AtS[i, ] = c(crossprod(A21[u2, ], SS[u2, ]))
  }
  
  # SNPs start here
  end.oneoff.time = Sys.time()
  
  SNPS = SNP.matrix
  ns = ncol(SNPS)
  
  # Add SNPs one by one and solve
  Theta = D = matrix(NA, ns, 2)
  for (i in 1 : ns) {
    si = SNPS[, i]
    snp2 = rep(si, each = 2)
    H1 = matrix(crossprod(si, XTs), nx, 2)
    H2 = snp2 * SS
    AtH = matrix(crossprod(si, AtS), nx, 2)
    R = H1 - AtH
    Cfix = solve(Q, R)
    Cran = H2 - A21 %*% Cfix
    GtG = matrix(crossprod(si ^ 2, TTs), 2, 2)
    Gty = matrix(crossprod(si, Tys), 2, 1)
    V = GtG - crossprod(H1, Cfix) - crossprod(H2, Cran)
    v = Gty - crossprod(H1, sol) - crossprod(H2, blups)
    Theta[i , ] = solve(V, v)
    D[i, ] = diag(solve(V))
  }
  
  # sig2 is sigma squared
  
  SE = sqrt(sig**2) * sqrt(D)
  Pval = 2 * pnorm(-abs(Theta / SE))
  
  ## end time here
  end.time = Sys.time()
  
  # create output dataframe
  gallop.out.df = data.frame(
    SNP = SNP.names,
    cs.est = Theta[,1],
    cs.se = SE[,1],
    cs.t = Theta[,1] / SE[,1],
    cs.pval = Pval[,1],
    lon.est = Theta[,2],
    lon.se = SE[,2],
    lon.t = Theta[,2] / SE[,2],
    lon.pval = Pval[,2],
    method = rep("GALLOP", length(SNP.names))
  )
  
  out.list = list(
    output = gallop.out.df,
    time.taken.oneoff = end.oneoff.time - start.time,
    time.taken.SNPs = end.time - end.oneoff.time,
    time.taken.total = end.time - start.time
  )
  return(out.list)
  
}

# non linear? Still only looking for linear effects?
gallop_function1_nonlin = function(phenoData, SNP.matrix, SNP.names, mod1, k = 6){
  
  colnames(phenoData) = c("ID", "Sex", "Time", "Height", "Weight")
  phenoData$Time = phenoData$Time - mean(phenoData$Time, na.rm=T)  # centre time to "To deal with potential multicolinearity caused by adding interaction effect of SNP x time"
  
  # add time^2 as a tvc
  phenoData$Time2 = phenoData$Time**2
  # outcome needs to be the last variable in df
  phenoData = phenoData[,c(1:4,6,5)]
  
  phenoData = phenoData[,-1] # remove ID column
  phenoData[is.na(phenoData)] <- 0 # set NAs as 0, as per GALLOP paper
  
  ## start time here
  start.time = Sys.time()
  
  # Extract variance components and compute penalty matrix (P)
  varcor = nlme::VarCorr(mod1)
  G = diag(as.numeric(varcor[1:2,1]))
  sig = as.numeric(varcor[3,2])
  P = solve(G / sig ^ 2)
  
  # Put data in convenient arrays and vector
  TT =  cbind(1, phenoData[, "Time"]) # matrix with column of ones and time at each measurement
  nxy = ncol(phenoData)
  X = as.matrix(cbind(1, phenoData[ , -nxy])) # data matrix with no ID or outcome column
  nx = ncol(X)
  y = phenoData[ , nxy] # outcome
  
  # Compute components of block-diagonal system with covariates  (without SNP)
  # Additionally compute and store object SS = Rot %*% Si, which is used later on
  ncov = 3 # number of covariates # now three with time^2 included
  n = nrow(SNP.matrix) # number of individuals
  k = k # maximum number of outcome measurements for an individual
  
  A21 = matrix(NA, 2 * n , 2 + ncov)
  q2  = rep(NA, 2 * n)
  SS = matrix(NA, 2 * n , 2)
  
  for (i in 1 : n ) {
    
    uk = (i - 1) * k + (1 : k)
    u2 = (i - 1) * 2 + (1 : 2)
    Ti = TT[uk, ]
    Si = crossprod(Ti, Ti)
    sv = svd(Si + P)
    Rot = sqrt(1 /sv$d) * sv$u
    Q = Rot %*% t(Ti)
    SS[u2, ] = Rot %*% Si
    A21[u2, ] = Q %*% X[uk,  ]
    q2[u2] = Q %*% y[uk]
  }
  
  q1 = crossprod(X, y)
  A11 = crossprod(X)
  # Solve the system (20)
  Q = A11 - crossprod(A21)
  q = q1 - crossprod(A21, q2)
  sol = solve(Q, q)
  blups = q2 - A21 %*% sol
  
  # Compute sums of products per subject involved in the crossprod(X, G), crossprod(G) and crossprod(G, y). We use row-wise Kronecker product to avoid repeating SNP vector k times
  ex = matrix(1, 1, ncov + 2)
  et = matrix(1, 1, 2)
  XTk = kronecker(et, X) * kronecker(TT, ex) ## check here for how GALLOP handles TVC
  TTk = kronecker(et, TT) * kronecker(TT, et)
  Tyk = y * TT
  XTs = matrix(0, n, ncol(XTk))
  TTs = matrix(0, n, ncol(TTk))
  Tys = matrix(0, n, 2)
  AtS = matrix(0, n, 2 * nx)
  for (i in 1:n) {
    uk = (i - 1) * k + (1 : k)
    XTs[i, ] = apply(XTk[uk, ], 2, sum)
    TTs[i, ] = apply(TTk[uk, ], 2, sum)
    Tys[i, ] = apply(Tyk[uk, ], 2, sum)
    u2 = (i - 1) * 2 + (1 : 2)
    AtS[i, ] = c(crossprod(A21[u2, ], SS[u2, ]))
  }
  
  ## SNPs start here
  end.oneoff.time = Sys.time()
  
  SNPS = SNP.matrix
  ns = ncol(SNPS)
  
  # Add SNPs one by one and solve
  Theta = D = matrix(NA, ns, 2)
  for (i in 1 : ns) {
    si = SNPS[, i]
    snp2 = rep(si, each = 2)
    H1 = matrix(crossprod(si, XTs), nx, 2)
    H2 = snp2 * SS
    AtH = matrix(crossprod(si, AtS), nx, 2)
    R = H1 - AtH
    Cfix = solve(Q, R)
    Cran = H2 - A21 %*% Cfix
    GtG = matrix(crossprod(si ^ 2, TTs), 2, 2)
    Gty = matrix(crossprod(si, Tys), 2, 1)
    V = GtG - crossprod(H1, Cfix) - crossprod(H2, Cran)
    v = Gty - crossprod(H1, sol) - crossprod(H2, blups)
    Theta[i , ] = solve(V, v)
    D[i, ] = diag(solve(V))
  }
  
  SE = sqrt(sig**2) * sqrt(D)
  Pval = 2 * pnorm(-abs(Theta / SE))
  
  ## end time here
  end.time = Sys.time()
  
  # create output dataframe
  gallop.out.df = data.frame(
    SNP = SNP.names,
    cs.est = Theta[,1],
    cs.se = SE[,1],
    cs.t = Theta[,1] / SE[,1],
    cs.pval = Pval[,1],
    lon.est = Theta[,2],
    lon.se = SE[,2],
    lon.t = Theta[,2] / SE[,2],
    lon.pval = Pval[,2],
    method = rep("GALLOP", length(SNP.names))
  )
  
  out.list = list(
    output = gallop.out.df,
    time.taken.oneoff = end.oneoff.time - start.time,
    time.taken.SNPs = end.time - end.oneoff.time,
    time.taken.total = end.time - start.time
  )
  return(out.list)
  
}
