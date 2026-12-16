## script to run on purdue cluster

# packages
library(dplyr)
library(tidyr)
library(slcma)
library(gdsfmt)
library(geex)

# functions

# have removed selective inference

# estFun
estFUN <- function(data) {
  
  function(theta) {
    
    # Fixed covariates: intercept-only models
    r01 <- data$mat.smok.preg - theta[1]
    r02 <- data$mat.age.birth - theta[2]
    r03 <- data$parity - theta[3]
    r04 <- data$birthweight.kg - theta[4]
    
    
    # Design matrices for sequential residualisation
    X1 <- cbind(
      1,
      data$mat.smok.preg,
      data$mat.age.birth,
      data$parity,
      data$birthweight.kg
    )
    
    X2 <- cbind(
      1,
      data$mat.smok.preg,
      data$mat.age.birth,
      data$parity,
      data$birthweight.kg,
      data$edindep_8m,
      data$sexphysabuse_18m
    )
    
    X3 <- cbind(
      1,
      data$mat.smok.preg,
      data$mat.age.birth,
      data$parity,
      data$birthweight.kg,
      data$edindep_8m,
      data$edindep_21m,
      data$sexphysabuse_18m,
      data$sexphysabuse_30m
    )
    
    X4 <- cbind(
      1,
      data$mat.smok.preg,
      data$mat.age.birth,
      data$parity,
      data$birthweight.kg,
      data$edindep_8m,
      data$edindep_21m,
      data$edindep_33m,
      data$sexphysabuse_18m,
      data$sexphysabuse_30m,
      data$sexphysabuse_42m,
      data$sexphysabuse_57m
    )
    
    X5 <- cbind(
      1,
      data$mat.smok.preg,
      data$mat.age.birth,
      data$parity,
      data$birthweight.kg,
      data$edindep_8m,
      data$edindep_21m,
      data$edindep_33m,
      data$edindep_61m,
      data$sexphysabuse_18m,
      data$sexphysabuse_30m,
      data$sexphysabuse_42m,
      data$sexphysabuse_57m,
      data$sexphysabuse_69m
    )
    
    
    # Sequential residuals
    r1 <- data$edindep_8m -
      drop(X1 %*% theta[5:9])
    
    r2 <- data$edindep_21m -
      drop(X2 %*% theta[10:16])
    
    r3 <- data$edindep_33m -
      drop(X3 %*% theta[17:25])
    
    r4 <- data$edindep_61m -
      drop(X4 %*% theta[26:37])
    
    r5 <- data$edindep_6y -
      drop(X5 %*% theta[38:51])
    
    
    # Design matrix for all FWL regressions
    Z <- cbind(
      1,
      r01, r02, r03, r04,
      r1, r2, r3, r4, r5
    )
    
    
    # Individual exposure residuals
    tx1 <- data$sexphysabuse_18m -
      drop(Z %*% theta[52:61])
    
    tx2 <- data$sexphysabuse_30m -
      drop(Z %*% theta[62:71])
    
    tx3 <- data$sexphysabuse_42m -
      drop(Z %*% theta[72:81])
    
    tx4 <- data$sexphysabuse_57m -
      drop(Z %*% theta[82:91])
    
    tx5 <- data$sexphysabuse_69m -
      drop(Z %*% theta[92:101])
    
    
    # Combined exposure residual
    txA <- (
      data$sexphysabuse_18m +
        data$sexphysabuse_30m +
        data$sexphysabuse_42m +
        data$sexphysabuse_57m +
        data$sexphysabuse_69m
    ) - drop(Z %*% theta[102:111])
    
    
    # Outcome residual
    y_res <- data$Y -
      drop(Z %*% theta[112:121])
    
    
    # Outcome regressions
    eta1 <- theta[122]
    beta1 <- theta[123]
    
    eta2 <- theta[124]
    beta2 <- theta[125]
    
    eta3 <- theta[126]
    beta3 <- theta[127]
    
    eta4 <- theta[128]
    beta4 <- theta[129]
    
    eta5 <- theta[130]
    beta5 <- theta[131]
    
    etaA <- theta[132]
    betaA <- theta[133]
    
    
    # Regression residuals
    eps1 <- y_res - eta1 - beta1 * tx1
    eps2 <- y_res - eta2 - beta2 * tx2
    eps3 <- y_res - eta3 - beta3 * tx3
    eps4 <- y_res - eta4 - beta4 * tx4
    eps5 <- y_res - eta5 - beta5 * tx5
    epsA <- y_res - etaA - betaA * txA
    
    # Helper function for regression estimating equations
    moments <- function(resid, X) {
      as.vector(t(X * resid))
    }
    
    # Stacked equations
    
    c(
      
      # Fixed covariate residualisation
      r01,
      r02,
      r03,
      r04,
      
      
      # Time-varying covariate resiualisation
      moments(r1, X1),
      moments(r2, X2),
      moments(r3, X3),
      moments(r4, X4),
      moments(r5, X5),
      
      
      # FWL exposures
      moments(tx1, Z),
      moments(tx2, Z),
      moments(tx3, Z),
      moments(tx4, Z),
      moments(tx5, Z),
      moments(txA, Z),
      
      
      # FWL outcome
      moments(y_res, Z),
      
      
      # Outcome regressions
      eps1,
      tx1 * eps1,
      
      eps2,
      tx2 * eps2,
      
      eps3,
      tx3 * eps3,
      
      eps4,
      tx4 * eps4,
      
      eps5,
      tx5 * eps5,
      
      epsA,
      tx_sum * epsA
      
    )
  }
}

# corrected maxt CI and P procedure
# input data or myslcma?
max_t_sandwich = function(data){
  
  #### run all models
  # Fixed covariates: intercept-only models
  m01 <- lm(mat.smok.preg ~ 1, data=data)
  m02 <- lm(mat.age.birth ~ 1, data=data)
  m03 <- lm(parity ~ 1, data=data)
  m04 <- lm(birthweight.kg ~ 1, data=data)
  
  # Sequential residualisation of time-varying covariates
  m1 <- lm(edindep_8m ~ mat.smok.preg + mat.age.birth +
             parity + birthweight.kg, data=data)
  
  m2 <- lm(edindep_21m ~ mat.smok.preg + mat.age.birth +
             parity + birthweight.kg + edindep_8m +
             sexphysabuse_18m, data=data)
  
  m3 <- lm(edindep_33m ~ mat.smok.preg + mat.age.birth +
             parity + birthweight.kg + edindep_8m + edindep_21m +
             sexphysabuse_18m + sexphysabuse_30m, data=data)
  
  m4 <- lm(edindep_61m ~ mat.smok.preg + mat.age.birth +
             parity + birthweight.kg + edindep_8m + edindep_21m +
             edindep_33m + sexphysabuse_18m + sexphysabuse_30m +
             sexphysabuse_42m + sexphysabuse_57m, data=data)
  
  m5 <- lm(edindep_6y ~ mat.smok.preg + mat.age.birth +
             parity + birthweight.kg + edindep_8m + edindep_21m +
             edindep_33m + edindep_61m + sexphysabuse_18m +
             sexphysabuse_30m + sexphysabuse_42m +
             sexphysabuse_57m + sexphysabuse_69m, data=data)
  
  
  # Generate residuals
  data$r01 <- resid(m01)
  data$r02 <- resid(m02)
  data$r03 <- resid(m03)
  data$r04 <- resid(m04)
  
  data$r1 <- resid(m1)
  data$r2 <- resid(m2)
  data$r3 <- resid(m3)
  data$r4 <- resid(m4)
  data$r5 <- resid(m5)
  
  # Individual exposure regressions
  m6 <- lm(sexphysabuse_18m ~ r01 + r02 + r03 + r04 +
             r1 + r2 + r3 + r4 + r5, data=data)
  
  m7 <- lm(sexphysabuse_30m ~ r01 + r02 + r03 + r04 +
             r1 + r2 + r3 + r4 + r5, data=data)
  
  m8 <- lm(sexphysabuse_42m ~ r01 + r02 + r03 + r04 +
             r1 + r2 + r3 + r4 + r5, data=data)
  
  m9 <- lm(sexphysabuse_57m ~ r01 + r02 + r03 + r04 +
             r1 + r2 + r3 + r4 + r5, data=data)
  
  m10 <- lm(sexphysabuse_69m ~ r01 + r02 + r03 + r04 +
              r1 + r2 + r3 + r4 + r5, data=data)
  
  
  # Combined exposure regression
  m11 <- lm(I(sexphysabuse_18m + sexphysabuse_30m +
                sexphysabuse_42m + sexphysabuse_57m +
                sexphysabuse_69m) ~ r01 + r02 + r03 + r04 +
              r1 + r2 + r3 + r4 + r5, data=data)
  
  
  # Outcome regression
  m12 <- lm(Y ~ r01 + r02 + r03 + r04 +
              r1 + r2 + r3 + r4 + r5, data=data)
  
  
  # Generate FWL residuals
  data$tx1 <- resid(m6)
  data$tx2 <- resid(m7)
  data$tx3 <- resid(m8)
  data$tx4 <- resid(m9)
  data$tx5 <- resid(m10)
  data$txA <- resid(m11)
  data$y_res <- resid(m12)
  
  
  te1 <- lm(y_res ~ tx1, data=data)
  te2 <- lm(y_res ~ tx2, data=data)
  te3 <- lm(y_res ~ tx3, data=data)
  te4 <- lm(y_res ~ tx4, data=data)
  te5 <- lm(y_res ~ tx5, data=data)
  teA <- lm(y_res ~ txA, data=data)
  
  #### input coefs
  start <- c(
    # Initial residualisation: fixed covariates
    coef(m01),
    coef(m02),
    coef(m03),
    coef(m04),
    
    # Initial residualisation: time-varying covariates
    coef(m1),
    coef(m2),
    coef(m3),
    coef(m4),
    coef(m5),
    
    # FWL: individual exposures
    coef(m6),
    coef(m7),
    coef(m8),
    coef(m9),
    coef(m10),
    
    # FWL: combined exposure and outcome
    coef(m11),
    coef(m12),
    
    # Outcome regressions
    coef(te1),
    coef(te2),
    coef(te3),
    coef(te4),
    coef(te5),
    coef(teA)
  )
  
  if(length(start) != 133){
    print("Starting coefficient lengths not 133")
  }
  
  #### estFun defined out of this loop
  
  # m_estimation
  results <- m_estimate(
    estFUN = estFUN,
    data = data,
    root_control = setup_root_control(
      start = start
    )
  )
  
  # obtain covariance matrix and coefficients # 133 to 123 are the indices
  sw.coefs = results@estimates[c(123,125,127,129,131,133)]
  Sigma = vcov(results)[c(123,125,127,129,131,133),c(123,125,127,129,131,133)]
  t_obs = sw.coefs / sqrt(diag(Sigma))
  Sigma_r = cov2cor(Sigma)
  
  # make selection
  selection = which.max(abs(t_obs))
  selection.var = c("X1", "X2", "X3", "X4", "X5", "A")[selection]
  
  # max t post selection inference
  set.seed(2512)
  p.maxt <- 1 - pmvt(lower=-rep(max(abs(t_obs)),p),
                     upper= rep(max(abs(t_obs)),p),
                     delta= rep(0,p), 
                     df= d, sigma= Sigma_r, 
                     algorithm=GenzBretz(maxpts=25000))
  
  set.seed(2512)
  t_crit <- qmvt(0.95, tail = "both.tails", df=d,
                 sigma=Sigma_r, 
                 algorithm=GenzBretz(maxpts=150000))$quantile
  
  lower <- sw.coefs[selection] - t_crit*sqrt(diag(Sigma))[selection]
  upper <- sw.coefs[selection] + t_crit*sqrt(diag(Sigma))[selection]
  
  # hypothesis with greatest |t|
  coefficients <- c(selection.var, sw.coefs[selection], lower, upper, p.maxt)
  
  # check in outfile
  print(coefficients)
  
  # return c(variable selected, coef, lower, upper, p-value)
  return(coefficients)
}

# tryCatch for max-t
###################### input new function at this stage ########################
max_t = function(myslcma, data){
  tryCatch(
    #this is the chunk of code we want to run
    {
      noadjust.maxt = slcmaInfer(myslcma, 1, method = "maxt", do.maxtCI=FALSE)
      
      # anything making it into the if statement?
      # print(noadjust.maxt$maxt$coefficients[[2]])
      
      if(noadjust.maxt$maxt$coefficients[[2]] <= 5e-7){
        
        ### new function goes here
        # runs corrected maxt procedure with CI for only CpGs of interest
        adj.maxt = max_t_sandwich(data)
        
        # c(variable selected, coef, lower, upper, p-value)
        return(adj.maxt)
        
      }
      else{
        
        # c(variable selected, coef, NA, NA, p-value)
        return(c(row.names(noadjust.maxt$maxt$coefficients), noadjust.maxt$maxt$coefficients[1], NA, NA, noadjust.maxt$maxt$coefficients[2]))
      }
      #when it throws an error, the following block catches the error
    }, error = function(msg){
      return(NA)
    })
}

#tryCatch for efficient storage
maxt.tc = function(maxt){
  tryCatch(
    {temp = c(maxt[1], maxt[2], maxt[3], maxt[4], maxt[5])
    return(temp)
    }, error = function(msg){
      return(c(NA, NA, NA, NA, NA))
    })
}

# DME SLCMA & post selection inference
DME_SLCMA = function(data, cpg.name){
  
  maxt.in.data = data
  
  data$r01 = lm(mat.smok.preg ~ 1, data=data)$resid
  data$r02 = lm(mat.age.birth ~ 1, data=data)$resid
  data$r03 = lm(parity ~ 1, data=data)$resid
  data$r04 = lm(birthweight.kg ~ 1, data=data)$resid
  data$r1 = lm(edindep_8m ~ mat.smok.preg + mat.age.birth
               + parity + birthweight.kg, data=data)$resid
  data$r2 = lm(edindep_21m ~ mat.smok.preg + mat.age.birth
               + parity + birthweight.kg + edindep_8m + sexphysabuse_18m, data=data)$resid
  data$r3 = lm(edindep_33m ~ mat.smok.preg + mat.age.birth
               + parity + birthweight.kg + edindep_8m + edindep_21m
               + sexphysabuse_18m + sexphysabuse_30m, data=data)$resid
  data$r4 = lm(edindep_61m ~ mat.smok.preg + mat.age.birth
               + parity + birthweight.kg + edindep_8m + edindep_21m + edindep_33m
               + sexphysabuse_18m + sexphysabuse_30m + sexphysabuse_42m + 
                 sexphysabuse_57m, data=data)$resid
  data$r5 = lm(edindep_6y ~ mat.smok.preg + mat.age.birth
               + parity + birthweight.kg + edindep_8m + edindep_21m + edindep_33m
               + edindep_61m + sexphysabuse_18m + sexphysabuse_30m + sexphysabuse_42m + 
                 sexphysabuse_57m + sexphysabuse_69m, data=data)$resid
  
  data$tx1 = lm(sexphysabuse_18m ~ r01 + r02 + r03 + r04 + r1 + r2
                + r3 + r4 + r5, data=data)$resid
  data$tx2 = lm(sexphysabuse_30m ~ r01 + r02 + r03 + r04 + r1 + r2
                + r3 + r4 + r5, data=data)$resid
  data$tx3 = lm(sexphysabuse_42m ~ r01 + r02 + r03 + r04 + r1 + r2
                + r3 + r4 + r5, data=data)$resid
  data$tx4 = lm(sexphysabuse_57m ~ r01 + r02 + r03 + r04 + r1 + r2
                + r3 + r4 + r5, data=data)$resid
  data$tx5 = lm(sexphysabuse_69m ~ r01 + r02 + r03 + r04 + r1 + r2
                + r3 + r4 + r5, data=data)$resid
  data$txA = lm(I(sexphysabuse_18m + sexphysabuse_30m + sexphysabuse_42m
                  + sexphysabuse_57m + sexphysabuse_69m) ~ r01 + r02
                + r03 + r04 + r1 + r2 + r3 + r4 + r5, data=data)$resid
  data$y_res = lm(Y ~ r01 + r02 + r03 + r04 + r1 + r2
                  + r3 + r4 + r5, data=data)$resid
  
  te1 = lm(y_res ~ tx1, data=data)
  te2 = lm(y_res ~ tx2, data=data)
  te3 = lm(y_res ~ tx3, data=data)
  te4 = lm(y_res ~ tx4, data=data)
  te5 = lm(y_res ~ tx5, data=data)
  teA = lm(y_res ~ I(tx1 + tx2 + tx3 + tx4 + tx5), data=data)
  
  # return models
  out = list(x1 = te1,
             x2 = te2,
             x3 = te3,
             x4 = te4,
             x5 = te5,
             A = teA)
  
  selection = c(te1$coef[2]*sd(data$tx1),
                te2$coef[2]*sd(data$tx2),
                te3$coef[2]*sd(data$tx3),
                te4$coef[2]*sd(data$tx4),
                te5$coef[2]*sd(data$tx5),
                teA$coef[2]*sd(data$txA))
  
  selection.index = which.max(selection^2)
  
  # print(summary(out[[selection.index]]))
  
  # obtain p-value for selection from SLCMA functions
  myslcma = slcma(Y ~ sexphysabuse_18m + sexphysabuse_30m + sexphysabuse_42m + sexphysabuse_57m + sexphysabuse_69m
                  + Accumulation(sexphysabuse_18m,sexphysabuse_30m,sexphysabuse_42m,sexphysabuse_57m,sexphysabuse_69m), data=data, silent = TRUE)
  
  #si = sel_inf(myslcma)
  # selection, coef, cil, ciu, pval
  #si.out = si.tc(si)
  
  maxt = max_t(myslcma, maxt.in.data)
  # selection, coef, lower, upper, pval
  maxt.out = maxt.tc(maxt)
  
  #dme_slcma.ci = confint(out[[selection.index]])[2,1:2] 
  #dme_slcma.coefs = summary(out[[selection.index]])$coefficients[2,c(1,4)]
  
  return(list(cpg = cpg.name,
              selection = myslcma$fit$actions[[1]],
              maxt = maxt.out))
}

# finds order of samples as they appear in the DNAm matrix
get_sample_indices = function(f, sample.names){
  
  all.samples = read.gdsn(index.gdsn(f, "col.names"))
  indices = which(all.samples %in% sample.names)
  
  return(indices)
}
# returns T/F for if DNAm row is in exposure data
get_sample_selection = function(f, sample.names){
  
  all.samples = read.gdsn(index.gdsn(f, "col.names"))
  selections = all.samples %in% sample.names
  
  return(selections)
}

# applies DME SLCMA to selected individuals in a column
apply_dme_slcma_DNAm_column = function(index, betas, input.data, cpg.names, sample.names){
  
  # get cpg name
  cpg.name = cpg.names[index]
  if(index %% 1000 == 0){print(paste0("CpG: ", index))}

  # create data.frame <------------ assumes betas in same order as input.data
  to.merge = data.frame(Sample_Name = sample.names,
                        Y = betas)
  input.data = input.data %>% left_join(to.merge, by = join_by(Sample_Name))
  
  #print(to.merge)
  #print(input.data)
  
  #input.data$Y = betas
  #input.data = input.data %>% drop_na()
  
  #print(nrow(input.data))
  input.data = input.data %>% drop_na()
  #print(nrow(input.data))
  
  # apply DME SLCMA
  result = DME_SLCMA(input.data, cpg.name)
  
  # return result list
  return(result)
  
}

################################################################################

# file paths
data.path = "/depot/socgen/data/solomon_beer/epigeneticDMEslcma/sexphy_exp.csv"
gds.path = "/depot/socgen/data/ALSPAC_2024/dnam_epic450_g0_g1/sftp/data/betas/450.gds"
save.name = "/depot/socgen/data/solomon_beer/epigeneticDMEslcma/maxt_DME_SLCMA_sexphy_out_200001_400000.rds"

# read in exposure and covariate dataframe
input.data = read.csv(data.path)

# sample names
sample.names = input.data$Sample_Name

# open .GDS file
f = openfn.gds(gds.path)

# find order of samples in DNAm matrix
indices = get_sample_indices(f, sample.names)
# get T/F for DNAm samples in input.data
selections = get_sample_selection(f, sample.names)

cpg.names = read.gdsn(index.gdsn(f, "row.names"))
# create selection list to apply DME SLCMA to the correct DNAm measures for each individual
n.cpg = length(cpg.names)
# selection.list = list(c(rep(TRUE, 1000), rep(FALSE, n.cpg-1000)), selections)
selection.list = list(c(rep(FALSE, 200000), rep(TRUE, 200000), rep(FALSE, n.cpg-400000)), selections)
# selection.list = list(rep(TRUE, n.cpg), selections)

# arrange input data to same order as samples appear in DNAm
input.data = cbind(input.data, indices) %>% arrange(-indices) %>% dplyr::select(-indices)

# check sample names
samples = read.gdsn(index.gdsn(f, "col.names"))
samples = samples[selections]

#print(indices[1:5])
#print(selections[12:15])
#print(input.data$Sample_Name[1:5])
#print(samples[1:5])
#print(length(samples))
#print(sum(samples %in% input.data$Sample_Name))

# apply DME SLCMA: 
appl.list <- apply.gdsn(index.gdsn(f, "matrix"), margin=1,
                  var.index = "absolute", selection = selection.list,
                  FUN=function(index, x)
                    apply_dme_slcma_DNAm_column(index, x,
                                                input.data = input.data, cpg.names = cpg.names, sample.names = samples))

# close .GDS file
closefn.gds(f)

# save output
saveRDS(appl.list, file = save.name)
