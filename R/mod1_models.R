################################################################################
# functions to return mod1
################################################################################

# baseline covariates
# uncorrelated randome effects
baseline_mod1 = function(phenoData){
  
  colnames(phenoData) = c("ID", "Sex", "Time", "Height", "Weight")
  phenoData$Time = phenoData$Time - mean(phenoData$Time, na.rm=T)
  mod1 = lme(Weight ~ Time + Sex + Height, random = list(ID = pdDiag(~Time)),
             data = phenoData,
             na.action = "na.omit",
             control=c(msMaxIter=100, opt="optim")
  )
  
  return(mod1)
  
}

# tvc
tvc_mod1 = function(phenoData){
  
  colnames(phenoData) = c("ID", "Sex", "tvc", "Time", "Height", "Weight")
  phenoData$Time = phenoData$Time - mean(phenoData$Time, na.rm=T)
  mod1 = lme(Weight ~ Sex + tvc*Time + Height, random = list(ID = pdDiag(~Time)),
             data = phenoData,
             na.action = "na.omit",
             control=c(msMaxIter=100, opt="optim")
  )
  
  return(mod1)
  
}

# non lin
quadratic_mod1 = function(phenoData){
  
  colnames(phenoData) = c("ID", "Sex", "Time", "Height", "Weight")
  phenoData$Time = phenoData$Time - mean(phenoData$Time, na.rm=T)
  mod1 = lme(Weight ~ Sex + poly(Time, 2) + Height, random = list(ID = pdDiag(~Time)), data = phenoData, na.action = "na.omit")
  
  return(mod1)
  
}