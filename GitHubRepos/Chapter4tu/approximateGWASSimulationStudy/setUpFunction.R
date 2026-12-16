## script to create 100 SNP matrices, and three sets of 100 SNP affected empirical data

# load req libraries
library(dplyr)
library(tidyr)

# set wd
setwd("Documents/PhD/Brisbane/SimulationStudy/simFolder/")

# read in empirical data
linear.df = read.csv("empData/linear.df.csv")

# simulate SNP matrix function
simulate_SNPs = function(N.SNP, data, MAF.unif.min = 0.05, MAF.unif.max = 0.5, j){
  
  cid.list = data %>% dplyr::select(ID) %>% unique() # list of ids
  N.ind = length(cid.list[[1]]) # number of individuals
  
  oo = seq(1,N.SNP,1) # label each SNP
  col.snp.names = rep(NA,N.SNP)
  for(i in 1:N.SNP){
    col.snp.names[i] = paste0("SNP.",i)
  }
  
  # simulate SNPs
  SNP.matrix = matrix(rep(NA,N.SNP*N.ind), ncol = N.SNP)
  MAF.SNP = runif(N.SNP, min = MAF.unif.min, max = MAF.unif.max)
  for(i in 1:N.SNP){
    SNP.matrix[,i] = rbinom(N.ind,2,MAF.SNP[i])
  }
  
  row.names(SNP.matrix) = cid.list[[1]] # IDs as row names
  colnames(SNP.matrix) = col.snp.names  # labelled SNPs as column names
  
  #out.list = list(
  #  SNP.matrix = SNP.matrix,
  #  SNP.MAFs = MAF.SNP
  #)
  
  write.csv(SNP.matrix, paste0("uploadFolder/SNPMatrices/SNP.matrix.", j, ".csv"), row.names = T)
  
  return() 
}

# simulate 100 SNP matrices
set.seed(2512)
N.SNP = 10000 # trying 100 SNPs
N.iter = 100
for(j in 1:N.iter){
  simulate_SNPs(N.SNP, linear.df, MAF.unif.max = 0.3, j = j)
}

# simulate SNP effects on empirical data function
simulate_SNP_effects = function(data, SNP.matrix, cross.unif.lower = -0.08, cross.unif.higher = 0.08,
                                long.unif.lower = -0.02, long.unif.higher = 0.02, save.folder = "baselineSNPeffects", j){
  
  # N.SNP
  N.SNP = ncol(SNP.matrix)
  
  # simulate SNP coefficients
  SNP.betas = matrix(c(runif(N.SNP,cross.unif.lower,cross.unif.higher),runif(N.SNP,long.unif.lower,long.unif.higher)), ncol = 2) # SNP beta bounds
  row.names(SNP.betas) = colnames(SNP.matrix)
  colnames(SNP.betas) = c("cs","lon")
  
  # adjust cs for lon effect at t0 = 1.5y
  SNP.betas[,1] = SNP.betas[,1] - 1.537*SNP.betas[,2]
  
  # multiply SNP dose with coefficient and sum
  # gives a column for cross sectional and longitudinal
  # longitudinal them multiplied by time in following step
  sa = t(SNP.betas) %*% t(SNP.matrix)
  
  row.names(sa) = c("cs","lon")
  sa.df = data.frame(t(sa),
                     ID = colnames(sa)) %>% 
    mutate(ID = as.integer(ID))
  
  # create df and calculate outcome with additional SNP effects
  data.snp = data %>% left_join(sa.df,by = join_by(ID)) %>%
    mutate(adj.Weight = Weight + cs + lon*Age.years) %>% # TO ADD - when analysing data generated from this, need to adjust for time centre-ing used by methods at the end - other wise overestimation of cs effects
    dplyr::select(ID,Sex,Wave,Age.years,Height,adj.Weight) %>%  data.frame()
  row.names(data.snp) = seq(1,length(data.snp$ID),1)
  colnames(data.snp) = c("ID", "Sex", "Wave", "Age.years", "Height", "Weight")
  
  #out.list = list(
  #  data.SNP.effects = data.snp,
  #  SNP.betas = SNP.betas
  #)
  
  write.csv(data.snp, paste0(save.folder, "/data/data.snp.", j, ".csv"), row.names = F)
  write.csv(SNP.betas, paste0(save.folder, "/SNPBetas/SNP.betas.", j, ".csv"), row.names = F)
  
  return()
}

# simulate baseline data
for(j in 1:N.iter){
  SNP.matrix = as.matrix(read.csv(paste0("uploadFolder/SNPMatrices/SNP.matrix.", j, ".csv"), row.names = 1))
  simulate_SNP_effects(linear.df, SNP.matrix = SNP.matrix, j = j,
                       cross.unif.lower = -0.08, cross.unif.higher = 0.08,
                       long.unif.lower = -0.02, long.unif.higher = 0.02, save.folder = "uploadFolder/baselineSNPeffects")
}

# simulate only cross sectional SNP data
for(j in 1:N.iter){
  SNP.matrix = as.matrix(read.csv(paste0("uploadFolder/SNPMatrices/SNP.matrix.", j, ".csv"), row.names = 1))
  simulate_SNP_effects(linear.df, SNP.matrix = SNP.matrix,
                       cross.unif.lower = -0.08, cross.unif.higher = 0.08,
                       long.unif.lower = 0, long.unif.higher = 0, save.folder = "uploadFolder/onlyCsSNPeffects", j = j)
}

# simulate no SNP data
for(j in 1:N.iter){
  SNP.matrix = as.matrix(read.csv(paste0("uploadFolder/SNPMatrices/SNP.matrix.", j, ".csv"), row.names = 1))
  simulate_SNP_effects(linear.df, SNP.matrix = SNP.matrix,
                       cross.unif.lower = 0, cross.unif.higher = 0,
                       long.unif.lower = 0, long.unif.higher = 0, save.folder = "uploadFolder/noSNPeffects", j = j)
}
