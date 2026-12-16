## maybe this will become a script to combine the plots currently in the thesis
library(dplyr)
library(ggplot2)


folder.names = c("sf0Baseline", "sf1OnlyCsSNPeffects", "sf2NoSNPeffects", "sf3halfSampleSNPeffects", "sf4increaseMe",
                 "sf5halfK", "sf6MCAR", "sf7MAR", "sf8increasingMe", "sf9TVC", "sf10nonlin")

# read in a plotdf 
read_plotdf = function(folder.name){
  
  temp = read.csv(paste0("~/Documents/PhD/Brisbane/SimulationStudy/simFolder/uploadFolder/",
                         folder.name, "/plotdf.csv"))[c(1:100000,1000001:1100000),]
  temp$factor = folder.name
  
  return(temp)
}

# read_plotdf(folder.names[1])

plot.df = read_plotdf(folder.names[1])

for(i in 2:length(folder.names)){
  plot.df = rbind(plot.df, read_plotdf(folder.names[i]))
}

plot.df = plot.df %>% mutate(factor = case_when(
  factor == folder.names[1] ~ "Baseline",
  factor == folder.names[2] ~ "CS SNP effects",
  factor == folder.names[3] ~ "No SNP effects",
  factor == folder.names[4] ~ "Half sample size",
  factor == folder.names[5] ~ "Increased ME",
  factor == folder.names[6] ~ "Half number of outcome waves",
  factor == folder.names[7] ~ "MCAR",
  factor == folder.names[8] ~ "MAR",
  factor == folder.names[9] ~ "Increasing ME",
  factor == folder.names[10] ~ "Large TVC effects",
  factor == folder.names[11] ~ "Nonlinear outcome",
)) %>%
  mutate(factor = factor(factor, levels = c("Baseline", "Half sample size", "Increased ME", "Increasing ME",
                                            "Half number of outcome waves", "MCAR", "MAR", "Large TVC effects",
                                            "Nonlinear outcome", "CS SNP effects", "No SNP effects")))

p1 = plot.df %>% ggplot(aes(x = lmm.cs, y = alt.cs, colour = method)) +
  geom_point(alpha = 0.1) + 
  geom_abline() +
  geom_hline(yintercept = 0, alpha=0.4) +
  geom_vline(xintercept = 0, alpha=0.4) +
  xlab("LMM estimate") + 
  ylab("Approximate method") +
  labs(col = "Approximate method", title = "Cross-sectional effect estimates") +
  theme_minimal() +
  facet_wrap(vars(factor), nrow = 4, ncol = 3, axis.labels = "all_y") +
  theme(legend.position = "bottom")

ggsave(plot = p1, file="~/Documents/PhD/Brisbane/SimulationStudy/simFolder/uploadFolder/CSest.png", width = 210, height = 297, units = "mm")

p2 = plot.df %>% ggplot(aes(x = lmm.lon, y = alt.lon, colour = method)) +
  geom_point(alpha = 0.1) + 
  geom_abline() +
  geom_hline(yintercept = 0, alpha=0.4) +
  geom_vline(xintercept = 0, alpha=0.4) +
  xlab("LMM estimate") + 
  ylab("Approximate method") +
  labs(col = "Approximate method", title = "Longitudinal effect estimates") +
  theme_minimal() +
  facet_wrap(vars(factor), nrow = 4, ncol = 3, axis.labels = "all_y") +
  theme(legend.position = "bottom")

ggsave(plot = p2, file="~/Documents/PhD/Brisbane/SimulationStudy/simFolder/uploadFolder/LONest.png", width = 210, height = 297, units = "mm")

p3 = plot.df %>% ggplot(aes(x = -log10(lmm.cs.p), y = -log10(alt.cs.p), colour = method)) +
  geom_point(alpha = 0.1) + 
  geom_abline() +
  geom_hline(yintercept = 0, alpha=0.4) +
  geom_vline(xintercept = 0, alpha=0.4) +
  xlab("LMM estimate") + 
  ylab("Approximate method") +
  labs(col = "Approximate method", title = "Cross-sectional p-values") +
  theme_minimal() +
  facet_wrap(vars(factor), nrow = 4, ncol = 3, axis.labels = "all_y") +
  theme(legend.position = "bottom")

ggsave(plot = p3, file="~/Documents/PhD/Brisbane/SimulationStudy/simFolder/uploadFolder/CSpval.png", width = 210, height = 297, units = "mm")

p4 = plot.df %>% ggplot(aes(x = -log10(lmm.lon.p), y = -log10(alt.lon.p), colour = method)) +
  geom_point(alpha = 0.1) + 
  geom_abline() +
  geom_hline(yintercept = 0, alpha=0.4) +
  geom_vline(xintercept = 0, alpha=0.4) +
  xlab("LMM estimate") + 
  ylab("Approximate method") +
  labs(col = "Approximate method", title = "Longitudinal p-values") +
  theme_minimal() +
  facet_wrap(vars(factor), nrow = 4, ncol = 3, axis.labels = "all_y") +
  theme(legend.position = "bottom")

ggsave(plot = p4, file="~/Documents/PhD/Brisbane/SimulationStudy/simFolder/uploadFolder/LONpval.png", width = 210, height = 297, units = "mm")


## create a table here:
# maximum magnitude of bias for pvalues
# variance etc
cs.df = plot.df %>% group_by(factor,method) %>% summarise(cs.mean.bias = mean(lmm.cs-alt.cs),
                                           cs.sd.bias = sd(lmm.cs - alt.cs),
                                           cs.max.bias = max(sqrt((lmm.cs-alt.cs)**2)),
                                           cs.mean.log10.pval.dif = mean(log10(lmm.cs.p)-log10(alt.cs.p)),
                                           cs.sd.log10.pval.dif = sd(log10(lmm.cs.p)-log10(alt.cs.p)),
                                           cd.max.log10.pval.dif = max(log10(lmm.cs.p)-log10(alt.cs.p)))

write.csv(x = cs.df, file = "~/Documents/PhD/Brisbane/SimulationStudy/simFolder/uploadFolder/cs.df.csv")

lon.df = plot.df %>% group_by(factor,method) %>% summarise(lon.mean.bias = mean(lmm.lon-alt.lon),
                                                  lon.sd.bias = sd(lmm.lon - alt.lon),
                                                  lon.max.bias = max(sqrt((lmm.lon-alt.lon)**2)),
                                                  lon.mean.log10.pval.dif = mean(log10(lmm.lon.p)-log10(alt.lon.p)),
                                                  lon.sd.log10.pval.dif = sd(log10(lmm.lon.p)-log10(alt.lon.p)),
                                                  lon.max.log10.pval.dif = max(log10(lmm.lon.p)-log10(alt.lon.p)))

write.csv(x = lon.df, file = "~/Documents/PhD/Brisbane/SimulationStudy/simFolder/uploadFolder/lon.df.csv")
