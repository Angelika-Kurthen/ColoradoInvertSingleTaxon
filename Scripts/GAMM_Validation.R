##################
# GAMM N Mixture
#################
# data retrieval tool from USGS
#install.packages("dataRetrieval")
library(dataRetrieval)
library(devtools)
library(lubridate)
library(purrr)
library(tidyverse)
library(lubridate)
library(plyr)
library(dplyr)
library(ggplot2)
# data retrieval tool from USGS
library(dataRetrieval)

source("ColoradoInvertSingleTaxon/Scripts/1spFunctions.R")
source("ColoradoInvertSingleTaxon/Scripts/GAMM_1sp_model.R")

temp <- readNWISdv("09380000", "00010", "2007-10-01", "2023-05-01")
temps <- TimestepTemperature(temp)
discharge <- readNWISdv("09380000", "00060", "2007-10-01", "2023-05-01")
flow.magnitude <- TimestepDischarge(discharge, 85000)

# download USGS data and move to Data/ folder 
GAMM.samp <- read_csv("ColoradoInvertSingleTaxon/Data/CHIR-GAMM-NZMSsamp.csv") %>% 
  filter(TaxonID == "GAMM")
GAMM.samp <- merge(GAMM.samp, discharge[, 3:4], by = "Date")
GAMM.samp <- aggregate(GAMM.samp$Concentration, list(GAMM.samp$Date), FUN = mean)

means <- vector()
for (i in 1:length(temps$dts)){
  d <- GAMM.samp[which(GAMM.samp$Group.1 >= temps$dts[i] & GAMM.samp$Group.1 < temps$dts[i+1]),]
  if (any(is.nan(mean(d$x))) == T || any(is.na((d$x) == T))) {
    s = NA
  } else {
    s <- mean(d$x)}
  means <- append(means, s)
  # we know the last value doesn't fit into interval and needs to be manually added
}
means <- as.data.frame(cbind(means, as.Date(temps$dts)))
means$V2 <- as.Date(means$V2, origin = "1970-01-01")
#acf(na.omit(means$means))

set.seed(111)
out <- GAMMmodel(flow.data = flow.magnitude$Discharge, temp.data = temps, disturbanceK = 40000, baselineK = 10000, Qmin = 0.25, extinct = 50, iteration = 1000, peaklist = 0.17, peakeach = length(temps$Temperature))

repdf <- plyr::adply(out, c(1,2,3))
names(repdf) <- c('timesteps', 'stage', 'rep', 'abund')
repdf$timesteps <- as.numeric(as.character(repdf$timesteps))
repdf$timesteps <- as.factor(repdf$timesteps)
means.list.GAMM <- repdf %>%
  dplyr::group_by(timesteps, rep) %>% # combining stages
  dplyr::summarise(abund = sum(abund)) %>%
  ungroup() %>%
  dplyr::group_by(timesteps) %>%
  dplyr::summarise(mean.abund = mean(abund),
                   sd.abund = sd(abund),
                   se.abund = sd(abund)/sqrt(1000)) %>%
  ungroup()

means.list.GAMM <- as.data.frame(cbind(means.list.GAMM[1:404,], temps$dts))
colnames(means.list.GAMM) <- c("timesteps", "mean.abund", "sd.abund", "se.abund", "Date")
means.list.GAMM$Date <- as.Date(as.POSIXct(means.list.GAMM$Date, origin = "1970-01-01"))
means.list.GAMM <- as.data.frame(cbind(means.list.GAMM, means))
means.list.GAMM <- means.list.GAMM[-(1:199), ] # use first 150 as burn in 
cor.df <- na.omit(means.list.GAMM)

# checking for temporal autocorrelation
#acf(cor.df$means) # there is some

#splitting data by lags
cor.df1 <- cor.df %>% slice(which(row_number() %% 2 == 0))
rho1 <- cor.test(cor.df1$mean.abund, cor.df1$means, method = "spearman")
cor.df2 <- cor.df %>%  slice(which(row_number() %% 2 == 1))
rho2 <- cor.test(cor.df2$mean.abund, cor.df2$means, method = "spearman")

rho <- mean(c(rho1$estimate, rho2$estimate))
means.list.GAMMnonas <- na.omit(means.list.GAMM)

rmse.gamm<- sqrt(mean((means.list.GAMMnonas$means - means.list.GAMMnonas$mean.abund)^2))

rmse.gamm.scale <- sqrt(mean((scale(means.list.GAMMnonas$means) - scale(means.list.GAMMnonas$mean.abund))^2))
coverage <- mean(scale(means.list.GAMMnonas$means) >= (scale(means.list.GAMMnonas$mean.abund) - (1.96*rmse.gamm.scale)) & scale(means.list.GAMMnonas$means) <= (scale(means.list.GAMMnonas$mean.abund) + (1.96*rmse.gamm.scale)))
colors <- c("#CCBB44", "black" )


GAMMts <- ggplot(data = means.list.GAMMnonas[-nrow(means.list.GAMMnonas), ], aes(x = Date)) +
  geom_ribbon(aes(ymin = scale(mean.abund) - 1.96 * rmse.gamm.scale,
                  ymax = scale(mean.abund) + 1.96 * rmse.gamm.scale),
              colour = 'transparent',
              alpha = .1,
              fill = "black",
              show.legend = FALSE) +
  
  geom_line(aes(y = scale(mean.abund), color = "Model"), linewidth = 1, alpha = 0.8) +
  geom_line(aes(y = scale(means), color = "Empirical"), linewidth = 1, alpha = 0.8) +
  geom_text(mapping = aes(x = as.Date("2017-12-01"), y = 5, label = paste('rho', "==", 0.41)), parse = TRUE, color = "black", size = 5.5) +
  geom_text(mapping = aes(x = as.Date("2017-12-01"), y = 5.75, label = 'C = 98%'), color = "black", size = 5.5) +
  geom_text(mapping = aes(x = as.Date("2017-12-01"), y = 6.5, label = 'Scaled RMSE = 1.21'), color = "black", size = 5.5) +
  
  labs(y = "Scaled Abundance", title = expression(italic("G. lacustris"))) +
  xlab("") +
  labs(colour = " ") +
  theme_bw() +
  ylim(c(-4, 7)) +
  scale_color_manual(values = colors) +
  theme(text = element_text(size = 15), 
        axis.text.x = element_text(angle = 45, hjust = 1, size = 15),
        axis.text.y = element_text(size = 15)) +
  scale_x_date(date_labels = "%Y")



GAMMraw <- ggplot(data = GAMM.samp, aes(x = Group.1, y = x, group = 1, color = "Model")) +
  geom_point(size = 2,show.legend = F )+
  geom_line(linewidth = 1, alpha = 0.8, show.legend = F) +
  labs(y = "Density", title = expression(italic("G. lacustris"))) +
  xlab("Year") +
  scale_color_manual(values = "#CCBB44") +
  theme_bw() +
  theme(text = element_text(size = 15), 
        axis.text.x = element_text(angle = 45, hjust = 1, size = 15),
        axis.text.y = element_text(size = 15)) +
  scale_x_date(date_labels = "%Y")