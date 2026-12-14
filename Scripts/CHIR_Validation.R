##################
# CHIR N Mixture
#################
# data retrieval tool from USGS
#install.packages("dataRetrieval")
library(dataRetrieval)
#install.packages("devtools")
library(devtools)
library(lubridate)
library(parallel)
library(doParallel)
library(foreach)
library(purrr)
library(tidyverse)
library(lubridate)
library(plyr)
library(dplyr)
library(ggplot2)
# data retrieval tool from USGS
library(dataRetrieval)
library(foodbase)

getwd()

source("ColoradoInvertSingleTaxon/Scripts/1spFunctions.R")
source("ColoradoInvertSingleTaxon/Scripts/CHIR_1sp_Model.R")


temp <- readNWISdv("09380000", "00010", "2007-10-01", "2023-05-01")
temps <- TimestepTemperature(temp)
discharge <- readNWISdv("09380000", "00060", "2007-10-01", "2023-05-01")
flow.magnitude <- TimestepDischarge(discharge, 85000)


# download USGS data and move to Data/ folder 
CHIR.samp <- read_csv("ColoradoInvertSingleTaxon/Data/CHIR-GAMM-NZMSsamp.csv") %>% 
  filter(TaxonID == "CHIL")
CHIR.samp <- merge(CHIR.samp, discharge[, 3:4], by = "Date")

# adjust for flow using Kennedy et al. 2014 values
CHIR.samp$Concentration <- (CHIR.samp$Concentration)/(1.3 *(CHIR.samp$X_00060_00003 * 0.0283168)^4.1)
CHIR.samp <- aggregate(CHIR.samp$Concentration, list(CHIR.samp$Date), FUN = mean)

means <- vector()
for (i in 1:length(temps$dts)){
  d <- CHIR.samp[which(CHIR.samp$Group.1 >= temps$dts[i] & CHIR.samp$Group.1 < temps$dts[i+1]),]
  if (any(is.nan(mean(d$x))) == T || any(is.na((d$x) == T))) {
    s = NA
  } else {
    s <- mean(d$x)}
  means <- append(means, s)
  # we know the last value doesn't fit into interval and needs to be manually added
}
means <- as.data.frame(cbind(means, as.Date(temps$dts)))
means$V2 <- as.Date(means$V2, origin = "1970-01-01")

  # Run CHIR model
  set.seed(111)
  out <- CHIRmodel(flow.data = flow.magnitude$Discharge, temp.data = temps, disturbanceK = 40000, 
                   baselineK = 10000, Qmin = 0.25, extinct = 50, iteration = 1000, 
                   peaklist = 0.17, peakeach = length(temps$Temperature) )#, g1s = g1s, g2s = g2s)
  
  # Process the model output
  repdf <- plyr::adply(out, c(1, 2, 3))
  names(repdf) <- c('timesteps', 'stage', 'rep', 'abund')
  repdf$timesteps <- as.numeric(as.character(repdf$timesteps))
  repdf <- subset(repdf, stage == "S1" | stage == "S2")
  means.list.CHIR <- repdf %>%
    dplyr::group_by(timesteps, rep) %>%
    dplyr::summarise(abund = sum(abund)) %>%
    ungroup() %>%
    dplyr::group_by(timesteps) %>%
    dplyr::summarise(mean.abund = mean(abund),
                     sd.abund = sd(abund),
                     se.abund = sd(abund) / sqrt(1000)) %>%
    ungroup()
  
  means.list.CHIR <- as.data.frame(cbind(means.list.CHIR[1:404, ], temps$dts))
  colnames(means.list.CHIR)[5] <- "Date"
  means.list.CHIR <- as.data.frame(cbind(means.list.CHIR, means))
  means.list.CHIR <- means.list.CHIR[-(1:199), ]  # Use first 200 as burn-in
  
  # Calculate Spearman's rho
  cor.df <- na.omit(means.list.CHIR)
  cor.df1 <- cor.df %>% slice(which(row_number() %% 2 == 0))
  rho1 <- cor.test(cor.df1$mean.abund, cor.df1$means, method = "spearman")
  cor.df2 <- cor.df %>% slice(which(row_number() %% 2 == 1))
  rho2 <- cor.test(cor.df2$mean.abund, cor.df2$means, method = "spearman")
  rho <- mean(c(rho1$estimate, rho2$estimate))


rmse.chir<- sqrt(mean((cor.df$means - cor.df$mean.abund)^2))

rmse.chir.scale <- sqrt(mean((scale(cor.df$means) - scale(cor.df$mean.abund))^2))
# coverage 
coverage <- mean(scale(cor.df$means) >= (scale(cor.df$mean.abund) - (1.96*rmse.chir.scale)) & scale(cor.df$means) <= (scale(cor.df$mean.abund) + (1.96*rmse.chir.scale)))



colors <- c("#228833", "black" )
linetypes <- c("solid", "twodash")

means.list.CHIR <- means.list.CHIR[which(means.list.CHIR$Date < "2021-07-07"),]
means.list.CHIR$Date <- as.Date(means.list.CHIR$Date)

CHIRts <- ggplot(data = subset(means.list.CHIR[-nrow(means.list.CHIR), ], !is.na(means)), aes(x = Date,  y = scale(mean.abund), group = 1, color = "Model")) +
  geom_ribbon(aes(ymin = scale(mean.abund) - 1.96 * rmse.chir.scale,
                  ymax = scale(mean.abund) + 1.96 * rmse.chir.scale),
              colour = 'transparent',
              fill = "black",
              alpha = .15,
              show.legend = F) +
  geom_line(show.legend = T, linewidth = 1, alpha = 0.8) +
  geom_line(data = subset(means.list.CHIR[-nrow(means.list.CHIR), ], !is.na(means)),
            aes(x = Date, y = scale(means), color = "Empirical"), linewidth = 1,  show.legend = T, alpha = 0.8)+
  geom_text(mapping = aes(x = as.Date("2018-01-01"), y =5, label = paste('rho', "==", 0.18)), parse = T, color = "black", size = 5.5)+
  geom_text(mapping = aes(x = as.Date("2018-01-01"), y =5.75, label = paste("C = 92%")), color = "black", size = 5.5)+
  geom_text(mapping = aes(x = as.Date("2018-01-01"), y =6.5,label = paste("Scaled RMSE = 1.21")), color = "black", size = 5.5)+
  ylab("Scaled Abundance")+
  xlab("")+
  ylim(c(-4, 7))+
  labs(colour=" ", title = expression(paste(italic("Chironomidae"), " spp.")))+
  theme_bw()+
  scale_color_manual(values = colors)+

theme(text = element_text(size = 15), axis.text.x = element_text(angle=45, hjust = 1, size = 15),
        axis.text.y = element_text(size = 15), )+
  scale_x_date(date_labels="%Y")