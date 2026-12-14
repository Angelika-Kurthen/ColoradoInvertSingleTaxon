#########################
## Code to Validate NZMS model
###########################
library(purrr)
library(tidyverse)
library(lubridate)
library(plyr)
library(dplyr)
library(ggplot2)
# data retrieval tool from USGS
library(dataRetrieval)
#install.packages("devtools")
library(devtools)


source("ColoradoInvertSingleTaxon/Scripts/NZMS_1sp_Model.R")

discharge <- readNWISdv("09380000", "00060", "2007-10-01", "2023-05-01")
flow.magnitude <- TimestepDischarge(discharge, 85000)
temp <- readNWISdv("09380000", "00010", "2007-10-01", "2023-05-01")
temps <- TimestepTemperature(temp)

set.seed(333)
out <- NZMSmodel(flow.data = flow.magnitude$Discharge, temp.data = temps, disturbanceK = 9000, baselineK = 5000, Qmin = 0.3, extinct = 50, iteration = 1000, peaklist = 0.17, peakeach = length(temps$Temperature))


means.list.NZMS <- mean.data.frame(out,burnin = 200, iteration= 1000)
means.list.NZMS <- cbind(means.list.NZMS, temps$dts[199:length(temps$dts)])
means.list.NZMS$`temps$dts` <- as.Date(means.list.NZMS$`temps$dts`)

# download USGS data and move to Data/ folder 
NZMS.samp <- read_csv("ColoradoInvertSingleTaxon/Data/CHIR-GAMM-NZMSsamp.csv") %>% 
  filter(TaxonID == "NZMS")
NZMS.samp <- merge(NZMS.samp, discharge[, 3:4], by = "Date")

# adjust for flow using Kennedy et al. 2014 values
NZMS.samp$Concentration <- (NZMS.samp$Concentration/(9e-15 *(NZMS.samp$X_00060_00003 * 0.02831683)^4.1))
NZMS.samp <- aggregate(NZMS.samp$Concentration, list(NZMS.samp$Date), FUN = mean)

means <- vector()
for (i in 1:length(temps$dts)){
  d <- NZMS.samp[which(NZMS.samp$Group.1 %within% interval(temps$dts[i], temps$dts[i+1]) == T),]
  if (is.nan(mean(d$x)) == T) {
    s = NA
  } else {
    s<- mean(d$x)}
  means <- append(means, s)
}

NZMS.samp.sum <- na.omit(as.data.frame(cbind(as.Date(means.list.NZMS$`temps$dts`, format = "%Y-%m-%d"), means[201:406])))
NZMS.samp.sum$V1 <- as.Date(NZMS.samp.sum$V1, origin = "1970-01-01")

# culling data by lags - Temporal autocorrelation: a neglected factor in the study of behavioral repeatability and plasticity  
cor.df <- left_join(NZMS.samp.sum, means.list.NZMS, by=c('V1'="temps$dts"), copy = T)
cor.lm <- lm((cor.df$mean.abund) ~ (cor.df$V2))
cor.test((cor.df$V2+1), (cor.df$mean.abund+1), method = "spearman")


# culling data by lags - Temporal autocorrelation: a neglected factor in the study of behavioral repeatability and plasticity  
NZMS.samp.sum1 <- NZMS.samp.sum %>% slice(which(row_number() %% 3 == 0))
NZMS.samp.sum2 <- NZMS.samp.sum %>%  slice(which(row_number() %% 3 == 1))
NZMS.samp.sum3 <- NZMS.samp.sum %>%  slice(which(row_number() %% 3 == 2))

cor.df1 <- left_join(NZMS.samp.sum1, means.list.NZMS, by=c('V1'="temps$dts"), copy = T)
cor.lm1 <- lm(cor.df1$mean.abund ~ cor.df1$V2)
summary(cor.lm1)
plot(cor.df1$V2, cor.df1$mean.abund)
rho1 <- cor.test((cor.df1$V2+1), (cor.df1$mean.abund+1), method = "spearman")

cor.df2 <- left_join(NZMS.samp.sum2, means.list.NZMS, by=c('V1'="temps$dts"), copy = T)
cor.lm2 <- lm(cor.df2$mean.abund ~ cor.df2$V2)
rho2 <- cor.test((cor.df2$V2+1), (cor.df2$mean.abund+1), method = "spearman")

cor.df3 <- left_join(NZMS.samp.sum3, means.list.NZMS, by=c('V1'="temps$dts"), copy = T)
cor.lm3 <- lm(cor.df3$mean.abund ~ cor.df3$V2)
summary(cor.lm3)
rho3 <- cor.test((cor.df3$V2+1), (cor.df3$mean.abund+1), method = "spearman")

rho <- mean(c(rho1$estimate, rho2$estimate, rho3$estimate))
sd <- sd(c(rho1$estimate, rho2$estimate, rho3$estimate))

rmse.nzms<- sqrt(mean((cor.df$V2 - cor.df$mean.abund)^2))

rmse.nzms.scale <- sqrt(mean((scale(cor.df$V2) - scale(cor.df$mean.abund))^2))
# coverage 
coverage <- mean(scale(cor.df$V2) >= (scale(cor.df$mean.abund) - (1.96*rmse.nzms.scale)) & scale(cor.df$V2) <= (scale(cor.df$mean.abund) + (1.96*rmse.nzms.scale)))
colors <- c("#4477AA","black")
linetypes <- c("solid", "solid")
NZMSts <- ggplot(data = cor.df[-nrow(cor.df), ], aes(x = V1, y = scale(mean.abund), group = 1, color = "Model")) +
  geom_ribbon(aes(ymin = scale(mean.abund) - 1.96 * rmse.nzms.scale,
                  ymax = scale(mean.abund) + 1.96 * rmse.nzms.scale),
              colour = 'transparent',
              alpha = .1,
              fill = "black",
              show.legend = F)+
  geom_line(show.legend = T, linewidth = 1, alpha = 0.8) +
  geom_line(data = cor.df[-nrow(cor.df), ], aes(x =V1, y = scale(V2), color = "Empirical"), linewidth = 1, alpha = 0.8, show.legend = T)+
  labs(y= "Scaled Abundance", title = expression(paste(italic("P. antipodarum"))))+
  ylim(c(-4,7))+
  # Shift the date earlier to move the text left (e.g., from 2018-01-01 to 2017-06-01)
  geom_text(mapping = aes(x = as.Date("2017-06-01"), y = 5, label = paste('rho', "==", 0.63)), parse = T, color = "black", size = 5.5) +
  geom_text(mapping = aes(x = as.Date("2017-06-01"), y = 5.75, label = paste('C = 94%')), color = "black", size = 5.5) +
  geom_text(mapping = aes(x = as.Date("2017-06-01"), y = 6.5, label = paste('Scaled RMSE = 1.19')), color = "black", size = 5.5) +  xlab("")+
  labs(colour=" ")+
  theme_bw()+
  scale_color_manual(values = colors)+
  theme(text = element_text(size = 15), axis.text.x = element_text(angle=45, hjust = 1, size = 15), 
        axis.text.y = element_text(size = 15), )+
  scale_x_date(date_labels="%Y")

NZMSraw <- ggplot(data = NZMS.samp.sum, aes(x = V1, y = V2, group = 1, color = "Model")) +
  geom_line(show.legend = F, linewidth = 1, alpha = 0.8) +
  geom_point(size = 2, show.legend = FALSE) +
  labs(y= "Density", x = "Year", title = expression(paste(italic("P. antipodarum"))))+
  theme_bw()+
  scale_color_manual(values = "#4477AA")+
  theme(text = element_text(size = 15), axis.text.x = element_text(angle=45, hjust = 1, size = 15), 
        axis.text.y = element_text(size = 15), )+
  scale_x_date(date_labels="%Y")
