######################################
## Code to Validate 
######################################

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

source("ColoradoInvertSingleTaxon/Scripts/1spFunctions.R")
source("ColoradoInvertSingleTaxon/Scripts/HYOS_1sp_Model.R")

# load Water Temperature data from above Diamond Creek Confluence (RM226)
temp <- read.delim("ColoradoInvertSingleTaxon/Data/CRaboveDC_Temp.tsv", header=T)
colnames(temp) <- c("Date", "Temperature")
temp <- subset(temp, Date >= "2004-05-23")
temp$Date <- as.Date(temp$Date, format = "%Y-%m-%d")
temp <- aggregate(temp$Temperature, by = list(temp$Date), FUN = mean)
colnames(temp) <- c("Date", "Temperature")
simtemp <- temp
# all dates
all_dates <- as.data.frame(seq.Date(from = as.Date("2004-05-23"), to = as.Date("2024-08-23"), by = "days"))
names(all_dates) <- "Date"
# join them
temp <- full_join(temp, all_dates)


simtemp$Date <- yday(simtemp$Date)
simtemp <- simtemp %>% group_by(Date) %>% dplyr::summarise(Temperature = mean(Temperature))


temp$Temperature[which(is.na(temp$Temperature)==T)] <- simtemp$Temperature[yday(temp$Date[which(is.na(temp$Temperature)==T)])]
temp <-temp[order(temp$Date),]
temps <- TimestepTemperature(temp) # intermittantly missing data until  2000-12-26 
# load discharge data from above Diamond Creek Confluence (RM226)
# now for the issues of NAs, need to add in averages 

# that is our filled in temperature data

discharge <- readNWISdv("09404200", "00060", "2004-05-22", "2024-08-23")
discharge <- full_join(discharge, all_dates)
flow.magnitude <- TimestepDischarge(discharge, 85000)

set.seed(111)
out <- HYOSmodel(flow.data = flow.magnitude$Discharge, temp.data = temps, disturbanceK = 40000, baselineK = 10000, Qmin = 0.3, extinct = 50, iteration = 1000, peaklist = 0.17, peakeach = length(temps$Temperature))

HYOSsamp <- read_csv("ColoradoInvertSingleTaxon/Data/HYOSsamp.csv")
HYOS.samp <- aggregate(HYOS.samp$Density, list(HYOS.samp$Date), FUN = mean)
means <- vector()
for (i in 1:length(temps$dts)){
  d <- HYOS.samp[which(HYOS.samp$Group.1 >= temps$dts[i] & HYOS.samp$Group.1 < temps$dts[i+1]),]
  if (any(is.nan(mean(d$x))) == T || any(is.na((d$x) == T))) {
    s = NA
  } else {
    s<- mean(d$x)}
  means <- append(means, s)
  # we know the last value doesn't fit into interval and needs to be manually added
}
means[length(temps$dts)] <- HYOS.samp$x[length(HYOS.samp$x)]

repdf <- plyr::adply(out, c(1,2,3))
names(repdf) <- c('timesteps', 'stage', 'rep', 'abund')
repdf$timesteps <- as.numeric(as.character(repdf$timesteps))
repdf$timesteps <- as.factor(repdf$timesteps)
repdfhyos <- subset(repdf,stage == "S3")
means.list.HYOS<- repdfhyos %>%
  dplyr::group_by(timesteps) %>%
  dplyr::summarise(mean.abund = mean(abund),
                   sd.abund = sd(abund),
                   se.abund = sd(abund)/sqrt(1000)) %>%
  ungroup()



means.list.HYOS <- as.data.frame(cbind(means.list.HYOS[200:530,], temps$dts[199:529]))
colnames(means.list.HYOS) <- c("timesteps", "mean.abund", "sd.abund", "se.abund", "Date")
means.list.HYOS$Date <- as.Date(as.POSIXct(means.list.HYOS$Date, origin = "1970-01-01"))


HYOS.samp.sum <- na.omit(as.data.frame(cbind(as.Date(means.list.HYOS$Date), means[200:530])))
HYOS.samp.sum$V1 <- as.Date(HYOS.samp.sum$V1, origin = "1970-01-01")
HYOS.samp.sum <- HYOS.samp.sum[which(HYOS.samp.sum$V1 < "2022-01-01"),]

#test for temporal autocorrelation
#acf(na.omit(means)) # we have some

# use data splitting method
HYOS.samp.sum1 <- HYOS.samp.sum %>% slice(which(row_number() %% 5 == 0))
HYOS.samp.sum2 <- HYOS.samp.sum %>%  slice(which(row_number() %% 5 == 1))
HYOS.samp.sum3 <- HYOS.samp.sum %>%  slice(which(row_number() %% 5 == 2))
HYOS.samp.sum4 <- HYOS.samp.sum %>%  slice(which(row_number() %% 5 == 3))
HYOS.samp.sum5 <- HYOS.samp.sum %>%  slice(which(row_number() %% 5 == 4))

cor.df <- left_join(HYOS.samp.sum, means.list.HYOS, by=c('V1'="Date"), copy = T)
cor.df1 <- left_join(HYOS.samp.sum1, means.list.HYOS, by=c('V1'="Date"), copy = T)
rho1 <- cor.test((cor.df1$V2), (cor.df1$mean.abund), method = "spearman")

cor.df2 <- left_join(HYOS.samp.sum2, means.list.HYOS, by=c('V1'="Date"), copy = T)
rho2 <- cor.test((cor.df2$V2), (cor.df2$mean.abund), method = "spearman")

cor.df3 <- left_join(HYOS.samp.sum3, means.list.HYOS, by=c('V1'="Date"), copy = T)
rho3 <- cor.test((cor.df3$V2), (cor.df3$mean.abund), method = "spearman")

cor.df4 <- left_join(HYOS.samp.sum4, means.list.HYOS, by=c('V1'="Date"), copy = T)
rho4 <- cor.test((cor.df4$V2), (cor.df4$mean.abund), method = "spearman")

cor.df5 <- left_join(HYOS.samp.sum5, means.list.HYOS, by=c('V1'="Date"), copy = T)
rho5 <- cor.test((cor.df5$V2), (cor.df5$mean.abund), method = "spearman")



rho <- mean(c(rho1$estimate, rho2$estimate, rho3$estimate, rho4$estimate, rho5$estimate))
sd <- sd(c(rho1$estimate, rho2$estimate, rho3$estimate))

colors <- c("#AA3377", "black" )

rmse.hyos <- sqrt(mean((cor.df$V2 - cor.df$mean.abund)^2))

rmse.hyos.scale <- sqrt(mean((scale(cor.df$V2) - scale(cor.df$mean.abund))^2))
coverage <- mean(scale(cor.df$V2) >= (scale(cor.df$mean.abund) - (1.96*rmse.hyos.scale)) & scale(cor.df$V2) <= (scale(cor.df$mean.abund) + (1.96*rmse.hyos.scale)))

HYOSts <- ggplot(data = cor.df, aes(x = V1, y = scale(mean.abund), group = 1, color = "Model")) +
  geom_ribbon(aes(ymin = scale(mean.abund) - (1.96 * rmse.hyos.scale),
                  ymax = scale(mean.abund) + (1.96 * rmse.hyos.scale)), 
  alpha = .1,
  fill = "black",
  color = "transparent",
  show.legend = F) +
  geom_line(show.legend = T, linewidth = 1, alpha = 0.8) +
  geom_line(data =cor.df, aes(x = V1, y = scale(V2), color = "Empirical"), linewidth = 1, alpha = 0.8,show.legend = T)+
  labs(y="Scaled Abundance")+
  geom_text(mapping = aes(x = as.Date("2015-06-01"), y =5, label = paste('rho', "==", 0.69)), parse = T, color = "black", size = 5.5)+
  geom_text(mapping = aes(x = as.Date("2015-06-01"), y =5.75, label = paste('C = 93%')), color = "black", size = 5.5)+
  geom_text(mapping = aes(x = as.Date("2015-06-01"), y =6.5, label = paste('Scaled RMSE = 1.19')), color = "black", size = 5.5)+
  xlab(" ")+
  ylim(c(-4,7))+
  labs(colour=" ", title = expression(paste(italic("Hydropsyche"), " spp.")))+
  theme_bw()+
  theme(text = element_text(size = 15), axis.text.x = element_text(angle=45, hjust = 1, size = 15), 
        axis.text.y = element_text(size = 15))+
  scale_x_date(date_labels="%Y")+
  scale_color_manual(values = colors)