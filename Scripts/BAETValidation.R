##############################
## Code to validate BAET model
##############################
library(purrr)
library(tidyverse)
library(lubridate)
library(plyr)
library(dplyr)
library(ggplot2)
# data retrieval tool from USGS
library(dataRetrieval)

# load Baetidae spp model
source("ColoradoInvertSingleTaxon/Scripts/BAET_1sp_Model.R")
# pull discharge and temps from below flaming gorge dam
discharge <- readNWISdv("09234500", "00060", "1986-10-01", "1999-10-06")
# Bankfull discharge for Green River from https://digitalcommons.usu.edu/cgi/viewcontent.cgi?article=7604&context=etd
flow.magnitude <- TimestepDischarge(discharge, 22424.813)
temp <- readNWISdv("09234500", "00010", "2004-02-05", "2023-05-01")
temps <- average.yearly.temp(temp, "X_00010_00003","Date")
temps <- rep.avg.year(temps, 15, change.in.temp = 0, years.at.temp = 15)
# align dates
temps <- temps[20:359,2:3]
temps$dts <- flow.magnitude$dts

out <- BAETmodel(flow.data = flow.magnitude$Discharge, temp.data = temps, disturbanceK = 40000, baselineK = 5000, Qmin = 0.1, extinct = 50, iteration = 1000, peaklist = 0.13, peakeach = length(temps$Temperature), stage_output = "larvae")

# upload larval data from Flaming Gorge Dam 
bugdata <- read_delim("ColoradoInvertSingleTaxon/Data/bugdata.txt", delim = "\t", escape_double = FALSE, col_names = FALSE, trim_ws = TRUE)
bugdata <- as.data.frame(bugdata[-c(1:6, 3732:3740),])
names(bugdata) <- c("Sample", "Location", "Date", "Citation", "Method", "Area", "Density", "Phylum", "Class", "Order", "Family", "Subfamily", "Genus", "Species")
bugdata <- bugdata[which(bugdata$Location == "0.8KDD" | bugdata$Location == "6KDD" | bugdata$Location == "12KDD"),]
bugdata$Date <- as.Date(bugdata$Date, "%m/%d/%Y")
bugdata$Density <- as.numeric(bugdata$Density)
BAETdata <- bugdata[which(bugdata$Date >= "1986-10-01" & bugdata$Family == "Baetidae"), ]

BAET.samp <- aggregate(BAETdata$Density, list(BAETdata$Date), FUN = sum)

means <- vector()
for (i in 1:length(temps$dts)){
  d <- BAET.samp[which(BAET.samp$Group.1 >= temps$dts[i] & BAET.samp$Group.1 < temps$dts[i+1]),]
  if (is.nan(mean(d$x)) == T || is.na(mean(d$x)) == T) {
    s = NA
  } else {
    s<- mean(d$x)}
  means <- append(means, s)
  # we know the last value doesn't fit into interval and needs to be manually added
}
means[length(temps$dts)] <- BAET.samp$x[length(BAET.samp$x)]

means.list.BAET <- mean.data.frame(out, burnin = 200, iteration= 1000)
means.list.BAET <- cbind(means.list.BAET, temps$dts[200:341])
means.list.BAET$`temps$dts` <- as.Date(means.list.BAET$`temps$dts`)

BAET.samp.sum <- na.omit(as.data.frame(cbind(as.Date(means.list.BAET$`temps$dts`), means[200:340])))
BAET.samp.sum$V1 <- as.Date(BAET.samp.sum$V1, origin = "1970-01-01")


cor.df <- left_join(BAET.samp.sum, means.list.BAET, by=c('V1'="temps$dts"), copy = T)


rho <- cor.test((cor.df$V2), (cor.df$mean.abund), method = "spearman")

colors <- c("#66CCEE", "black")

rmse.baet<- sqrt(mean((cor.df$V2 - cor.df$mean.abund)^2))

rmse.baet.scale <- sqrt(mean((scale(cor.df$V2) - scale(cor.df$mean.abund))^2))
# coverage 
coverage <- mean(scale(cor.df$V2) >= (scale(cor.df$mean.abund) - (1.96*rmse.baet.scale)) & scale(cor.df$V2) <= (scale(cor.df$mean.abund) + (1.96*rmse.baet.scale)))

BAETts <- ggplot(data = means.list.BAET, aes(x = `temps$dts`,  y = scale(mean.abund), group = 1, color = "Model")) +
  geom_ribbon(aes(ymin = scale(mean.abund) - 1.96 * rmse.baet.scale,
                  ymax = scale(mean.abund) + 1.96 * rmse.baet.scale),
              colour = 'transparent',
              fill = "black",
              alpha = .1,
              show.legend = F) +
  geom_line(show.legend = T, linewidth = 1, alpha = 0.8) +
  geom_line(data =BAET.samp.sum, aes(x = as.Date(V1, origin = "1970-01-01"), y = scale(V2), color = "Empirical"), linewidth = 1,  show.legend = T, alpha = 0.8)+
  labs(y= "Scaled Abundance", title = expression(paste(italic("Baetidae"), " spp.") ))+
  geom_text(mapping = aes(x = as.Date("1998-01-01"), y =5, label = paste('rho', "==", 0.63)), parse = T, color = "black", size = 5.5)+
  geom_text(mapping = aes(x = as.Date("1998-01-01"), y =5.75, label = paste("C = 89%")), color = "black", size = 5.5)+
  geom_text(mapping = aes(x = as.Date("1998-01-01"), y =6.5, label = paste("Scaled RMSE = 0.96")), color = "black", size = 5.5)+
    xlab("")+
  ylim(c(-4,7))+
  labs(colour=" ")+
  theme_bw()+
  scale_color_manual(values = colors)+
  #scale_y_continuous(
    # sec.axis = sec_axis(~., name="Baetidae Larvae (inds/m2)"
    # ))+
  theme(text = element_text(size = 15), axis.text.x = element_text(angle=45, hjust = 1, size = 15), 
        axis.text.y = element_text(size = 15), )+
  scale_x_date(date_labels="%Y")

BAETraw <- ggplot(data = BAET.samp.sum, aes(x = V1,  y = V2, group = 1, color = "Model")) +
  geom_line(show.legend = F, linewidth = 1, alpha = 0.8) +
  geom_point(size = 2, show.legend = F)+
  labs(y= "Density", x = "Year", title = expression(paste(italic("Baetidae"), " spp.") ))+
  theme_bw()+
  scale_color_manual(values = "#66CCEE")+
  theme(text = element_text(size = 15), axis.text.x = element_text(angle=45, hjust = 1, size = 15), 
        axis.text.y = element_text(size = 15), )+
  scale_x_date(date_labels="%Y")