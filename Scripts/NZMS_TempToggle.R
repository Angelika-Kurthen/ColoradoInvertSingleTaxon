############################
# Temperature Sensitivity NZMS
#############################

source("ColoradoInvertSingleTaxon/Scripts/1spFunctions.R")
source("ColoradoInvertSingleTaxon/Scripts/NZMS_1sp_Model.R")


# read in Lees Ferry temp and discharge data from 2007 to 2023
temp <- readNWISdv("09380000", "00010", "2007-10-01", "2023-05-01")
discharge <- readNWISdv("09380000", "00060", "2007-10-01", "2023-05-01")

# calculate average yearly flows
flow <- average.yearly.flows(flowdata = discharge, flow.column_name = "X_00060_00003", date.column_name = "Date" )
# calculate average yearly temperatures
temps <- average.yearly.temp(tempdata = temp, temp.column_name = "X_00010_00003", date.column_name = "Date")
# create a timeseries of average temperatures 100 years long
temps <- rep.avg.year(temps, n = 100, change.in.temp = 0, years.at.temp = 0)
# create a timeseries of average flows 100 years long
flows <- do.call("rbind", replicate(100, flow, simplify = FALSE))
# match dates
flows$dts <- as.Date(temps$dts)
# get discharge magnitude by dividing by bankfull discharge 
flows$Discharge <- flows$Discharge/85000

# create sequence of hydropeaking intensities
temp_seq <- seq(0, 10, by = 1)
# makes some vectors for data to go into
means <- vector()
sd <- vector()
sizemeans <- vector()
sizesd <- vector()
S3Yrprod <- vector()
S3Yrprod_sd <- vector()
# cycle though hydropeaking scenarios
for (te in 1:length(temp_seq)){
set.seed(123) # make reproducible
  # model abundances (size structured)
  temps$Temperature <- temps$Temperature + temp_seq[te]
  out <- NZMSmodel(flow.data = flows$Discharge, temp.data = temps, baselineK = 5000, disturbanceK = 9000 , Qmin = 0.3, extinct = 50, iteration = 2, peaklist = 0.17, peakeach = length(temps$Temperature))
  temps$Temperature <- temps$Temperature - temp_seq[te]
  # calculate mean abundances at each timestep
  means.list.NZMS <- mean.data.frame(out, burnin = 260, iteration = 2)
  # for each stage, calculate mean biomass
  s1s <- mean(out[-c(1:260), 1, ]) * (0.02 * mean(c(0.5, 3.2))^2.4315)
  s2s <- mean(out[-c(1:260), 2, ]) * (0.02 * mean(c(3.2, 4))^2.4315)
  s3s <- mean(out[-c(1:260), 3, ]) * (0.02 * mean(c(4, 5.5))^2.4315)
  # sum the mean biomass of each stage to get mean timestep biomass
  sizemeans[te] <- sum(c(s1s, s2s, s3s))
  # produce standard devation
  sizesd[te] <- sd(c(s1s, s2s, s3s))
  # no emerging biomass
  S3Yrprod[te] <- 0
  S3Yrprod_sd[te] <- 0 
  # calculate the average of mean abundances at each hydropeaking intensity
  means[te] <- mean(means.list.NZMS$mean.abund)
  # calculate the standard deviation of mean abundances at each hydropeaking intensity
  sd[te] <- sd(means.list.NZMS$mean.abund, na.rm = T)
  
}

# compile abundance data
NZMS_temp_means <- as.data.frame(cbind(temp_seq, means, sd, rep("NZMS", length(means))))

# compile timeseries biomass data
NZMS_temp_size <- as.data.frame(cbind(temp_seq, sizemeans, sizesd, rep("NZMS", length(sizemeans))))

# compile annual biomass data
NZMS_temp_yrprod <- as.data.frame(cbind(temp_seq, S3Yrprod, S3Yrprod_sd, rep("NZMS", length(sizemeans))))
