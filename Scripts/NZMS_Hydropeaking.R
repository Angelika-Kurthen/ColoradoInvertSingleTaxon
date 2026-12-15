############################
# Hydropeaking Sensitivity NZMS
#############################
# Load necessary libraries
library(doParallel)
library(foreach)

# Load custom functions and data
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
hydropeak <- seq(0.00, 0.7, by = 0.05)

# Detect available cores for parallel execution
cores <- as.numeric(Sys.getenv("SLURM_CPUS_ON_NODE", 1)) # Default to 1 if not running under SLURM
cl <- makeCluster(cores)
registerDoParallel(cl)

# Parallel computation for hydropeaking scenarios
results <- foreach(hyd = 1:length(hydropeak), .combine = rbind) %dopar% {
  set.seed(123 + hyd) # Ensure reproducibility

set.seed(123) # make reproducible
  # model abundances (size structured)
  out <- NZMSmodel(flow.data = flows$Discharge, temp.data = temps, baselineK = 5000, disturbanceK = 9000 , Qmin = 0.3, extinct = 50, iteration = 1000, peaklist = hydropeak[hyd], peakeach = length(temps$Temperature))
  # calculate mean abundances at each timestep
  means.list.NZMS <- mean.data.frame(out, burnin = 260, iteration = 1000)
  # for each stage, calculate mean biomass
  s1s <- mean(out[-c(1:260), 1, ]) * (0.02 * mean(c(0.5, 3.2))^2.4315)
  s2s <- mean(out[-c(1:260), 2, ]) * (0.02 * mean(c(3.2, 4))^2.4315)
  s3s <- mean(out[-c(1:260), 3, ]) * (0.02 * mean(c(4, 5.5))^2.4315)
  # sum the mean biomass of each stage to get mean timestep biomass
  sizemean <- sum(c(s1s, s2s, s3s))
  # produce standard devation
  sizesd <- sd(c(s1s, s2s, s3s))
  # no emerging biomass
  S3Yrprod<- 0
  S3Yrprodsd<- 0
  # calculate the average of mean abundances at each hydropeaking intensity
  mean_abund <- mean(means.list.NZMS$mean.abund)
  # calculate the standard deviation of mean abundances at each hydropeaking intensity
  sd_abund <- sd(means.list.NZMS$mean.abund, na.rm = T)
  # Return the results for this hydropeaking scenario
  c(hydropeak[hyd], mean_abund, sd_abund, sizemean, sizesd, S3Yrprod, S3Yrprodsd)
  
}
stopCluster(cl)

# Compile results into data frames
results_df <- as.data.frame(results)
colnames(results_df) <- c("Hydropeak", "MeanAbund", "SdAbund", "SizeMean", "SizeSd", "S3Yrprod", "S3Yrprodsd")
# Save the results as a CSV file
write.csv(results_df, file = "ColoradoInvertSingleTaxon/Data/nzms_hydropeaking_results.csv", row.names = FALSE)