#####################################
# Ramped hydropeaking index, temperature, and flows
#####################################


library(purrr)
library(tidyverse)
library(lubridate)
library(plyr)
library(dplyr)
library(ggplot2)
# data retrieval tool from USGS
library(dataRetrieval)
source("ColoradoInvertSingleTaxon/Scripts/1spFunctions.R")

# Code for HPC - tidyverse has some issues on our HPC because one of the packages is deprecated
# We have to manually load all tidyverse packages
# library(purrr, lib.loc = "/home/ib/kurthena/R_libs/4.2.1")
# library(tibble, lib.loc = "/home/ib/kurthena/R_libs/4.2.1")
# library(tidyr, lib.loc = "/home/ib/kurthena/R_libs/4.2.1")
# library(readr, lib.loc = "/home/ib/kurthena/R_libs/4.2.1")
# library(stringr, lib.loc = "/home/ib/kurthena/R_libs/4.2.1")
# library(forcats, lib.loc = "/home/ib/kurthena/R_libs/4.2.1")
# library(lubridate, lib.loc = "/home/ib/kurthena/R_libs/4.2.1")
# library(plyr, lib.loc = "/home/ib/kurthena/R_libs/4.2.1")
# library(dplyr, lib.loc = "/home/ib/kurthena/R_libs/4.2.1")
# library(ggplot2, lib.loc = "/home/ib/kurthena/R_libs/4.2.1")
# library(dataRetrieval, lib.loc = "/home/ib/kurthena/R_libs/4.2.1")


HYOSmodel <- function(flow.data, temp.data, baselineK, disturbanceK, Qmin, extinct, iteration, peaklist = NULL, peakeach = NULL, stage_output = "all"){
#---------------------------------------------------------------
# set up model
source("ColoradoInvertSingleTaxon/Scripts/HYOSSurvivorship.R")

Q <- as.numeric(flow.data)
temps <- temp.data

degreedays <- as.data.frame(cbind(temps$dts, temps$Temperature * 14))
colnames(degreedays) <- c("dts", "DegreeDay")
degreedays$DegreeDay[degreedays$DegreeDay<0] <- 0
degreedays$dts <- as.POSIXct(degreedays$dts, origin = "1970-01-01")

# need to make ramped increasing hydropeaking index 
hp <- c(rep(peaklist, each = peakeach))

# specify iterations
iterations <- iteration

# baseline K in the absence of disturbance
Kb <- as.numeric(baselineK)
# max K after a big disturbance
Kd <- as.numeric(disturbanceK)

# specify baseline transition probabilities for each species
# 3 stages - we have egg - larval instar V, pupae, and adult
# using eqs 3 to 7 from Birt et al 2009

# using Willis et al 1992, we consolidate life table infor for larval stages I and II (Stage 1),
# larval stages 
# and adults/eggs (Stage 3 with prebreeding census)

G1 = 0.016  # according to Willis et al 1992, average 3 timesteps (0.05/3)
G2 = 0.11/3  # move onto stage 3 (0.11/2) 2 instead of 20
P1 = 0.6666667  # remain in stage (1 1-(1/3))
P2 = 1 - (1/3) # remain in stage 2 (1 - (1/3)) 2 instead of 20


# want to run this for one year, in 14 day timesteps 
timestep <- seq(2, (length(temps$Temperature) + 1), by = 1)

# create an array to put our output into
output.N.array <- array(0, dim = c(length(timestep) + 1))

output.N.list <- list(output.N.array)

# create array to put the total N of all species into
Total.N <- array(0,
                 dim  <-c((length(timestep) +1 ), iterations),
                 dimnames <- list(1:(length(timestep) + 1), 1:iterations))

# create list of arrays w/ abundance data for each spp
reparray <- array(0,
  dim = c(length(timestep) + 1, 3, iterations),
  dimnames = list(1:(length(timestep)+1), c("S1", "S2", "S3"), 1:iterations)
)

output.N.list <- reparray

Qmin <- Qmin
a <- 0.001
g <- 1
h <- surv.fit.HYOS$m$getPars()[2]  
k <- surv.fit.HYOS$m$getPars()[1] 

extinction <- extinct
#-------------------------
# Outer Loop of Iterations
#--------------------------


for (iter in c(1:iterations)) {
  K = Kb # need to reset K for each iteration
  
  # pull random values from a uniform distribution 
  output.N.list[1,1:3, iter]<- runif(3, min = 1, max = (0.3*K))
  
  # we often want to look at different parameter values after we run code, so we create some lists
  
  # list to input Ks
  Klist <- vector()
  Klist[1] <- K
  
  # list to imput flow morts
  flowmortlist <- vector()
  
  Flist <- vector()
  
  emergetime <- vector()
  
  sizelist <- vector()
  delta <- vector()
  TempSurvival <- vector()
  for(c in temps$Temperature){
    
    b <- TempSurv_HYOS(c)
    
    TempSurvival <- append(TempSurvival, b)
  }
  #-------------------------
  # Inner Loop of Timesteps
  #-------------------------
  
  for (t in timestep) {
    
    #----------------------------------------------------------
    # Calculate how many timesteps emerging adults have matured
    t <- t
    emergetime <- append(emergetime, back.count.degreedays(t, 1680, degreedays)) #mean from hauer and stanford 1728.889

    #---------------------------------------------------------
    # Calculate fecundity per adult
    F3 = 235.6 * hydropeaking.mortality(lower = 0.4, upper = 0.6, h = hp[t-1])
    #from Willis Jr & Hendricks, 

    
    # # we can scale fecundity based on the 95% CI of 21.66 (min = 213.94, max = 257.26) 
    if (t > 15) {
      size <- emergetime[t-1]
      sizelist <- append(sizelist, size)
      F3 <- ((7.219 * size) + 180.4) * hydropeaking.mortality(lower = 0.4, upper = 0.6, h = hp[t-1])
    }
    #---------------------------------------------------
    # Calculate the disturbance magnitude-K relationship 
    # Sets to 0 if below the Qmin
    Qf <- as.numeric(Qf.Function(Q[t-1], Qmin, a))
    
    #-------------------------------------------------------------------
    # Calculate K carrying capacity immediately following the disturbance
    K0 <- as.numeric(K + ((Kd-K)*Qf))
    
    # Calculate final K for timestep, including relationship between K and time since disturbance
    K <- post.dist.K(K0, Kb, g, t, Q, Qmin)
    Klist <- append(Klist, K)
    
    #---------------------------------------------
    # Calculate effect of density dependence on fecundity
    
    # Logistic via Rogosch et al. Fish Model
    F3 <- Logistic.Dens.Dependence(F3, K, Total.N[t-1, iter])
    Flist <- append(Flist, F3)
    # 
    # Calculate new transition probabilities based on temperature
    # This is the growth v development tradeoff 
    # don't know if this exists for HYOS - they can emerge under a wide temp gradient (<5 - 25+ C) but relationship between growth and temp 
    # at cold temps, takes 20 timesteps to complete Stage 1
    # at warm temps, take 1 timestep to complete Stage 1
    # create linear eq to describe this, between temps of 5 and 25 C
    # Timesteps = -0.95(TEMP) + 24.75 

    if (30 > temps$Temperature[t-1]){ # Spend about 20 timesteps in Stage 2
      G2 <- 0.04/20 * TempSurvival[t-1]
      P2 <- 1-(1/20) *TempSurvival[t-1]
    } else {
      G2 = 0.04/3 *TempSurvival[t-1]  # make them grow fast when super warm
      P2 = 1 - (1/3) *TempSurvival[t-1]
    }
    # Stage 1 can vary from a few timesteps to many (saw Instar 2 last from 5 to 250 days)
    if (5 <= temps$Temperature[t-1] & temps$Temperature[t-1] <=30 & is.na(emergetime[t] == F)){
      G1 <- 0.36/(emergetime[t-1]) *TempSurvival[t-1]
      P1 <- 1-(1/(emergetime[t-1])) *TempSurvival[t-1]
    }
    if (5 <= temps$Temperature[t-1] & temps$Temperature[t-1] <= 30 & is.na(emergetime[t] == T)) {
      G1 <- 0.36/((-0.95 * temps$Temperature[t-1]) + 24.75) *TempSurvival[t-1]
      P1 <- 1-(1/((-0.95 * temps$Temperature[t-1]) + 24.75))*TempSurvival[t-1]
    }
  
    #-----------------------------------------------
    # Create Lefkovitch Matrix
    
    H1 <- c(P1, 0, F3)
    H2 <- c(G1, P2, 0)
    H3 <- c(0, G2, 0) 
    
    A <- rbind( H1, H2, H3)

    #--------------------------------------
    # Calculate abundances for each stage
    
    output.N.list[t, 1:3, iter] <- A %*% output.N.list[t-1, 1:3, iter] 
    
    #------------------------------------------
    # Calculate immediate mortality due to temperature regime (outside of thermal optima)
  
    #Calculate immediate mortality due to flows
    # mortality due to flooding follows N0 = Nz*e^-hQ
    #s1
    output.N.list[t, 1, iter] <- flood.mortality(output.N.list[t, 1, iter], k, h, Q[t-1], Qmin)
    #s2
    output.N.list[t,2,iter] <- flood.mortality(output.N.list[t,2,iter], k, h, Q[t-1], Qmin)

    
    flowmortlist <- append(flowmortlist, flood.mortality(1, k, h, Q[t-1], Qmin))
    Total.N[t,iter] <- sum(output.N.list[t,,iter])
    #check extinction threshold
    if (Total.N[t, iter] < extinction){
      output.N.list[t,,iter] <- 0
      Total.N[t, iter] <- 0  } 
    #-------------------------
  }  # End Inner Loop  
  #------------------------- 
} #----------------------
# End Outer Loop
#----------------------
if (stage_output == "larvae"){
  return(output.N.list[ ,1:2, ])
}

if (stage_output == "all"){
  return(output.N.list[ , 1:3, ])
}
if (stage_output == "3"){
  return(output.N.list[ , 3, ])
}

if (stage_output == "size"){
  return(sizelist)
  
}
}
