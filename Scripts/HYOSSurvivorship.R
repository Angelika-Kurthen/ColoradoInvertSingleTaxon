#####################################
## Code to fit curve to Hydropsyche spp mortality rates to data
####################################
#Code for HPC
# library(readxl, lib.loc = "/home/ib/kurthena/R_libs/4.2.1")
# library(minpack.lm, lib.loc = "/home/ib/kurthena/R_libs/4.2.1")
# library(readxl, lib.loc = "/home/ib/kurthena/R_libs/4.2.1")
# library(car, lib.loc = "/home/ib/kurthena/R_libs/4.2.1")
# library(boot, lib.loc = "/home/ib/kurthena/R_libs/4.2.1")
# library(data.table, lib.loc = "/home/ib/kurthena/R_libs/4.2.1")
# library(tibble, lib.loc = "/home/ib/kurthena/R_libs/4.2.1")
# library(tidyr, lib.loc = "/home/ib/kurthena/R_libs/4.2.1")
# library(dplyr, lib.loc = "/home/ib/kurthena/R_libs/4.2.1")
# library(purrr, lib.loc = "/home/ib/kurthena/R_libs/4.2.1")
# library(forcats, lib.loc = "/home/ib/kurthena/R_libs/4.2.1")
# library(stringr, lib.loc = "/home/ib/kurthena/R_libs/4.2.1")
# library(readr, lib.loc = "/home/ib/kurthena/R_libs/4.2.1")
# 



library(readxl)
library(minpack.lm)
library(tidyverse)
#library(car)
library(boot)
library(data.table)

HYOSVitalRates <- read_excel("ColoradoInvertSingleTaxon/Data/VitalRates.xlsx", sheet = "Hydropsyche Mortality Rates")
HYOSVitalRates <- as.data.frame(HYOSVitalRates)

flow.surv.fit <- function(magnitude, mortality, Qmin){
  x <- magnitude # rename x and y
  y <- 1 - mortality # convert to survival
  df <- as.data.frame(cbind(x,y))
  df <- rbind(df, c(Qmin, 1))  # make sure we specify that we have 100% survival at Qmin (0.25)
  nls.fit <- nlsLM(formula = (y ~ k* exp(-h*x)), data = df, start = c(k = 1, h = 1)) # fit to negative exponential function
  return(nls.fit)
}

flow.surv.rate <- function(h, k, max, min, interval, Qmin) {
  Q <- seq(min, max, by = interval)
  surv <- k*exp(-h*Q)
  surv.df <- as.data.frame(cbind(Q, surv))
  surv.df$surv[which(surv.df$Q <= Qmin)] <- 1
  return(surv.df)
}

surv.fit.HYOS <- flow.surv.fit(HYOSVitalRates$`Max Event Discharge/Bankfull Discharge`, HYOSVitalRates$Mortality, 0.15)
surv.df.HYOS <- flow.surv.rate(surv.fit.HYOS$m$getPars()[2] , surv.fit.HYOS$m$getPars()[1], 2, 0.001, 0.001, 0.2)

HYOSSurvRates <- read_excel("ColoradoInvertSingleTaxon/Data/VitalRates.xlsx", sheet = "Hydropsyche Survival Rates ")
HYOSSurvRates <- as.data.frame(HYOSSurvRates)

TempSurv_HYOS <- function(x){
  a <- -0.09934*x^2 +3.44127*x -15.47038
  return(inv.logit(a))
}
tem <- seq(0, 40, by = 1)
tempHyos <- as.data.frame(cbind(tem,TempSurv_HYOS(tem)))