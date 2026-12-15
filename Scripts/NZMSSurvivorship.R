############################################################
## Code to fit curve to P. anitpodarum mortality rates to data
#############################################################

library(readxl)
library(minpack.lm)
library(tidyverse)
library(boot)

NZMSVitalRates <- read_excel("ColoradoInvertSingleTaxon/Data/VitalRates.xlsx", sheet = "NZMS Mortality Rates")
NZMSVitalRates <- as.data.frame(NZMSVitalRates)

flow.surv.fit <- function(magnitude, mortality, Qmin){
  x <- magnitude # rename x and y
  y <- 1 - mortality # convert to survival
  df <- as.data.frame(cbind(x,y))
  df <- rbind(df, c(Qmin, 1.375))  # make sure we specify that we have 100% survival at Qmin (0.25)
  nls.fit <- nlsLM(formula = (y ~ k* exp(-h*x)), data = df, start = c(k = 1, h = 1)) # fit to negative exponential function
  return(nls.fit)
}

flow.surv.rate <- function(h, k, max, min, interval, Qmin) {
  Q <- seq(min, max, by = interval)
  surv <- k*(exp(-h*Q))
  surv.df <- as.data.frame(cbind(Q, surv))
  surv.df$surv[which(surv.df$Q <= Qmin)] <- 1
  return(surv.df)
}

surv.fit.NZMS <- flow.surv.fit(NZMSVitalRates$`Max Event Discharge/Bankfull Discharge`, NZMSVitalRates$Mortality, 0.25)
surv.df.NZMS <- flow.surv.rate(surv.fit.NZMS$m$getPars()[2] , surv.fit.NZMS$m$getPars()[1], 2, 0.001, 0.001, 0.25)

# Calculating Temperature Dependent Mortality
NZMSSurvRates <- read_excel("ColoradoInvertSingleTaxon/Data/VitalRates.xlsx", sheet = "NZMS Survival Rates")
NZMSSurvRates <- as.data.frame(NZMSSurvRates)
fit <- nlsLM(logit(Survival) ~ a*Temperature^2+ b*Temperature + c, data = NZMSSurvRates, start = c(a = 1, b = 1, c = 1))
TempSurv_NZMS <- function(x){
  y = -0.08814*x^2  +3.09981*x -9.18655 
  return(inv.logit(y))
}


tem <- seq(0, 40, by = 1)
tempNZMS <- as.data.frame(cbind(TempSurv_NZMS(tem)))