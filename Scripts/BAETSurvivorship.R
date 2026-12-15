#############################################################
## Code to fit curve to Baetidae spp mortality rates to data
#############################################################

library(readxl)
library(minpack.lm)
library(tidyverse)
# library(car)
library(boot)

BAETVitalRates <- read_excel("ColoradoInvertSingleTaxon/Data/VitalRates.xlsx", sheet = "Baetid Mortality Rates")
BAETVitalRates <- as.data.frame(BAETVitalRates)

flow.surv.fit <- function(magnitude, mortality, Qmin){
  x <- magnitude # rename x and y
  y <- 1 - mortality # convert to survival
  df <- as.data.frame(cbind(x,y))
  df <- rbind(df, c(Qmin, 1.11))  # make sure we specify that we have 100% survival at Qmin (0.25)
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

surv.fit.BAET <- flow.surv.fit(BAETVitalRates$`Max Event Discharge/Bankfull Discharge`, BAETVitalRates$Mortality, 0.25)
surv.df.BAET <- flow.surv.rate(surv.fit.BAET$m$getPars()[2] , surv.fit.BAET$m$getPars()[1], 4, 0.001, 0.001, 0.25)

# Calculate Development Time Based on Literature
BAETDevRates <- read_excel("ColoradoInvertSingleTaxon/Data/VitalRates.xlsx", sheet = "Baetid Development")
BAETDevRates <- as.data.frame(BAETDevRates)
polyfit <- nlsLM(DevelopmentTime ~ a*Temperature^4 + b* Temperature ^3 + c*Temperature ^2 +d*Temperature  + e, data = BAETDevRates, start = c(a = 1, b =1, c = 1, d = 1, e = 1))

devtime <- function(x){
  a <- 2.525e-03*x^4 -2.508e-01*x^3+  9.379e+00*x^2 -1.580e+02*x +  1.040e+03 
  return(a)
}

MaturationRate <- function(x){
  a <- 1/x
  return(a)
}

# Calculate Temperature Dependent Survival
BAETSurvRate <- read_excel("ColoradoInvertSingleTaxon/Data/VitalRates.xlsx", sheet = "Baetid Survival Rates")
BAETSurvRate <- as.data.frame(BAETSurvRate)

TempSurv_BAET <- function(n){
  a <-  -0.02429*n^2 +0.73459 *n -2.59225 
  return(inv.logit(a))
}

tem <- seq(0, 40, by = 1)
tempBaet <- as.data.frame(cbind(tem, TempSurv_BAET(tem)))