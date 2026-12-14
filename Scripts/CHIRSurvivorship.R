#############################################################
## Code to fit curve to Chirnomus spp mortality rates to data
#############################################################

library(readxl)
library(minpack.lm)
library(tidyverse)
library(boot)

CHIRVitalRates <- read_excel("ColoradoInvertSingleTaxon/Data/VitalRates.xlsx", sheet = "Chiro Mortality Rates")
CHIRVitalRates <- as.data.frame(CHIRVitalRates)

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

surv.fit.CHIR <- flow.surv.fit(CHIRVitalRates$`Max/Bankful`, CHIRVitalRates$Mortality, 0.25)
surv.df.CHIR <- flow.surv.rate(surv.fit.CHIR$m$getPars()[2] , surv.fit.CHIR$m$getPars()[1], 4, 0.001, 0.001, 0.25)


# Calculate Temperature Dependent Survival
CHIRSurvRate <- read_excel("ColoradoInvertSingleTaxon/Data/VitalRates.xlsx", sheet = "Chiro Survival")
CHIRSurvRate <- as.data.frame(CHIRSurvRate)
# TempSurv_CHIR <- function(n){
#     a <- -0.03178*n^2+  1.20308*n -9.25551 
#     return(inv.logit(a))
#  }

#THIS IS THE ONE
TempSurv_CHIR <- function(n){
       a <- -2.164e-04*n^4 + 1.582e-02*n^3 -4.134e-01*n^2+  4.657*n -1.864e+01
  return(inv.logit(a))
       }

tem <- seq(0, 40, by = 1)
tempChir <- as.data.frame(cbind(tem, TempSurv_CHIR(tem)))