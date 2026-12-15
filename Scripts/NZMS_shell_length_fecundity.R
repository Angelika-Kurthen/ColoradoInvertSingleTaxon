##----------------------------------------
## Shell Length and Fecundity relationship
##----------------------------------------
VitalRates <- read_excel("ColoradoInvertSingleTaxon/Data/VitalRates.xlsx",  sheet = "Sheet3")

growth <- lm(VitalRates$`NZMS Growth Rate (mm/mo)`~VitalRates$Temperature)


temp_growth <- function(x){
  rate <- growth$coefficients[2]*x + growth$coefficients[1]
  return(rate)
}

timestep_to_mat <- function(x){
  # get growth rate in mm/mo
  # in 2 weeks, it will grow 1/2 as much
    r <- temp_growth(x)/2
    # at a given temperature, it will take a certain number of time step to 
    #a) reach 3.2 and b) 3.9538
    stagedur1 <- (3.2-0.5)/r
    stagedur2 <- (3.9538776 - 0.5)/r
    return(list(round(stagedur1), round(stagedur2)))
}