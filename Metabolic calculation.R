setwd("~/Desktop")
# biomasses, biomass-specific metabolic rates and assimilation efficiencies are needed.
Data_Resources <- read_xlsx("Data_Resources.xlsx", sheet = 2)  # resources
Data_MetabolicRates <- read_xlsx("Data_metabolicRates.xlsx", sheet = 2) # metabolic coefficients
Data_All <- read_xlsx("Data_All_raw2.xlsx", sheet = 2)  # guild biomasses and traits
library(fluxweb)

# assimilation efficiencies in % from Jochum et al.2017 (based on propN)
Logit_ea <- 0.471*(Data_All$Proportion.N*100) - 2.097 
Data_All$efficiencies <- round(exp(Logit_ea)/(1+exp(Logit_ea)),2)

# assimilation efficiencies for resources in % 
Logit_ea <- 0.471*(Data_Resources$Proportion.N*100) - 2.097 
Data_Resources$efficiencies <- round(exp(Logit_ea)/(1+exp(Logit_ea)),2)

# biomasses in grams
Data_All$Biomass_g_sqm <- Data_All$Biomass_mg_sqm/1000
Data_Resources$Biomass_g_sqm <- 1 # ignore resource biomasses (top-down perspective)

# masses in grams
Data_All$MassMean_g <- (10^Data_All$MassMean_mg)/1000

# Calculate metabolism per biomass 
# merge by metabolic type
Data_All_metabolism <- merge(Data_All, Data_MetabolicRates[,-c(2,7)])

# set the temperatures for different land-use systems
Data_All_metabolism$T_Kelvin[Data_All_metabolism$System=="A"] <- 273.15 + 5.7


# calculate metabolism using the body mass in gram
# ln(Me/M)=ln(i0)+(a-1)*ln(M)-E(1/kT)
Data_All_metabolism$Metabolism_perBiomass_ln <- Data_All_metabolism$ln_i0_watt+
  Data_All_metabolism$PerMass_Exponent*log(Data_All_metabolism$MassMean_g)-
  Data_All_metabolism$E*(1/(0.0000862*Data_All_metabolism$T_Kelvin))

# unlog
# Unitsa re Watt per gram of body mass
Data_All_metabolism$Metabolism_Wg <- exp(Data_All_metabolism$Metabolism_perBiomass_ln)
# metabolic regression graph (log-log coordinates)
ggplot(Data_All_metabolism, aes(x=MassMean_mg, y=log10(Metabolism_Wg),color=MetabolicType))+
  geom_point()+stat_smooth(aes(group=MetabolicType), method='lm')
write.csv(Data_All_metabolism,"Data_All_metabolism.csv")
