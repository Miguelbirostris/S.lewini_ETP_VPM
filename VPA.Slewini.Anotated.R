#These scripts run several functions related to a **Virtual Population Model of the Scalloped Hammerheads (Sphyrna lewini)** in the Eastern Tropical Pacific. 

#This model is desribed in Gomez-Garcia et al (in press) "Virtual Population Analysis of the critically endangered Scalloped Hammerhead (Sphyrna lewini) in the Eastern Tropical Pacific" 

#This code has not been optimized for speed

#Created by Miguel de Jesus Gomez Garcia
#Created: 20-November-2025
#Last edited: 30-Nov-2026
#First uploaded to GitHub on 07-Apr-2026



# Load packages ------------------------------------------------------------

library(doParallel) #Set parallel computing
library(R2jags)     #Main MCMC and Bayesian fitting package
library(MCMCvis)    #Complementary package for traceplot visualization
library(tidyverse)  #Many lifequeality functions
library(viridis)    #Color blind pallettes
library(broom)      #Build summary tables
library(popdemo)    #Easy functions for elasticity
library(patchwork)  #Multiple plots in single figure
library(boot)       #Bootstrap sampling

#Set seed. 
set.seed(2026)

#Create necessary folders

out_dir <- "Products/Slewini" #Separate output directory folder

dir.create(out_dir, recursive = TRUE, showWarnings = T)

# Parallel Computing ------------------------------------------------------

#setup parallel backend to use many processors
cores=detectCores()

cl <- makeCluster(cores/2) #half of your cores not to overload your computer. But you can go higher
#

registerDoParallel(cl)



# Set Base parameters ---------------------------------------------------

#Populate each parameter with appropriate entries ()


# Growth rate k or g 

gs_f_min<-0.1
gs_f_max<-0.161

gs_m_min<-0.12
gs_m_max<-0.155


# Asymptotic growth length from literature

Linf_f_min <- 331 
Linf_f_max <- 376

Linf_m_min <- 308 
Linf_m_max <- 364

# theoretical age at birth t0 from literature

t0_f <- -1.68
t0_m <- -1.18


#Fecundity
#+/-2 to address uncertainity From mexican and Ecuatorian studies 

f_min <- 14
f_max <-26

#Longevity. 

amax_f_min <- 12.5 
amax_f_max <- 24.41

amax_m_min <- 11 
amax_m_max <- 21.1



#From Ecuador, combined sex
L0_min <- 47
L0_max <- 55

#Calculated Age at maturity from Ecuador Lengths

#Age from length function


t_fun <- function(Lt,  #length at time t
                  Lr,  #reference point for length, can be L0 
                  Linf,#L infinity 
                  gs,  #Growth rate k
                  tr   #reference point for age, can be t0
) {
  tr - (1 / gs) * log((Linf - Lt) / (Linf - Lr))
}


#Low gs females
At_f_219.4_max<-t_fun(Lt = 219.4, Lr = L0_min, Linf = Linf_f_min,gs = gs_f_min,tr = t0_f)
#7.66

#High gs females
At_f_219.4_min<-t_fun(Lt = 219.4, Lr = L0_max, Linf = Linf_f_max,gs = gs_f_max,tr = t0_f) #2.778

#Low gs males
At_m_178.1_max<-t_fun(Lt = 178.1, Lr = L0_min, Linf = Linf_m_min,gs = gs_m_min,tr = t0_m) #4.635

#high gs males
At_m_178.1_min<-t_fun(Lt = 178.1, Lr = L0_max, Linf = Linf_m_max,gs = gs_m_max,tr = t0_m) #2.098




# Age at maturity both sexes

amat_f_min <- 6.5
amat_f_max <- 13.5


amat_m_min <- 4 
amat_m_max <- 8.9

n_years_p <-35   #Years to project population

# Check mortality estimates -----------------------------------------------


sink("Products/Slewini/MatrixModel_base.txt") #Change "Mbirostris" to your actual folder destination
cat("
model {

###PRIORS-----------------------------------


#Priors required for estimating ADULT instantaneous mortality rate

  # Growth coefficient
  gs_f ~ dunif(gs_f_min , gs_f_max)
  gs_m ~ dunif(gs_m_min, gs_m_max)


  # Age at maturity
  
  # Females
  amat_f ~ dunif(amat_f_min, amat_f_max)
  amat_m ~ dunif(amat_m_min, amat_m_max)
  
  # Asymptotic length
  Linf_f ~ dunif(Linf_f_min, Linf_f_max)
  Linf_m ~ dunif(Linf_m_min, Linf_m_max)
  
  # Maximum age
  amax_f ~ dunif(amax_f_min, amax_f_max)
  amax_m ~ dunif(amax_m_min, amax_m_max)
  
  #t0_f = t0_f
  #t0_m = t0_m

### NATURAL MORTALITY ESTIMATORS ----------------


#For females

  # Frisk et al. (2001)
  MF_Frisk <- exp(0.42 * log(gs_f) - 0.83)

  # Hisano et al. (2011)
  MF_Hisano1 <- 1.65 / amat_f
  MF_Hisano2 <- 1.65 / (amat_f - t0_f)

  # Then et al. (2015)
  MF_Then1 <- (4.118 * pow(gs_f, 0.73)) * pow(Linf_f, -0.33)
  MF_Then2 <-  4.899 * pow(amax_f, -0.916)

  # Dureuil et al. (2021)
  MF_Dureuil1 <- exp(1.583 - 1.087 * log(amax_f))
  MF_Dureuil2 <- -log(0.0178) / amax_f

  # Pardo et al. (2016, 2018)
  MF_Pardo <- 1 / ((amax_f + amat_f) / 2)
  
  
#For males

  # Frisk et al. (2001)
  MM_Frisk <- exp(0.42 * log(gs_m) - 0.83)

  # Hisano et al. (2011)
  MM_Hisano1 <- 1.65 / amat_m
  MM_Hisano2 <- 1.65 / (amat_m - t0_m)

  # Then et al. (2015)
  MM_Then1 <- (4.118 * pow(gs_m, 0.73)) * pow(Linf_m, -0.33)
  MM_Then2 <- 4.899 * pow(amax_m, -0.916)

  # Dureuil et al. (2021)
  MM_Dureuil1 <- exp(1.583 - 1.087 * log(amax_m))
  MM_Dureuil2 <- -log(0.0178) / amax_m

  # Pardo et al. (2016, 2018)
  MM_Pardo <- 1 / ((amax_m + amat_m) / 2)
  
    # Stage durations. 
    
    
  T_i[1] <- 1               #1 year as neonates
  T_i[2] <- 1               #1 year male juveniles
  T_i[3] <- amat_m-2        #From juveniles to maturity, not capable of producing offspring. Boundary set by amat
  T_i[4] <- amax_m - amat_m #Mature and constantly producing offspring 

  T_i[5] <- 1               #1 year female juveniles
  T_i[6] <- amat_f-2        #From juveniles to maturity, not capable of producing offspring. Boundary set by amat
  T_i[7] <- 1 #Mature and constantly producing offspring 
  T_i[8] <- 1               #1 year resting after giving birth 

}  # end model
")
sink()


win.data_0 <- list(
  gs_f_min = gs_f_min,
  gs_f_max = gs_f_max,
  gs_m_min = gs_m_min,
  gs_m_max = gs_m_max,
  
  amat_f_min = amat_f_min,
  amat_f_max = amat_f_max,
  amat_m_min = amat_m_min,
  amat_m_max = amat_m_max,
  
  Linf_f_min = Linf_f_min,
  Linf_f_max = Linf_f_max,
  Linf_m_min = Linf_m_min,
  Linf_m_max = Linf_m_max,
  
  amax_f_min = amax_f_min,
  amax_f_max = amax_f_max,
  
  amax_m_min = amax_m_min,
  amax_m_max = amax_m_max,
  
  f_min = f_min,
  f_max = f_max,
  
  
  t0_f = t0_f, 
  t0_m = t0_m
  
  
  
)


#Define output to save un model object
params <- c("MM_Frisk", "MF_Frisk", "MM_Hisano1", "MF_Hisano1", "MM_Hisano2", "MF_Hisano2", 
            "MM_Then1", "MF_Then1", "MM_Then2", "MF_Then2","MM_Dureuil1", "MF_Dureuil1", 
            "MM_Dureuil2", "MF_Dureuil2",
            "MM_Pardo", "MF_Pardo",
            "T_i")

#run

out_matrix <- R2jags::jags(
  data = win.data_0,
  inits = NULL,
  parameters.to.save = params,
  model.file = "Products/Slewini/MatrixModel_base.txt",
  n.chains = 2,
  n.iter = 1000,
  n.burnin = 100,
  n.thin = 1,
  DIC = F
)

jags_summary <- out_matrix$BUGSoutput$summary

summary_df <- data.frame(
  Parameter = rownames(jags_summary),
  jags_summary[
    ,
    c("mean", "sd", "2.5%", "97.5%"),
    drop = FALSE
  ],
  row.names = NULL,
  check.names = FALSE
)

write.csv(
  summary_df,
  file.path(out_dir, "Mortality_summary_df.csv"),
  row.names = FALSE
)


# Base Model --------------------------------------------------------------
sink("Products/Slewini/MatrixModel_Base.txt")

cat("
model {

###PRIORS-----------------------------------


#Priors required for estimating ADULT instantaneous mortality rate

  # Growth coefficient
  gs_f ~ dunif(gs_f_min , gs_f_max)
  gs_m ~ dunif(gs_m_min, gs_m_max)


  # Age at maturity
  
  # Females
  amat_f ~ dunif(amat_f_min, amat_f_max)
  amat_m ~ dunif(amat_m_min, amat_m_max)
  
  # Asymptotic length
  Linf_f ~ dunif(Linf_f_min, Linf_f_max)
  Linf_m ~ dunif(Linf_m_min, Linf_m_max)
  
  # Maximum age
  amax_f ~ dunif(amax_f_min, amax_f_max)
  amax_m ~ dunif(amax_m_min, amax_m_max)
  
  #t0_f = t0_f
  #t0_m = t0_m

### NATURAL MORTALITY ESTIMATORS ----------------


#For females

  
  # Then et al. (2015)
 
  MF_Then2 <-  4.899 * pow(amax_f, -0.916)

  # Pardo et al. (2016, 2018)
  MF_Pardo <- 1 / ((amax_f + amat_f) / 2)
  
  
#For males

  # Then et al. (2015)

  MM_Then2 <- 4.899 * pow(amax_m, -0.916)

 
  # Pardo et al. (2016, 2018)
  MM_Pardo <- 1 / ((amax_m + amat_m) / 2)
  
    # Stage durations. 
    
    
  T_i[1] <- 1               #1 year as neonates
  T_i[2] <- 1               #1 year male juveniles
  T_i[3] <- amat_m-2        #From juveniles to maturity, not capable of producing offspring. Boundary set by amat
  T_i[4] <- amax_m - amat_m #Mature and constantly producing offspring 

  T_i[5] <- 1               #1 year female juveniles
  T_i[6] <- amat_f-2        #From juveniles to maturity, not capable of producing offspring. Boundary set by amat
  T_i[7] <- 1               #Mature females reproduce and rest intermitently
  T_i[8] <- 1               #1 year resting after giving birth 
  
  
#Set stage specific mortality priors

 #High Neonate mortality. Literature suggests anywhere between 50 to 90% neonate mortality. This applies to both sexes
 
 M[1] ~ dunif(0.4,0.8) 
 Fs[1] ~ dunif(Fs_neo_l,Fs_neo_h)
 
 #Male Mortality
 
 # Juvenile males
  #High Juvenile mortality. 2x multiplicative term of adult mortality
 
 M[2] ~ dunif(MM_Pardo*2, MM_Then2*2)
 Fs[2] ~ dunif(Fs_juv_m_l,Fs_juv_m_h)
 
   #Male subadult mortality
   
 M[3]  ~ dunif(MM_Pardo, MM_Then2)
 Fs[3]  ~ dunif(Fs_sub_m_l,Fs_sub_m_h)
 
  #Adult Male Mortality
  
 M[4]  ~ dunif(MM_Pardo, MM_Then2)
 Fs[4]  ~ dunif(Fs_a_m_l,Fs_a_m_h)
 
  
 #Female Juvenile mortality
   #High Juvenile mortality. 2x multiplicative term of adult mortality
 
 M[5]  ~ dunif(MF_Pardo*2, MF_Then2*2)
 Fs[5]  ~ dunif(Fs_juv_f_l,Fs_juv_f_h)
 
  #Female subadult mortality, same as adult females
 
 M[6] ~ dunif(MF_Pardo, MF_Then2)
 Fs[6]  ~ dunif(Fs_sub_f_l,Fs_sub_f_h)
 
   #Female Adult mortality.
 
 M[7]  ~ dunif(MF_Pardo, MF_Then2)
 Fs[7]  ~ dunif(Fs_a_f_l,Fs_a_f_h)
 
  #Female Resting mortality, same as adult females
 
 M[8] ~ dunif(MF_Pardo, MF_Then2)
 Fs[8]  ~ dunif(Fs_a_f_l,Fs_a_f_h)
 
 
 #Total Mortality for each stage

for (i in 1:8) {

 Z[i]<- M[i]+Fs[i]
 }
 #Stochastic fecundity

f ~ dunif (f_min,f_max)

# Survival and transition calculations 

# Male survival for stages 1–4
for (i in 1:4) {
  Sa_m[i] <- exp(-Z[i])
}

 #Female survival for stages 1 and 5–8
Sa_f[1] <- exp(-Z[1])  # same shared stage for neonates
for (i in 2:5) {
  Sa_f[i] <- exp(-Z[i + 3])  # maps to Z[5:8]  
  }

 ##Probability of growing to the next step for males y_im[i]

  for (i in 1:4) {


    y_im[i] <-       ((Sa_m[i]^T_i[i]) - (Sa_m[i]^(T_i[i] - 1))) / 
                      (Sa_m[i]^T_i[i] - 1) 
  }

 #Transition probabilities G for males

 for (i in 1:4) {
  G_male[i] <- Sa_m[i] * y_im[i]
  p_male[i] <-  Sa_m[i] * (1 - y_im[i])  
  Dp_m[i]   <- 1 - G_male[i] - p_male[i]
}

##Probability of growing to the next step for females y_if[i]

#shared stage
y_if[1] <- ((Sa_f[1]^T_i[1]) - (Sa_f[1]^(T_i[1] - 1))) / 
                      (Sa_f[1]^T_i[1] - 1)

#Maps to T_i 5:8
  for (i in 2:5) {

    y_if[i] <-   ((Sa_f[i]^T_i[i+3]) - (Sa_f[i]^(T_i[i+3] - 1))) / 
                  (Sa_f[i]^T_i[i+3] - 1)
  }

 #Transition probabilities G for females

 for (i in 1:5) {
  G_female[i] <- Sa_f[i] * y_if[i]
  p_female[i] <-  Sa_f[i] * (1 - y_if[i])  
  Dp_f[i]   <- 1 - G_female[i] - p_female[i]
}

#Calculated fecundity only for reproductive stages:

#Males
fec_a[4] <-  f * N_t[7] / (N_t[7] + N_t[4])  

#Females
fec_a[7] <- f * N_t[4] / (N_t[7] + N_t[4]) 


##Build Matrix A ----------------------------
#row first, then column.
 
A_t[1, 4] <- fec_a[4]  
A_t[1, 7] <- fec_a[7]  *G_female[4]
A_t[2, 1] <- p * G_male[1]
A_t[2, 2] <- p_male[2]
A_t[3, 2] <- G_male[2]
A_t[3, 3] <- p_male[3]
A_t[4, 3] <- G_male[3]
A_t[4, 4] <- p_male[4]
A_t[5, 1] <- (1 - p) * G_female[1]
A_t[5, 5] <- p_female[2]
A_t[6, 5] <- G_female[2]
A_t[6, 6] <- p_female[3]
A_t[7, 6] <- G_female[3]
A_t[7, 7] <- p_female[4]
A_t[7, 8] <- G_female[5]
A_t[8, 7] <- G_female[4]
A_t[8, 8] <- p_female[5]

#POPULATION PROJECTION


  ### INITIAL POPULATION

  # N[stage,time]
  
  
  for (s in 1:8) {
    N[s,1] <- N_t[s]
  }
  
  Population[1] <- sum(N_t[1:8])
  
  #Female sub population. Only subadult or older
  Female_population[1] <- sum(N_t[6:8])
  
  #Project N+1

for (t in 1:n_years_p) {

  # Neonates

  N[1,t+1] <-
    A_t[1,4] * N[4,t] +
    A_t[1,7] * N[7,t]


  # MALES

  # Juvenile males
  N[2,t+1] <-
    A_t[2,1] * N[1,t] +
    A_t[2,2] * N[2,t]

  # Subadult males
  N[3,t+1] <-
    A_t[3,2] * N[2,t] +
    A_t[3,3] * N[3,t]

  # Adult males
  N[4,t+1] <-
    A_t[4,3] * N[3,t] +
    A_t[4,4] * N[4,t]


  # FEMALES

  # Juvenile females
  N[5,t+1] <-
    A_t[5,1] * N[1,t] +
    A_t[5,5] * N[5,t]

  # Subadult females
  N[6,t+1] <-
    A_t[6,5] * N[5,t] +
    A_t[6,6] * N[6,t]

  # Adult females
  N[7,t+1] <-
    A_t[7,6] * N[6,t] +
    A_t[7,7] * N[7,t] +
    A_t[7,8] * N[8,t]

  # Resting females
  N[8,t+1] <-
    A_t[8,7] * N[7,t] +
    A_t[8,8] * N[8,t]
    
    
# TOTAL POPULATION AT END OF YEAR

Population[t+1] <-
  sum(N[1:8,t+1])

#Adult female population

 Female_population[t+1] <- sum(N[6:8,t+1])

# REALIZED ANNUAL POPULATION GROWTH

  pop_change[t] <-    (Population[t+1] / Population[t] - 1) * 100
 
 female_pop_change[t] <- (Female_population[t+1] / Female_population[t] - 1) * 100
}

}  # end model
"
)
sink()


# Low NM ------------------------------------------------------------------
sink("Products/Slewini/MatrixModel_LowNM.txt")

cat("
model {

###PRIORS-----------------------------------


#Priors required for estimating ADULT instantaneous mortality rate

  # Growth coefficient
  gs_f ~ dunif(gs_f_min , gs_f_max)
  gs_m ~ dunif(gs_m_min, gs_m_max)


  # Age at maturity
  
  # Females
  amat_f ~ dunif(amat_f_min, amat_f_max)
  amat_m ~ dunif(amat_m_min, amat_m_max)
  
  # Asymptotic length
  Linf_f ~ dunif(Linf_f_min, Linf_f_max)
  Linf_m ~ dunif(Linf_m_min, Linf_m_max)
  
  # Maximum age
  amax_f ~ dunif(amax_f_min, amax_f_max)
  amax_m ~ dunif(amax_m_min, amax_m_max)
  
  #t0_f = t0_f
  #t0_m = t0_m

### NATURAL MORTALITY ESTIMATORS ----------------


#For females

  # Pardo et al. (2016, 2018)
  MF_Pardo <- 1 / ((amax_f + amat_f) / 2)
  
  
#For males

  # Pardo et al. (2016, 2018)
  MM_Pardo <- 1 / ((amax_m + amat_m) / 2)
  
    # Stage durations. 
    
    
  T_i[1] <- 1               #1 year as neonates
  T_i[2] <- 1               #1 year male juveniles
  T_i[3] <- amat_m-2        #From juveniles to maturity, not capable of producing offspring. Boundary set by amat
  T_i[4] <- amax_m - amat_m #Mature and constantly producing offspring 

  T_i[5] <- 1               #1 year female juveniles
  T_i[6] <- amat_f-2        #From juveniles to maturity, not capable of producing offspring. Boundary set by amat
  T_i[7] <- 1              #Mature females reproduce and rest intermitently
  T_i[8] <- 1               #1 year resting after giving birth 
  
  
#Set stage specific mortality priors

 #High Neonate mortality. Literature suggests anywhere between 50 to 90% neonate mortality. This applies to both sexes
 
 M[1] ~ dunif(0.4,0.8) 
 Fs[1] ~ dunif(Fs_neo_l,Fs_neo_h)
 
 #Male Mortality
 
 # Juvenile males
  #High Juvenile mortality. 2x multiplicative term of adult mortality
 
 M[2] <- MM_Pardo*2
 Fs[2] ~ dunif(Fs_juv_m_l,Fs_juv_m_h)
 
   #Male subadult mortality
   
 M[3]  <- MM_Pardo
 Fs[3]  ~ dunif(Fs_sub_m_l,Fs_sub_m_h)
 
  #Adult Male Mortality
  
 M[4]  <- MM_Pardo
 Fs[4]  ~ dunif(Fs_a_m_l,Fs_a_m_h)
 
  
 #Female Juvenile mortality
   #High Juvenile mortality. 2x multiplicative term of adult mortality
 
 M[5]  <- MF_Pardo*2
 Fs[5]  ~ dunif(Fs_juv_f_l,Fs_juv_f_h)
 
  #Female subadult mortality, same as adult females
 
 M[6] <- MF_Pardo
 Fs[6]  ~ dunif(Fs_sub_f_l,Fs_sub_f_h)
 
   #Female Adult mortality.
 
 M[7]  <- MF_Pardo
 Fs[7]  ~ dunif(Fs_a_f_l,Fs_a_f_h)
 
  #Female Resting mortality, same as adult females
 
 M[8] <- MF_Pardo
 Fs[8]  ~ dunif(Fs_a_f_l,Fs_a_f_h)
 
 
 #Total Mortality for each stage

for (i in 1:8) {

 Z[i]<- M[i]+Fs[i]
 }
 #Stochastic fecundity

f ~ dunif (f_min,f_max)

# Survival and transition calculations 

# Male survival for stages 1–4
for (i in 1:4) {
  Sa_m[i] <- exp(-Z[i])
}

 #Female survival for stages 1 and 5–8
Sa_f[1] <- exp(-Z[1])  # same shared stage for neonates
for (i in 2:5) {
  Sa_f[i] <- exp(-Z[i + 3])  # maps to Z[5:8] 
  }

 ##Probability of growing to the next step for males y_im[i]

  for (i in 1:4) {


    y_im[i] <-       ((Sa_m[i]^T_i[i]) - (Sa_m[i]^(T_i[i] - 1))) / 
                      (Sa_m[i]^T_i[i] - 1) 
  }

 #Transition probabilities G for males

 for (i in 1:4) {
  G_male[i] <- Sa_m[i] * y_im[i]
  p_male[i] <-  Sa_m[i] * (1 - y_im[i])  
  Dp_m[i]   <- 1 - G_male[i] - p_male[i]
}

##Probability of growing to the next step for females y_if[i]

#shared stage
y_if[1] <- ((Sa_f[1]^T_i[1]) - (Sa_f[1]^(T_i[1] - 1))) / 
                      (Sa_f[1]^T_i[1] - 1)

#Maps to T_i 5:8
  for (i in 2:5) {

    y_if[i] <-   ((Sa_f[i]^T_i[i+3]) - (Sa_f[i]^(T_i[i+3] - 1))) / 
                  (Sa_f[i]^T_i[i+3] - 1)
  }

 #Transition probabilities G for females

 for (i in 1:5) {
  G_female[i] <- Sa_f[i] * y_if[i]
  p_female[i] <-  Sa_f[i] * (1 - y_if[i])  
  Dp_f[i]   <- 1 - G_female[i] - p_female[i]
}

#Calculated fecundity only for reproductive stages:

#Males
fec_a[4] <-  f * N_t[7] / (N_t[7] + N_t[4])  

#Females
fec_a[7] <- f * N_t[4] / (N_t[7] + N_t[4]) 


##Build Matrix A ----------------------------
#row first, then column.
 
A_t[1, 4] <- fec_a[4]  
A_t[1, 7] <- fec_a[7]  *G_female[4]
A_t[2, 1] <- p * G_male[1]
A_t[2, 2] <- p_male[2]
A_t[3, 2] <- G_male[2]
A_t[3, 3] <- p_male[3]
A_t[4, 3] <- G_male[3]
A_t[4, 4] <- p_male[4]
A_t[5, 1] <- (1 - p) * G_female[1]
A_t[5, 5] <- p_female[2]
A_t[6, 5] <- G_female[2]
A_t[6, 6] <- p_female[3]
A_t[7, 6] <- G_female[3]
A_t[7, 7] <- p_female[4]
A_t[7, 8] <- G_female[5]
A_t[8, 7] <- G_female[4]
A_t[8, 8] <- p_female[5]

#POPULATION PROJECTION


  ### INITIAL POPULATION

  # N[stage,time]
  
  
  for (s in 1:8) {
    N[s,1] <- N_t[s]
  }
  
  Population[1] <- sum(N_t[1:8])
  
  #Female sub population. Only subadult or older
  Female_population[1] <- sum(N_t[6:8])
  
  #Project N+1

for (t in 1:n_years_p) {

  # Neonates

  N[1,t+1] <-
    A_t[1,4] * N[4,t] +
    A_t[1,7] * N[7,t]


  # MALES

  # Juvenile males
  N[2,t+1] <-
    A_t[2,1] * N[1,t] +
    A_t[2,2] * N[2,t]

  # Subadult males
  N[3,t+1] <-
    A_t[3,2] * N[2,t] +
    A_t[3,3] * N[3,t]

  # Adult males
  N[4,t+1] <-
    A_t[4,3] * N[3,t] +
    A_t[4,4] * N[4,t]


  # FEMALES

  # Juvenile females
  N[5,t+1] <-
    A_t[5,1] * N[1,t] +
    A_t[5,5] * N[5,t]

  # Subadult females
  N[6,t+1] <-
    A_t[6,5] * N[5,t] +
    A_t[6,6] * N[6,t]

  # Adult females
  N[7,t+1] <-
    A_t[7,6] * N[6,t] +
    A_t[7,7] * N[7,t] +
    A_t[7,8] * N[8,t]

  # Resting females
  N[8,t+1] <-
    A_t[8,7] * N[7,t] +
    A_t[8,8] * N[8,t]
    
    
# TOTAL POPULATION AT END OF YEAR

Population[t+1] <-
  sum(N[1:8,t+1])

#Adult female population

 Female_population[t+1] <- sum(N[6:8,t+1])

# REALIZED ANNUAL POPULATION GROWTH

  pop_change[t] <-    (Population[t+1] / Population[t] - 1) * 100
 
 female_pop_change[t] <- (Female_population[t+1] / Female_population[t] - 1) * 100
}

}  # end model
")
sink()



# High NM ------------------------------------------------------------------
sink("Products/Slewini/MatrixModel_HighNM.txt")

cat("
model {

###PRIORS-----------------------------------


#Priors required for estimating ADULT instantaneous mortality rate

  # Growth coefficient
  gs_f ~ dunif(gs_f_min , gs_f_max)
  gs_m ~ dunif(gs_m_min, gs_m_max)


  # Age at maturity
  
  # Females
  amat_f ~ dunif(amat_f_min, amat_f_max)
  amat_m ~ dunif(amat_m_min, amat_m_max)
  
  # Asymptotic length
  Linf_f ~ dunif(Linf_f_min, Linf_f_max)
  Linf_m ~ dunif(Linf_m_min, Linf_m_max)
  
  # Maximum age
  amax_f ~ dunif(amax_f_min, amax_f_max)
  amax_m ~ dunif(amax_m_min, amax_m_max)
  
  #t0_f = t0_f
  #t0_m = t0_m

### NATURAL MORTALITY ESTIMATORS ----------------


#For females

 # Then et al. (2015)
 MF_Then2 <-  4.899 * pow(amax_f, -0.916)
  
#For males

  # Then et al. (2015)
 MM_Then2 <-  4.899 * pow(amax_m, -0.916)
  
    # Stage durations. 
    
    
  T_i[1] <- 1               #1 year as neonates
  T_i[2] <- 1               #1 year male juveniles
  T_i[3] <- amat_m-2        #From juveniles to maturity, not capable of producing offspring. Boundary set by amat
  T_i[4] <- amax_m - amat_m #Mature and constantly producing offspring 

  T_i[5] <- 1               #1 year female juveniles
  T_i[6] <- amat_f-2        #From juveniles to maturity, not capable of producing offspring. Boundary set by amat
  T_i[7] <- 1              #Mature females reproduce and rest intermitently
  T_i[8] <- 1               #1 year resting after giving birth 
  
  
#Set stage specific mortality priors

 #High Neonate mortality. Literature suggests anywhere between 50 to 90% neonate mortality. This applies to both sexes
 
 M[1] ~ dunif(0.4,0.8) 
 Fs[1] ~ dunif(Fs_neo_l,Fs_neo_h)
 
 #Male Mortality
 
 # Juvenile males
  #High Juvenile mortality. 2x multiplicative term of adult mortality
 
 M[2] <- MM_Then2*2
 Fs[2] ~ dunif(Fs_juv_m_l,Fs_juv_m_h)
 
   #Male subadult mortality
   
 M[3]  <- MM_Then2
 Fs[3]  ~ dunif(Fs_sub_m_l,Fs_sub_m_h)
 
  #Adult Male Mortality
  
 M[4]  <- MM_Then2
 Fs[4]  ~ dunif(Fs_a_m_l,Fs_a_m_h)
 
  
 #Female Juvenile mortality
   #High Juvenile mortality. 2x multiplicative term of adult mortality
 
 M[5]  <- MF_Then2*2
 Fs[5]  ~ dunif(Fs_juv_f_l,Fs_juv_f_h)
 
  #Female subadult mortality, same as adult females
 
 M[6] <- MF_Then2
 Fs[6]  ~ dunif(Fs_sub_f_l,Fs_sub_f_h)
 
   #Female Adult mortality.
 
 M[7]  <- MF_Then2
 Fs[7]  ~ dunif(Fs_a_f_l,Fs_a_f_h)
 
  #Female Resting mortality, same as adult females
 
 M[8] <- MF_Then2
 Fs[8]  ~ dunif(Fs_a_f_l,Fs_a_f_h)
 
 
 #Total Mortality for each stage

for (i in 1:8) {

 Z[i]<- M[i]+Fs[i]
 }
 #Stochastic fecundity

f ~ dunif (f_min,f_max)

# Survival and transition calculations 

# Male survival for stages 1–4
for (i in 1:4) {
  Sa_m[i] <- exp(-Z[i])
}

 #Female survival for stages 1 and 5–8
Sa_f[1] <- exp(-Z[1])  # same shared stage for neonates
for (i in 2:5) {
  Sa_f[i] <- exp(-Z[i + 3])  # maps to Z[5:8]  
  }

 ##Probability of growing to the next step for males y_im[i]

  for (i in 1:4) {


    y_im[i] <-       ((Sa_m[i]^T_i[i]) - (Sa_m[i]^(T_i[i] - 1))) / 
                      (Sa_m[i]^T_i[i] - 1) 
  }

 #Transition probabilities G for males

 for (i in 1:4) {
  G_male[i] <- Sa_m[i] * y_im[i]
  p_male[i] <-  Sa_m[i] * (1 - y_im[i])  
  Dp_m[i]   <- 1 - G_male[i] - p_male[i]
}

##Probability of growing to the next step for females y_if[i]

#shared stage
y_if[1] <- ((Sa_f[1]^T_i[1]) - (Sa_f[1]^(T_i[1] - 1))) / 
                      (Sa_f[1]^T_i[1] - 1)

#Maps to T_i 5:8
  for (i in 2:5) {

    y_if[i] <-   ((Sa_f[i]^T_i[i+3]) - (Sa_f[i]^(T_i[i+3] - 1))) / 
                  (Sa_f[i]^T_i[i+3] - 1)
  }

 #Transition probabilities G for females

 for (i in 1:5) {
  G_female[i] <- Sa_f[i] * y_if[i]
  p_female[i] <-  Sa_f[i] * (1 - y_if[i])  
  Dp_f[i]   <- 1 - G_female[i] - p_female[i]
}

#Calculated fecundity only for reproductive stages:

#Males
fec_a[4] <-  f * N_t[7] / (N_t[7] + N_t[4])  

#Females
fec_a[7] <- f * N_t[4] / (N_t[7] + N_t[4]) 


##Build Matrix A ----------------------------
#row first, then column.
 
A_t[1, 4] <- fec_a[4]  
A_t[1, 7] <- fec_a[7]  *G_female[4]
A_t[2, 1] <- p * G_male[1]
A_t[2, 2] <- p_male[2]
A_t[3, 2] <- G_male[2]
A_t[3, 3] <- p_male[3]
A_t[4, 3] <- G_male[3]
A_t[4, 4] <- p_male[4]
A_t[5, 1] <- (1 - p) * G_female[1]
A_t[5, 5] <- p_female[2]
A_t[6, 5] <- G_female[2]
A_t[6, 6] <- p_female[3]
A_t[7, 6] <- G_female[3]
A_t[7, 7] <- p_female[4]
A_t[7, 8] <- G_female[5]
A_t[8, 7] <- G_female[4]
A_t[8, 8] <- p_female[5]

#POPULATION PROJECTION


  ### INITIAL POPULATION

  # N[stage,time]
  
  
  for (s in 1:8) {
    N[s,1] <- N_t[s]
  }
  
  Population[1] <- sum(N_t[1:8])
  
  #Female sub population. Only subadult or older
  Female_population[1] <- sum(N_t[6:8])
  
  #Project N+1

for (t in 1:n_years_p) {

  # Neonates

  N[1,t+1] <-
    A_t[1,4] * N[4,t] +
    A_t[1,7] * N[7,t]


  # MALES

  # Juvenile males
  N[2,t+1] <-
    A_t[2,1] * N[1,t] +
    A_t[2,2] * N[2,t]

  # Subadult males
  N[3,t+1] <-
    A_t[3,2] * N[2,t] +
    A_t[3,3] * N[3,t]

  # Adult males
  N[4,t+1] <-
    A_t[4,3] * N[3,t] +
    A_t[4,4] * N[4,t]


  # FEMALES

  # Juvenile females
  N[5,t+1] <-
    A_t[5,1] * N[1,t] +
    A_t[5,5] * N[5,t]

  # Subadult females
  N[6,t+1] <-
    A_t[6,5] * N[5,t] +
    A_t[6,6] * N[6,t]

  # Adult females
  N[7,t+1] <-
    A_t[7,6] * N[6,t] +
    A_t[7,7] * N[7,t] +
    A_t[7,8] * N[8,t]

  # Resting females
  N[8,t+1] <-
    A_t[8,7] * N[7,t] +
    A_t[8,8] * N[8,t]
    
    
# TOTAL POPULATION AT END OF YEAR

Population[t+1] <-
  sum(N[1:8,t+1])

#Adult female population

 Female_population[t+1] <- sum(N[6:8,t+1])

# REALIZED ANNUAL POPULATION GROWTH

  pop_change[t] <-    (Population[t+1] / Population[t] - 1) * 100
 
 female_pop_change[t] <- (Female_population[t+1] / Female_population[t] - 1) * 100
}

}  # end model
")
sink()


# Juvenile sensitivity ----------------------------------------------------

sink("Products/Slewini/MatrixModel_Juvenile.txt")

cat("
model {

###PRIORS-----------------------------------


#Priors required for estimating ADULT instantaneous mortality rate

  # Growth coefficient
  gs_f ~ dunif(gs_f_min , gs_f_max)
  gs_m ~ dunif(gs_m_min, gs_m_max)


  # Age at maturity
  
  # Females
  amat_f ~ dunif(amat_f_min, amat_f_max)
  amat_m ~ dunif(amat_m_min, amat_m_max)
  
  # Asymptotic length
  Linf_f ~ dunif(Linf_f_min, Linf_f_max)
  Linf_m ~ dunif(Linf_m_min, Linf_m_max)
  
  # Maximum age
  amax_f ~ dunif(amax_f_min, amax_f_max)
  amax_m ~ dunif(amax_m_min, amax_m_max)
  
  #t0_f = t0_f
  #t0_m = t0_m

### NATURAL MORTALITY ESTIMATORS ----------------


#For females

  # Frisk et al. (2001)
  MF_Frisk <- exp(0.42 * log(gs_f) - 0.83)

  # Hisano et al. (2011)
  MF_Hisano1 <- 1.65 / amat_f
  MF_Hisano2 <- 1.65 / (amat_f - t0_f)

  # Then et al. (2015)
  MF_Then1 <- (4.118 * pow(gs_f, 0.73)) * pow(Linf_f, -0.33)
  MF_Then2 <-  4.899 * pow(amax_f, -0.916)

  # Dureuil et al. (2021)
  MF_Dureuil1 <- exp(1.583 - 1.087 * log(amax_f))
  MF_Dureuil2 <- -log(0.0178) / amax_f

  # Pardo et al. (2016, 2018)
  MF_Pardo <- 1 / ((amax_f + amat_f) / 2)
  
  
#For males

  # Frisk et al. (2001)
  MM_Frisk <- exp(0.42 * log(gs_m) - 0.83)

  # Hisano et al. (2011)
  MM_Hisano1 <- 1.65 / amat_m
  MM_Hisano2 <- 1.65 / (amat_m - t0_m)

  # Then et al. (2015)
  MM_Then1 <- (4.118 * pow(gs_m, 0.73)) * pow(Linf_m, -0.33)
  MM_Then2 <- 4.899 * pow(amax_m, -0.916)

  # Dureuil et al. (2021)
  MM_Dureuil1 <- exp(1.583 - 1.087 * log(amax_m))
  MM_Dureuil2 <- -log(0.0178) / amax_m

  # Pardo et al. (2016, 2018)
  MM_Pardo <- 1 / ((amax_m + amat_m) / 2)
  
    # Stage durations. 
    
    
  T_i[1] <- 1               #1 year as neonates
  T_i[2] <- 1               #1 year male juveniles
  T_i[3] <- amat_m-2        #From juveniles to maturity, not capable of producing offspring. Boundary set by amat
  T_i[4] <- amax_m - amat_m #Mature and constantly producing offspring 

  T_i[5] <- 1               #1 year female juveniles
  T_i[6] <- amat_f-2        #From juveniles to maturity, not capable of producing offspring. Boundary set by amat
  T_i[7] <- 1               #Mature females reproduce and rest intermitently
  T_i[8] <- 1               #1 year resting after giving birth 
  
  
#Set stage specific mortality priors

 #High Neonate mortality. Literature suggests anywhere between 50 to 90% neonate mortality. This applies to both sexes
 
 M[1] ~ dunif(0.4,0.8) 
 Fs[1] ~ dunif(Fs_neo_l,Fs_neo_h)
 
 #Male Mortality
 
 # Juvenile males
  #For this model, we are testing lower juvenile mortality ny removing the multiplicative term
 
 M[2] ~ dunif(MM_Pardo, MM_Then2)
 Fs[2] ~ dunif(Fs_juv_m_l,Fs_juv_m_h)
 
   #Male subadult mortality
   
 M[3]  ~ dunif(MM_Pardo, MM_Then2)
 Fs[3]  ~ dunif(Fs_sub_m_l,Fs_sub_m_h)
 
  #Adult Male Mortality
  
 M[4]  ~ dunif(MM_Pardo, MM_Then2)
 Fs[4]  ~ dunif(Fs_a_m_l,Fs_a_m_h)
 
  
 #Female Juvenile mortality
  #For this model, we are testing lower juvenile mortality ny removing the multiplicative term
 
 M[5]  ~ dunif(MF_Pardo, MF_Then2)
 Fs[5]  ~ dunif(Fs_juv_f_l,Fs_juv_f_h)
 
  #Female subadult mortality, same as adult females
 
 M[6] ~ dunif(MF_Pardo, MF_Then2)
 Fs[6]  ~ dunif(Fs_sub_f_l,Fs_sub_f_h)
 
   #Female Adult mortality.
 
 M[7]  ~ dunif(MF_Pardo, MF_Then2)
 Fs[7]  ~ dunif(Fs_a_f_l,Fs_a_f_h)
 
  #Female Resting mortality, same as adult females
 
 M[8] ~ dunif(MF_Pardo, MF_Then2)
 Fs[8]  ~ dunif(Fs_a_f_l,Fs_a_f_h)
 
 
 #Total Mortality for each stage

for (i in 1:8) {

 Z[i]<- M[i]+Fs[i]
 }
 #Stochastic fecundity

f ~ dunif (f_min,f_max)

# Survival and transition calculations 

# Male survival for stages 1–4
for (i in 1:4) {
  Sa_m[i] <- exp(-Z[i])
}

 #Female survival for stages 1 and 5–8
Sa_f[1] <- exp(-Z[1])  # same shared stage for neonates
for (i in 2:5) {
  Sa_f[i] <- exp(-Z[i + 3])  # maps to Z[5:8]  
  }

 ##Probability of growing to the next step for males y_im[i]

  for (i in 1:4) {


    y_im[i] <-       ((Sa_m[i]^T_i[i]) - (Sa_m[i]^(T_i[i] - 1))) / 
                      (Sa_m[i]^T_i[i] - 1) 
  }

 #Transition probabilities G for males

 for (i in 1:4) {
  G_male[i] <- Sa_m[i] * y_im[i]
  p_male[i] <-  Sa_m[i] * (1 - y_im[i])  
  Dp_m[i]   <- 1 - G_male[i] - p_male[i]
}

##Probability of growing to the next step for females y_if[i]

#shared stage
y_if[1] <- ((Sa_f[1]^T_i[1]) - (Sa_f[1]^(T_i[1] - 1))) / 
                      (Sa_f[1]^T_i[1] - 1)

#Maps to T_i 5:8
  for (i in 2:5) {

    y_if[i] <-   ((Sa_f[i]^T_i[i+3]) - (Sa_f[i]^(T_i[i+3] - 1))) / 
                  (Sa_f[i]^T_i[i+3] - 1)
  }

 #Transition probabilities G for females

 for (i in 1:5) {
  G_female[i] <- Sa_f[i] * y_if[i]
  p_female[i] <-  Sa_f[i] * (1 - y_if[i])  
  Dp_f[i]   <- 1 - G_female[i] - p_female[i]
}

#Calculated fecundity only for reproductive stages:

#Males
fec_a[4] <-  f * N_t[7] / (N_t[7] + N_t[4])  

#Females
fec_a[7] <- f * N_t[4] / (N_t[7] + N_t[4]) 


##Build Matrix A ----------------------------
#row first, then column.
 
A_t[1, 4] <- fec_a[4]  
A_t[1, 7] <- fec_a[7]  *G_female[4]
A_t[2, 1] <- p * G_male[1]
A_t[2, 2] <- p_male[2]
A_t[3, 2] <- G_male[2]
A_t[3, 3] <- p_male[3]
A_t[4, 3] <- G_male[3]
A_t[4, 4] <- p_male[4]
A_t[5, 1] <- (1 - p) * G_female[1]
A_t[5, 5] <- p_female[2]
A_t[6, 5] <- G_female[2]
A_t[6, 6] <- p_female[3]
A_t[7, 6] <- G_female[3]
A_t[7, 7] <- p_female[4]
A_t[7, 8] <- G_female[5]
A_t[8, 7] <- G_female[4]
A_t[8, 8] <- p_female[5]
#POPULATION PROJECTION


  ### INITIAL POPULATION

  # N[stage,time]
  
  
  for (s in 1:8) {
    N[s,1] <- N_t[s]
  }
  
  Population[1] <- sum(N_t[1:8])
  
  #Female sub population. Only subadult or older
  Female_population[1] <- sum(N_t[6:8])
  
  #Project N+1

for (t in 1:n_years_p) {

  # Neonates

  N[1,t+1] <-
    A_t[1,4] * N[4,t] +
    A_t[1,7] * N[7,t]


  # MALES

  # Juvenile males
  N[2,t+1] <-
    A_t[2,1] * N[1,t] +
    A_t[2,2] * N[2,t]

  # Subadult males
  N[3,t+1] <-
    A_t[3,2] * N[2,t] +
    A_t[3,3] * N[3,t]

  # Adult males
  N[4,t+1] <-
    A_t[4,3] * N[3,t] +
    A_t[4,4] * N[4,t]


  # FEMALES

  # Juvenile females
  N[5,t+1] <-
    A_t[5,1] * N[1,t] +
    A_t[5,5] * N[5,t]

  # Subadult females
  N[6,t+1] <-
    A_t[6,5] * N[5,t] +
    A_t[6,6] * N[6,t]

  # Adult females
  N[7,t+1] <-
    A_t[7,6] * N[6,t] +
    A_t[7,7] * N[7,t] +
    A_t[7,8] * N[8,t]

  # Resting females
  N[8,t+1] <-
    A_t[8,7] * N[7,t] +
    A_t[8,8] * N[8,t]
    
    
# TOTAL POPULATION AT END OF YEAR

Population[t+1] <-
  sum(N[1:8,t+1])

#Adult female population

 Female_population[t+1] <- sum(N[6:8,t+1])

# REALIZED ANNUAL POPULATION GROWTH

  pop_change[t] <-    (Population[t+1] / Population[t] - 1) * 100
 
 female_pop_change[t] <- (Female_population[t+1] / Female_population[t] - 1) * 100
}

}  # end model
"
)
sink()


# Define scenarios-------------------------------------------------------


#No fishing mortality

{win.data_0 <- list(
  gs_f_min = gs_f_min,
  gs_f_max = gs_f_max,
  gs_m_min = gs_m_min,
  gs_m_max = gs_m_max,
  
  amat_f_min = amat_f_min,
  amat_f_max = amat_f_max,
  amat_m_min = amat_m_min,
  amat_m_max = amat_m_max,
  
  Linf_f_min = Linf_f_min,
  Linf_f_max = Linf_f_max,
  Linf_m_min = Linf_m_min,
  Linf_m_max = Linf_m_max,
  
  amax_f_min = amax_f_min,
  amax_f_max = amax_f_max,
  amax_m_min = amax_m_min,
  amax_m_max = amax_m_max,
  
  
  f_min = f_min,
  f_max = f_max,
  
  #Fishing Mortality
  
  #Neonates
  Fs_neo_l=0,
  Fs_neo_h=0.01,
  
  #Females
  
  #Juveniles
  Fs_juv_f_l=0,
  Fs_juv_f_h=0.01,
  
  #Subadults
  Fs_sub_f_l=0,
  Fs_sub_f_h=0.01,
  
  #Adults
  Fs_a_f_l=0,
  Fs_a_f_h=0.01,
  
  #Males
  
  #Juveniles
  Fs_juv_m_l=0,
  Fs_juv_m_h=0.01,
  
  
  #Subadults
  Fs_sub_m_l=0,
  Fs_sub_m_h=0.01,
  
  #Adults
  Fs_a_m_l=0,
  Fs_a_m_h=0.01,
  
  
  
  t0_f = t0_f,
  t0_m = t0_m,
  
  N_t = c(10000, 1000, 500, 400, 1000, 500, 200, 200),  #initial population. will collapse to stable stage
  p= 0.5,                                          #Sexual proportion
  n_years_p = n_years_p   #Years to project population
)
}

#0-5% fishing mortality
{win.data_5 <- list(
  gs_f_min = gs_f_min,
  gs_f_max = gs_f_max,
  gs_m_min = gs_m_min,
  gs_m_max = gs_m_max,
  
  amat_f_min = amat_f_min,
  amat_f_max = amat_f_max,
  amat_m_min = amat_m_min,
  amat_m_max = amat_m_max,
  
  Linf_f_min = Linf_f_min,
  Linf_f_max = Linf_f_max,
  Linf_m_min = Linf_m_min,
  Linf_m_max = Linf_m_max,
  
  amax_f_min = amax_f_min,
  amax_f_max = amax_f_max,
  amax_m_min = amax_m_min,
  amax_m_max = amax_m_max,
  
  
  f_min = f_min,
  f_max = f_max,
  
  #Fishing Mortality
  
  #Neonates
  Fs_neo_l=0,
  Fs_neo_h=0.05,
  
  #Females
  
  #Juveniles
  Fs_juv_f_l=0,
  Fs_juv_f_h=0.05,
  
  #Subadults
  Fs_sub_f_l=0,
  Fs_sub_f_h=0.05,
  
  #Adults
  Fs_a_f_l=0,
  Fs_a_f_h=0.05,
  
  #Males
  
  #Juveniles
  Fs_juv_m_l=0,
  Fs_juv_m_h=0.05,
  
  
  #Subadults
  Fs_sub_m_l=0,
  Fs_sub_m_h=0.05,
  
  #Adults
  Fs_a_m_l=0,
  Fs_a_m_h=0.05,
  
  
  
  t0_f = t0_f,
  t0_m = t0_m,
  
  N_t = c(10000, 1000, 500, 400, 1000, 500, 200, 200),  #initial population. will collapse to stable stage
  p= 0.5,                                          #Sexual proportion
  
  n_years_p = n_years_p   #Years to project population
)
}

#5-10% fishing mortality
{win.data_10 <- list(
  gs_f_min = gs_f_min,
  gs_f_max = gs_f_max,
  gs_m_min = gs_m_min,
  gs_m_max = gs_m_max,
  
  amat_f_min = amat_f_min,
  amat_f_max = amat_f_max,
  amat_m_min = amat_m_min,
  amat_m_max = amat_m_max,
  
  Linf_f_min = Linf_f_min,
  Linf_f_max = Linf_f_max,
  Linf_m_min = Linf_m_min,
  Linf_m_max = Linf_m_max,
  
  amax_f_min = amax_f_min,
  amax_f_max = amax_f_max,
  amax_m_min = amax_m_min,
  amax_m_max = amax_m_max,
  
  
  f_min = f_min,
  f_max = f_max,
  
  #Fishing Mortality
  
  #Neonates
  Fs_neo_l=0.05,
  Fs_neo_h=0.10,
  
  #Females
  
  #Juveniles
  Fs_juv_f_l=0.05,
  Fs_juv_f_h=0.10,
  
  #Subadults
  Fs_sub_f_l=0.05,
  Fs_sub_f_h=0.10,
  
  #Adults
  Fs_a_f_l=0.05,
  Fs_a_f_h=0.10,
  
  #Males
  
  #Juveniles
  Fs_juv_m_l=0.05,
  Fs_juv_m_h=0.10,
  
  
  #Subadults
  Fs_sub_m_l=0.05,
  Fs_sub_m_h=0.10,
  
  #Adults
  Fs_a_m_l=0.05,
  Fs_a_m_h=0.10,
  
  
  
  t0_f = t0_f,
  t0_m = t0_m,
  
  N_t = c(10000, 1000, 500, 400, 1000, 500, 200, 200),  #initial population. will collapse to stable stage
  p= 0.5,                                          #Sexual proportion
  n_years_p = n_years_p   #Years to project population
)
}

#10-15% fishing mortality
{win.data_15 <- list(
  gs_f_min = gs_f_min,
  gs_f_max = gs_f_max,
  gs_m_min = gs_m_min,
  gs_m_max = gs_m_max,
  
  amat_f_min = amat_f_min,
  amat_f_max = amat_f_max,
  amat_m_min = amat_m_min,
  amat_m_max = amat_m_max,
  
  Linf_f_min = Linf_f_min,
  Linf_f_max = Linf_f_max,
  Linf_m_min = Linf_m_min,
  Linf_m_max = Linf_m_max,
  
  amax_f_min = amax_f_min,
  amax_f_max = amax_f_max,
  amax_m_min = amax_m_min,
  amax_m_max = amax_m_max,
  
  
  f_min = f_min,
  f_max = f_max,
  
  #Fishing Mortality
  
  #Neonates
  Fs_neo_l=0.10,
  Fs_neo_h=0.15,
  
  #Females
  
  #Juveniles
  Fs_juv_f_l=0.10,
  Fs_juv_f_h=0.15,
  
  #Subadults
  Fs_sub_f_l=0.10,
  Fs_sub_f_h=0.15,
  
  #Adults
  Fs_a_f_l=0.10,
  Fs_a_f_h=0.15,
  
  #Males
  
  #Juveniles
  Fs_juv_m_l=0.10,
  Fs_juv_m_h=0.15,
  
  
  #Subadults
  Fs_sub_m_l=0.10,
  Fs_sub_m_h=0.15,
  
  #Adults
  Fs_a_m_l=0.10,
  Fs_a_m_h=0.15,
  
  
  
  t0_f = t0_f,
  t0_m = t0_m,
  
  N_t = c(10000, 1000, 500, 400, 1000, 500, 200, 200),  #initial population. will collapse to stable stage
  p= 0.5,                                          #Sexual proportion
  n_years_p = n_years_p   #Years to project population
)
}


#15-20% fishing mortality
{win.data_20 <- list(
  gs_f_min = gs_f_min,
  gs_f_max = gs_f_max,
  gs_m_min = gs_m_min,
  gs_m_max = gs_m_max,
  
  amat_f_min = amat_f_min,
  amat_f_max = amat_f_max,
  amat_m_min = amat_m_min,
  amat_m_max = amat_m_max,
  
  Linf_f_min = Linf_f_min,
  Linf_f_max = Linf_f_max,
  Linf_m_min = Linf_m_min,
  Linf_m_max = Linf_m_max,
  
  amax_f_min = amax_f_min,
  amax_f_max = amax_f_max,
  amax_m_min = amax_m_min,
  amax_m_max = amax_m_max,
  
  
  f_min = f_min,
  f_max = f_max,
  
  #Fishing Mortality
  
  #Neonates
  Fs_neo_l=0.15,
  Fs_neo_h=0.20,
  
  #Females
  
  #Juveniles
  Fs_juv_f_l=0.15,
  Fs_juv_f_h=0.20,
  
  #Subadults
  Fs_sub_f_l=0.15,
  Fs_sub_f_h=0.20,
  
  #Adults
  Fs_a_f_l=0.15,
  Fs_a_f_h=0.20,
  
  #Males
  
  #Juveniles
  Fs_juv_m_l=0.15,
  Fs_juv_m_h=0.20,
  
  
  #Subadults
  Fs_sub_m_l=0.15,
  Fs_sub_m_h=0.20,
  
  #Adults
  Fs_a_m_l=0.15,
  Fs_a_m_h=0.20,
  
  
  
  t0_f = t0_f,
  t0_m = t0_m,
  
  N_t = c(10000, 1000, 500, 400, 1000, 500, 200, 200),  #initial population. will collapse to stable stage
  p= 0.5,                                          #Sexual proportion
  n_years_p = n_years_p   #Years to project population
)
}

#20-25% fishing mortality
{win.data_25 <- list(
  gs_f_min = gs_f_min,
  gs_f_max = gs_f_max,
  gs_m_min = gs_m_min,
  gs_m_max = gs_m_max,
  
  amat_f_min = amat_f_min,
  amat_f_max = amat_f_max,
  amat_m_min = amat_m_min,
  amat_m_max = amat_m_max,
  
  Linf_f_min = Linf_f_min,
  Linf_f_max = Linf_f_max,
  Linf_m_min = Linf_m_min,
  Linf_m_max = Linf_m_max,
  
  amax_f_min = amax_f_min,
  amax_f_max = amax_f_max,
  amax_m_min = amax_m_min,
  amax_m_max = amax_m_max,
  
  
  f_min = f_min,
  f_max = f_max,
  
  #Fishing Mortality
  
  #Neonates
  Fs_neo_l=0.20,
  Fs_neo_h=0.25,
  
  #Females
  
  #Juveniles
  Fs_juv_f_l=0.20,
  Fs_juv_f_h=0.25,
  
  #Subadults
  Fs_sub_f_l=0.20,
  Fs_sub_f_h=0.25,
  
  #Adults
  Fs_a_f_l=0.20,
  Fs_a_f_h=0.25,
  
  #Males
  
  #Juveniles
  Fs_juv_m_l=0.20,
  Fs_juv_m_h=0.25,
  
  
  #Subadults
  Fs_sub_m_l=0.20,
  Fs_sub_m_h=0.25,
  
  #Adults
  Fs_a_m_l=0.20,
  Fs_a_m_h=0.25,
  
  
  
  t0_f = t0_f,
  t0_m = t0_m,
  
  N_t = c(10000, 1000, 500, 400, 1000, 500, 200, 200),  #initial population. will collapse to stable stage
  p= 0.5,                                          #Sexual proportion
  n_years_p = n_years_p   #Years to project population
)
}

#25-30% fishing mortality
{win.data_30 <- list(
  gs_f_min = gs_f_min,
  gs_f_max = gs_f_max,
  gs_m_min = gs_m_min,
  gs_m_max = gs_m_max,
  
  amat_f_min = amat_f_min,
  amat_f_max = amat_f_max,
  amat_m_min = amat_m_min,
  amat_m_max = amat_m_max,
  
  Linf_f_min = Linf_f_min,
  Linf_f_max = Linf_f_max,
  Linf_m_min = Linf_m_min,
  Linf_m_max = Linf_m_max,
  
  amax_f_min = amax_f_min,
  amax_f_max = amax_f_max,
  amax_m_min = amax_m_min,
  amax_m_max = amax_m_max,
  
  
  f_min = f_min,
  f_max = f_max,
  
  #Fishing Mortality
  
  #Neonates
  Fs_neo_l=0.25,
  Fs_neo_h=0.30,
  
  #Females
  
  #Juveniles
  Fs_juv_f_l=0.25,
  Fs_juv_f_h=0.30,
  
  #Subadults
  Fs_sub_f_l=0.25,
  Fs_sub_f_h=0.30,
  
  #Adults
  Fs_a_f_l=0.25,
  Fs_a_f_h=0.30,
  
  #Males
  
  #Juveniles
  Fs_juv_m_l=0.25,
  Fs_juv_m_h=0.30,
  
  
  #Subadults
  Fs_sub_m_l=0.25,
  Fs_sub_m_h=0.30,
  
  #Adults
  Fs_a_m_l=0.25,
  Fs_a_m_h=0.30,
  
  
  
  t0_f = t0_f,
  t0_m = t0_m,
  
  N_t = c(10000, 1000, 500, 400, 1000, 500, 200, 200),  #initial population. will collapse to stable stage
  p= 0.5,                                          #Sexual proportion
  n_years_p = n_years_p   #Years to project population
)
}


#Create scenario list
scenario_data_list <- list(win.data_0,win.data_5,win.data_10,win.data_15,win.data_20,win.data_25,win.data_30)

names(scenario_data_list) <- c("0_fishing","5_fishing", "10_fishing","15_fishing","20_fishing","25_fishing","30_fishing")


# Store all results here
scenario_results <- vector("list", length(scenario_data_list))
names(scenario_results) <- paste0("Scenario_", names(scenario_data_list))

#Define output to save un model object
params <- c( "MM_Then2", "MF_Then2",
            "MM_Pardo", "MF_Pardo",
            "T_i",
            "M", "Sa_m", "y_im", "G_male", "p_male", 
            "Sa_f", "y_if", "G_female", "p_female", 
            "A_t", "Fs", "Z", "f","fec_a",
            "Population", "pop_change", "female_pop_change"
            )



# Function for multiple scenarios -----------------------------------------


run_scenario <- function(
    scenario_data,
    scenario_id,
    out_dir,
    model_file,
    params,
    n_iter_jags = 10000,
    n_burnin_jags = 1000,
    n_chains = 2,
    n_years_b = 35,
    burn_in = 5
) {
  
  message("Running scenario ", scenario_id, "...")
  
  # Create scenario-specific output folder
  scenario_dir <- file.path(
    out_dir,
    paste0("Scenario_", scenario_id)
  )
  
  dir.create(
    scenario_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  
  #RUN JAGS -----------------------------------------------------------
  
  out_matrix <- R2jags::jags(
    data = scenario_data,
    inits = NULL,
    parameters.to.save = params,
    model.file = model_file,
    n.chains = n_chains,
    n.iter = n_iter_jags,
    n.burnin = n_burnin_jags,
    n.thin = 1,
    DIC = FALSE
  )
  
  
  ##JAGS SUMMARY -------------------------------------------------------
  
  jags_summary <- out_matrix$BUGSoutput$summary
  
  summary_df <- data.frame(
    Parameter = rownames(jags_summary),
    jags_summary[
      ,
      c("mean", "sd", "2.5%", "97.5%"),
      drop = FALSE
    ],
    row.names = NULL,
    check.names = FALSE
  )
  
  write.csv(
    summary_df,
    file.path(scenario_dir, "summary_df.csv"),
    row.names = FALSE
  )
  
  #Store population estimates
  ##Add 5 year Burn-in
  Population_all <- out_matrix$BUGSoutput$sims.list$Population[, 6:n_years_p+1]

  #Mortalities
  M_all  <- out_matrix$BUGSoutput$sims.list$M
  Fs_all <- out_matrix$BUGSoutput$sims.list$Fs
  Z_all  <- out_matrix$BUGSoutput$sims.list$Z
  
  #Stage duration
  Ti_all <-out_matrix$BUGSoutput$sims.list$T_i
  
  #Fecundity
  f_all <- out_matrix$BUGSoutput$sims.list$f
  mean_f <- as.numeric(f_all)
  
  #Mortalities
  mean_M  <- rowMeans(M_all)
  mean_Fs <- rowMeans(Fs_all)
  mean_Z <- rowMeans(Z_all)
  
  #Stage durations
  mean_Ti  <- rowMeans(Ti_all)
  

  #Matrix Entries  
  A_raw <- out_matrix$BUGSoutput$sims.matrix  
  n_iter <- nrow(A_raw)
  

  ##RECONSTRUCT SIX-STAGE MATRICES

  A_matrices <- vector("list", n_iter)

  for (i in seq_len(n_iter)) {

    A <- matrix(0, nrow = 8, ncol = 8)

    A[1, 4] <- A_raw[i, "A_t[1,4]"]
    A[1, 7] <- A_raw[i, "A_t[1,7]"]

    A[2, 1] <- A_raw[i, "A_t[2,1]"]
    A[2, 2] <- A_raw[i, "A_t[2,2]"]

    A[3, 2] <- A_raw[i, "A_t[3,2]"]
    A[3, 3] <- A_raw[i, "A_t[3,3]"]

    A[4, 3] <- A_raw[i, "A_t[4,3]"]
    A[4, 4] <- A_raw[i, "A_t[4,4]"]

    A[5, 1] <- A_raw[i, "A_t[5,1]"]
    A[5, 5] <- A_raw[i, "A_t[5,5]"]

    A[6, 5] <- A_raw[i, "A_t[6,5]"]
    A[6, 6] <- A_raw[i, "A_t[6,6]"]

    A[7, 6] <- A_raw[i, "A_t[7,6]"]
    A[7, 7] <- A_raw[i, "A_t[7,7]"]
    A[7, 8] <- A_raw[i, "A_t[7,8]"]

    A[8, 7] <- A_raw[i, "A_t[8,7]"]
    A[8, 8] <- A_raw[i, "A_t[8,8]"]

    A_matrices[[i]] <- A
  }
  

  
  ## MEAN PROJECTION MATRIX ---------------------------------------------
  
  A_t_mean <- Reduce("+", A_matrices) / n_iter
  
  write.csv(
    A_t_mean,
    file.path(scenario_dir, "A_t_mean.csv")
  )
  
  A_t_mean_E<-A_t_mean
  ##LAMBDA AND ELASTICITY MATRICES 
  
  # Calculate dominant eigenvalue for each posterior matrix
  lambdas <- vapply(A_matrices, function(A) {
    
    eig <- eigen(A)
    idx <- which.max(Re(eig$values))
    
    Re(eig$values[idx])
    
  }, numeric(1))
  
  
  ## Parameter summary DF
  parameter_df <- data.frame(
    Iteration = 1:nrow(M_all),
    
    # Population estimates
    Population_mean = rowMeans(Population_all),
    Minimum_population = apply(Population_all, 1, min),
    
    # Overall mortality
    Natural = rowMeans(M_all),
    Fishing = rowMeans(Fs_all),
    Total = rowMeans(Z_all),
    
    # Natural mortality
    Natural_Neonates = M_all[, 1],
    
    Natural_Juvenile_Males = M_all[, 2],
    Natural_Subadult_Males = M_all[, 3],
    Natural_Adult_Males = M_all[, 4],
    
    Natural_Juvenile_Females = M_all[, 5],
    Natural_Subadult_Females = M_all[, 6],
    Natural_Adult_Females = M_all[, 7],
    Natural_Resting_Females = M_all[, 8],
    
    # Fishing mortality
    Fishing_Neonates = Fs_all[, 1],
    
    Fishing_Juvenile_Males = Fs_all[, 2],
    Fishing_Subadult_Males = Fs_all[, 3],
    Fishing_Adult_Males = Fs_all[, 4],
    
    Fishing_Juvenile_Females = Fs_all[, 5],
    Fishing_Subadult_Females = Fs_all[, 6],
    Fishing_Adult_Females = Fs_all[, 7],
    Fishing_Resting_Females = Fs_all[, 8],
    
    # Total mortality
    Total_Neonates = Z_all[, 1],
    
    Total_Juvenile_Males = Z_all[, 2],
    Total_Subadult_Males = Z_all[, 3],
    Total_Adult_Males = Z_all[, 4],
    
    Total_Juvenile_Females = Z_all[, 5],
    Total_Subadult_Females = Z_all[, 6],
    Total_Adult_Females = Z_all[, 7],
    Total_Resting_Females = Z_all[, 8],
    
    # Stage durations
    Ti_Neonates = Ti_all[, 1],
    
    Ti_Juvenile_Males = Ti_all[, 2],
    Ti_Subadult_Males = Ti_all[, 3],
    Ti_Adult_Males = Ti_all[, 4],
    
    Ti_Juvenile_Females = Ti_all[, 5],
    Ti_Subadult_Females = Ti_all[, 6],
    Ti_Adult_Females = Ti_all[, 7],
    Ti_Resting_Females = Ti_all[, 8],
    
    # Reproductive and population parameters
    Fecundity = f_all,
    lambda= lambdas
  )
  
  #Summarise
  parameter_summary <- parameter_df |>
    select(-Iteration) |>
    pivot_longer(
      cols = everything(),
      names_to = "Variable",
      values_to = "Estimate"
    ) |>
    group_by(Variable) |>
    summarise(
      mean = mean(Estimate, na.rm = TRUE),
      Q.025=quantile(Estimate, probs = 0.025),
      Q.975=quantile(Estimate, probs = 0.975),
      minimum = min(Estimate, na.rm = TRUE),
      maximum = max(Estimate, na.rm = TRUE),
      SD = sd(Estimate, na.rm = TRUE),
      .groups = "drop"
    )
  
  write.csv(
    parameter_summary,
    file.path(scenario_dir, "parameter_summary.csv"),
    row.names = FALSE
  )
  
##Population projection ---------------------------------------------------

  #Store population estimates
  ##Add 5 year Burn-in

  Population_all <- out_matrix$BUGSoutput$sims.list$Population[, 6:(n_years_p+1)]
  Pop_change <- out_matrix$BUGSoutput$sims.list$pop_change[, 6:n_years_p]
  Pop_change_fem <- out_matrix$BUGSoutput$sims.list$female_pop_change[, 6:n_years_p]
  
  # Population dataframe
  popb_proj_df <- as.data.frame(Population_all)
  
  colnames(popb_proj_df) <- 0:(ncol(popb_proj_df) - 1)
  
  popb_proj_df$Iteration <- 1:nrow(popb_proj_df)
  
  popb_proj_df <- popb_proj_df |>
    pivot_longer(
      cols = -Iteration,
      names_to = "Year",
      values_to = "Population"
    ) |>
    mutate(Year = as.numeric(Year))
  
  
  # Population change dataframe
  pop_change_df <- as.data.frame(Pop_change)
  
  colnames(pop_change_df) <- 0:(ncol(pop_change_df) - 1)
  
  pop_change_df$Iteration <- 1:nrow(pop_change_df)
  
  pop_change_df <- pop_change_df |>
    pivot_longer(
      cols = -Iteration,
      names_to = "Year",
      values_to = "Pop_change"
    ) |>
    mutate(Year = as.numeric(Year))
  
  
  # Female population change dataframe
  pop_change_fem_df <- as.data.frame(Pop_change_fem)
  
  colnames(pop_change_fem_df) <- 0:(ncol(pop_change_fem_df) - 1)
  
  pop_change_fem_df$Iteration <- 1:nrow(pop_change_fem_df)
  
  pop_change_fem_df <- pop_change_fem_df |>
    pivot_longer(
      cols = -Iteration,
      names_to = "Year",
      values_to = "Pop_change_female"
    ) |>
    mutate(Year = as.numeric(Year))
  
  
  # Join everything
  popb_proj_df <- popb_proj_df |>
    left_join(pop_change_df, by = c("Iteration", "Year")) |>
    left_join(pop_change_fem_df, by = c("Iteration", "Year")) |>
    left_join(parameter_df, by = "Iteration") |>
    mutate(
      lambda = lambdas[Iteration],
      Scenario = scenario_id)
  
  
   write.csv(
    popb_proj_df,
    file.path(scenario_dir, "popb_proj_df.csv"),
    row.names = FALSE
  )
  
  
  
  ##Plot_scenario -----------------------------------------------------------

  
  pop_scenario <- ggplot(
    popb_proj_df,
    aes(
      x = Year,
      y = Population,
      group = Iteration
   
    )
  ) +
    geom_line(color = "grey", alpha = 0.15) +
    stat_summary(
      fun = mean,
      geom = "line",
      aes(group = 1),
      color = "blue",
      linetype = "dashed",
      linewidth = 1
    ) +
    theme_classic() +
    labs(
      title = "Population Through Years",
      x = "Years",
      y = "Population"
        )
  
  ggsave(file.path(scenario_dir,"Full_posterior_population.jpg"), plot = pop_scenario,
         width = 12, height = 10, dpi = 300)
  
  ##SCENARIO VIOLIN DATA ----------------------------------------------
  
  Scenario_violin_df <- data.frame(
    Iteration = seq_len(n_iter),
    Scenario = scenario_id,
    Growth_Rate = lambdas
  )
  
  write.csv(
    Scenario_violin_df,
    file.path(scenario_dir, "Scenario_violin_df.csv"),
    row.names = FALSE
  )
  
  
  ## RETURN ALL RESULTS
  
  results <- list(
    scenario_id = scenario_id,
    jags_model = out_matrix,
    summary_df = summary_df,
    A_matrices = A_matrices,
    A_t_mean = A_t_mean,
    A_t_mean_E = A_t_mean_E,
    lambdas = lambdas,
    popb_proj_df = popb_proj_df,
    parameter_summary = parameter_summary,
    Scenario_violin_df = Scenario_violin_df
  )
  
  
  # Save the complete scenario results, including the JAGS object
  saveRDS(
    results,
    file.path(scenario_dir, paste0("Scenario_", scenario_id, "_results.rds"))
  )
  
  message("Finished scenario ", scenario_id)
  
  return(results)
}


# Run every scenario--------------------------


#Base Model
for (s in names(scenario_data_list)) {
  
  scenario_id <- as.integer(sub("_fishing", "", s))
  
  scenario_results[[paste0("Scenario_", s)]] <- run_scenario(
    scenario_data = scenario_data_list[[s]],
    scenario_id = scenario_id,
    out_dir =  paste0(out_dir,"/BaseModel"),
    model_file = "Products/Slewini/MatrixModel_Base.txt",
    params = params,
    n_iter_jags = 10000,
    n_burnin_jags = 1000,
    n_chains = 2,
    n_years_b = 35,
    burn_in = 5
  )
}

#LowNM Model
for (s in names(scenario_data_list)) {
  
  scenario_id <- as.integer(sub("_fishing", "", s))
  
  scenario_results[[paste0("Scenario_", s)]] <- run_scenario(
    scenario_data = scenario_data_list[[s]],
    scenario_id = scenario_id,
    out_dir =  paste0(out_dir,"/LowNM"),
    model_file = "Products/Slewini/MatrixModel_LowNM.txt",
    params = params,
    n_iter_jags = 10000,
    n_burnin_jags = 1000,
    n_chains = 2,
    n_years_b = 35,
    burn_in = 5
  )
}

#HighNM Model
for (s in names(scenario_data_list)) {
  
  scenario_id <- as.integer(sub("_fishing", "", s))
  
  scenario_results[[paste0("Scenario_", s)]] <- run_scenario(
    scenario_data = scenario_data_list[[s]],
    scenario_id = scenario_id,
    out_dir =  paste0(out_dir,"/HighNM"),
    model_file = "Products/Slewini/MatrixModel_HighNM.txt",
    params = params,
    n_iter_jags = 10000,
    n_burnin_jags = 1000,
    n_chains = 2,
    n_years_b = 35,
    burn_in = 5
  )
}


#Juvenile sensitivity
for (s in names(scenario_data_list)) {
  
  scenario_id <- as.integer(sub("_fishing", "", s))
  
  scenario_results[[paste0("Scenario_", s)]] <- run_scenario(
    scenario_data = scenario_data_list[[s]],
    scenario_id = scenario_id,
    out_dir =  paste0(out_dir,"/Juvenile"),
    model_file = "Products/Slewini/MatrixModel_Juvenile.txt",
    params = params,
    n_iter_jags = 10000,
    n_burnin_jags = 1000,
    n_chains = 2,
    n_years_b = 35,
    burn_in = 5
  )
}

# Extract results and parameter summary -----------------------------------
# Find saved RDS files for both models


BaseM_files <- list.files(
  path = file.path(out_dir, "BaseModel"),
  pattern = "^Scenario_.*_results\\.rds$",
  recursive = TRUE,
  full.names = TRUE
)

lowNM_files <- list.files(
  path = file.path(out_dir, "LowNM"),
  pattern = "^Scenario_.*_results\\.rds$",
  recursive = TRUE,
  full.names = TRUE
)

highNM_files <- list.files(
  path = file.path(out_dir, "HighNM"),
  pattern = "^Scenario_.*_results\\.rds$",
  recursive = TRUE,
  full.names = TRUE
)

JuvenileM_files <- list.files(
  path = file.path(out_dir, "Juvenile"),
  pattern = "^Scenario_.*_results\\.rds$",
  recursive = TRUE,
  full.names = TRUE
)
# Load results

BaseM_results<-lapply(BaseM_files, readRDS)
lowNM_results <- lapply(lowNM_files, readRDS)
highNM_results <- lapply(highNM_files, readRDS)
JuvenileM_results<-lapply(JuvenileM_files, readRDS)


#Parameter summary table
parameter_summary<-BaseM_results[[1]][["parameter_summary"]]
parameter_summary_all<-BaseM_results[[1]][["parameter_summary"]]

print(parameter_summary)

write.csv(parameter_summary,file.path(out_dir,"ParameterEstimates_BM_0.csv"))

#Save matrices
# Create output directory

matrices_dir <- file.path(out_dir, "Matrices")
dir.create(matrices_dir, showWarnings = FALSE, recursive = TRUE)

# Combine results by JAGS model
all_results <- list(
  BaseNM = BaseM_results,
  LowNM = lowNM_results,
  HighNM = highNM_results,
  JuvenileM = JuvenileM_results
)

# Extract and export matrices
for (jags_model in names(all_results)) {
  
  results <- all_results[[jags_model]]
  
  for (i in seq_along(results)) {
    
    # Extract scenario ID and matrix
    scenario_id <- results[[i]][["scenario_id"]]
    A_t_mean_E <- results[[i]][["A_t_mean_E"]]
    
    # Skip missing matrices
    if (is.null(A_t_mean_E)) {
      warning(
        "A_t_mean_E missing for ", jags_model,
        " - ", scenario_id
      )
      next
    }
    
    # Create unique filename
    file_name <- paste0(
      "A_t_mean_E_",
      jags_model, "_",
      scenario_id,
      ".csv"
    )
    
    # Export matrix
    write.csv(
      A_t_mean_E,
      file = file.path(matrices_dir, file_name),
      row.names = TRUE
    )
  }
}

##Facetted violin ---------------------------------------------------------



# Low NM model
LowNM_violin <- bind_rows(
  lapply(lowNM_results, `[[`, "Scenario_violin_df")
) |>
  mutate(JAGS_Model = "Low NM")

# High NM model
HighNM_violin <- bind_rows(
  lapply(highNM_results, `[[`, "Scenario_violin_df")
) |>
  mutate(JAGS_Model = "High NM")


# Base model
BaseM_violin <- bind_rows(
  lapply(BaseM_results, `[[`, "Scenario_violin_df")
) |>
  mutate(JAGS_Model = "Base NM")

JuvenileM_violin <- bind_rows(
  lapply(JuvenileM_results, `[[`, "Scenario_violin_df")
) |>
  mutate(JAGS_Model = "Juvenile NM")



# Combine mortality models
Scenario_violin_df_all <- bind_rows(
  LowNM_violin,
  BaseM_violin,
  HighNM_violin,
  JuvenileM_violin
)


#Violin plot DF
Violin_df <- Scenario_violin_df_all |>
  mutate(
    Model = case_when(
      Scenario == 0  ~ "No fishing",
      Scenario == 5  ~ "5% fishing",
      Scenario == 10 ~ "10% fishing",
      Scenario == 15 ~ "15% fishing",
      Scenario == 20 ~ "20% fishing",
      Scenario == 25 ~ "25% fishing",
      Scenario == 30 ~ "30% fishing",
      TRUE ~ NA_character_
    ),
    Model = factor(
      Model,
      levels = c(
        "30% fishing",
        "25% fishing",
        "20% fishing",
        "15% fishing",
        "10% fishing",
        "5% fishing",
        "No fishing" )
     )
    ,JAGS_Model = factor(
      JAGS_Model,  levels = c("Low NM","Juvenile NM", "Base NM", "High NM")
    )
  ) |>
  filter(!is.na(Model))

#Create facetted violin plot

v_plot_Scenarios <- ggplot(
  Violin_df,
  aes(x = Model, y = Growth_Rate)
) +
  geom_violin(
    aes(fill = Model)
  ) +
  scale_fill_viridis_d(
    option = "mako",
    begin = 0.3,
    alpha = 0.5
  ) +
  geom_boxplot(
    width = 0.15,
    color = viridis(12, option = "mako")[1],
    fill = viridis(12, option = "mako")[8],
    linewidth = 1.1
  ) +
  geom_point(
    stat = "summary",
    fun = "mean",
    color = viridis(12, option = "mako")[1],
    fill = viridis(12, option = "mako")[6],
    shape = 21,
    size = 5
  ) +
  geom_hline(
    yintercept = 1,
    linetype = "dashed",
    color = "red",
    linewidth = 1
  ) +
  facet_wrap(~ JAGS_Model, ncol = 1, scales="fixed") +
  theme_classic(base_size = 18) +
  theme(
    legend.position = "bottom",
    axis.text.x = element_text(size = 10),
    strip.background = element_rect(
      fill = "grey90",
      color = NA
    ),
    strip.text = element_text(
      face = "bold",
      size = 16
    )
  ) +
  labs(
    y = "Lambda",
    x = "Fishing scenario",
    fill = "Fishing scenario"
  )

# Display plot
plot(v_plot_Scenarios)

# Save plot
ggsave(
  file.path(out_dir, "ViolinPlot_Model_Scenarios.jpg"),
  plot = v_plot_Scenarios,
  width = 16,
  height = 12,
  dpi = 300
)

#DF with summary of groth rate by scenario
summary_Violin_df <- Violin_df |>
  group_by(JAGS_Model, Model) |>
  summarise(
    mean_lambda = mean(Growth_Rate, na.rm = TRUE),
    sd_lambda = sd(Growth_Rate, na.rm = TRUE),
    Q.025=quantile(Growth_Rate,, probs = 0.025),
    Q.975=quantile(Growth_Rate,, probs = 0.975),
    percent = sum(Growth_Rate >= 1, na.rm = TRUE) /
      sum(!is.na(Growth_Rate)),
    
    .groups = "drop"
  )

# Save summary
write.csv(
  summary_Violin_df,
  file.path(out_dir, "growth_by_model.csv"),
  row.names = FALSE
)



#Comparison with observed populations ------------------------------------


#Load and format data

Cocos_lewini <-read.csv(paste0(out_dir,"/Cocos_lewini_by_Site.csv"))
Cocos_lewini<-Cocos_lewini|>mutate(Date=lubridate::date(Date),
                                     Week=lubridate::week(Date))|>
  filter(Site != "Cocos_grouped")
  

Annual_site_table <- Cocos_lewini |>
  group_by(Year, Site) |>
  summarise(
    Mean_Abundance = mean(y, na.rm = TRUE),
    .groups = "drop"
  ) |>
  group_by(Site) |>
  arrange(Year, .by_group = TRUE) |>
  mutate(
    annual_change = (Mean_Abundance / lag(Mean_Abundance) - 1) * 100
  ) |>
  ungroup()

#Plot of by-site abundance
SiteAb_plot<-Annual_site_table |>
  ggplot(aes(x = Year, y = Mean_Abundance, color = Site)) +
  geom_point(size = 2.5, alpha = 0.85) +
  labs(
    x = "Year",
    y = "Annual change in abundance (%)",
    color = "Site"
  ) +
  scale_colour_viridis_d(option="turbo")+
  theme_classic() +
  theme(
    legend.position = "bottom",
    axis.text = element_text(color = "black"),
    axis.title = element_text(face = "bold")
  ) 

print(SiteAb_plot)

ggsave(file.path(out_dir,"YearlySite_populations.jpg"), plot = SiteAb_plot,
       width = 12, height = 10, dpi = 300)


#Simple abundance linear model 
Cocos_lm<-lm(y~Year+Week+Site,data=Cocos_lewini)
summary(Cocos_lm)

#Standarize predictions for time period
Cocos_Predict_data<-Cocos_lewini|>select(Year,Week,Site)

Prediction<-predict( Cocos_lm,
         newdata = Cocos_Predict_data,
         type = "response")

Cocos_Predict_data$predict<-Prediction
Cocos_Predict_data$y<-Cocos_lewini$y

#Plot predicted v observed
plot(Cocos_lewini$Date, Cocos_Predict_data$y-Cocos_Predict_data$predict)


#group by year
Cocos_Predict_Anual<-Cocos_Predict_data|>
  group_by(Year)|>
  summarise(Prediction=mean(predict))


#determine yearly population change proportion 
annual_pred <- Cocos_Predict_Anual |>
  mutate(
    annual_change = (Prediction / lag(Prediction) - 1) * 100
  )

annual_obs <- Cocos_lewini |>
  group_by(Year)|>
  summarise(y=mean(y, na.rm = TRUE))|>
  mutate(
    annual_change = (y / lag(y) - 1) * 100
  )

##All model and scenario pairing comparison --------------------------------


# Simulation Year 1 = 1994; Simulation Year 26 = 2019
obs_change_df <- annual_pred |>
  filter(Year > 1993) |>
  transmute(
    Year = Year - 1993,
    Obs_change = annual_change
  ) |>
  filter(!is.na(Obs_change))

#extract verctor of observed yearly change
Obs_change <- annual_pred$annual_change[
  annual_pred$Year > 1993
]

model_results <- list(
  "Base NM" = BaseM_results,
  "Low NM" = lowNM_results,
  "High NM" = highNM_results,
  "Juvenile" = JuvenileM_results
)

# Combine all population projections
All_models_popDF <- bind_rows(
  lapply(model_results, function(model) {
    bind_rows(lapply(model, `[[`, "popb_proj_df"))
  }),
  .id = "JAGS_Model") |>
   filter(Year > 0 & Year < 27)


# Compare each simulation against the predicted observed changes
comparisons <- All_models_popDF |>
  left_join(obs_change_df, by = "Year") |>
  arrange(JAGS_Model, Scenario, Iteration, Year) |>
  group_by(JAGS_Model, Scenario, Iteration) |>
  summarise(
    n_years = sum(complete.cases(Pop_change_female, Obs_change)),
    .groups = "drop"
  )


# Overlapping moving-block bootstrap for one simulation iteration
bootstrap_iteration <- function(data, R = 60, block_length = 3) {
  
  data <- data |>
    arrange(Year) |>
    filter(complete.cases(Pop_change_female, Obs_change, Year))
  
  differences <- data$Pop_change_female - data$Obs_change
  
  n <- length(differences)
  
  # Check that enough consecutive years are available
  if (n <= block_length || any(diff(data$Year) != 1)) {
    return(tibble(
      Mean_diff = if (n > 0) mean(differences) else NA_real_,
      CI_low = NA_real_,
      CI_high = NA_real_,
      n_years = n,
      keep = NA
    ))
  }
  
  # Construct all overlapping blocks
  blocks <- lapply(
    seq_len(n - block_length + 1),
    function(i) {
      differences[i:(i + block_length - 1)]
    }
  )
  
  # Generate bootstrap replicates
  bootstrap_means <- replicate(R, {
    
    # Number of blocks needed
    n_blocks <- ceiling(n / block_length)
    
    # Sample blocks with replacement
    sampled_blocks <- sample(
      seq_along(blocks),
      size = n_blocks,
      replace = TRUE
    )
    
    # Concatenate sampled blocks and truncate to original length
    bootstrap_series <- unlist(blocks[sampled_blocks])
    bootstrap_series <- bootstrap_series[seq_len(n)]
    
    mean(bootstrap_series)
  })
  
  # Percentile confidence interval
  boot_CI <- quantile(
    bootstrap_means,
    probs = c(0.025, 0.975),
    na.rm = TRUE
  )
  
  tibble(
    Mean_diff = mean(differences),
    CI_low = unname(boot_CI[1]),
    CI_high = unname(boot_CI[2]),
    n_years = n,
    keep = boot_CI[1] <= 0 & boot_CI[2] >= 0
  )
}


# Run bootstrap independently for each simulation
bootstrap_results <- All_models_popDF |>
  left_join(obs_change_df, by = "Year") |>
  arrange(JAGS_Model, Scenario, Iteration, Year) |>
  group_by(JAGS_Model, Scenario, Iteration) |>
  group_modify(
    ~ bootstrap_iteration(
      .x,
      R = 60,
      block_length = 3
    )
  ) |>
  ungroup()


# Keep iterations whose bootstrap CI includes zero
iterations_keep <- bootstrap_results |>
  filter(keep == TRUE) |>
  select(JAGS_Model, Scenario, Iteration)


# Join with their respective parameter data
All_models_popDF_keep <- All_models_popDF |>
  semi_join(
    iterations_keep,
    by = c("JAGS_Model", "Scenario", "Iteration")
  )


All_Summary_keep <- All_models_popDF_keep |>
  pivot_longer(
    cols = -c(JAGS_Model, Scenario, Iteration, Year),
    names_to = "Variable",
    values_to = "Estimate"
  ) |>
  group_by(JAGS_Model, Scenario, Variable) |>
  summarise(
    mean    = mean(Estimate, na.rm = TRUE),
    Q.025   = quantile(Estimate, 0.025, na.rm = TRUE),
    Q.975   = quantile(Estimate, 0.975, na.rm = TRUE),
    minimum = min(Estimate, na.rm = TRUE),
    maximum = max(Estimate, na.rm = TRUE),
    SD      = sd(Estimate, na.rm = TRUE),
    N_iterations = n_distinct(Iteration),
    .groups = "drop"
  )

#Write kept itteration parameter data
write.csv(
  All_Summary_keep,
  file.path(out_dir, "Summary_all_models_similar_populations_bootstrap.csv"),
  row.names = FALSE
)

percent_keep <- All_Summary_keep |>
  summarise(
    Percent_keep = mean(N_iterations) / 18000,
    .by = c(JAGS_Model, Scenario)
  )

write.csv(
  percent_keep,
  file.path(out_dir, "Percent_Keep_bootstrap.csv"),
  row.names = FALSE
)
#Supplementary summary asked by reviewers
bootstrap_summary <- bootstrap_results |>
  group_by(JAGS_Model, Scenario) |>
  summarise(
    Mean_difference = mean(Mean_diff, na.rm = TRUE),
    SD = sd(Mean_diff, na.rm = TRUE),
    Median_difference = median(Mean_diff, na.rm = TRUE),
    Median_CI_width = median(CI_high - CI_low, na.rm = TRUE),
    .groups = "drop"
  )|>
  left_join(percent_keep, by=c("JAGS_Model", "Scenario"))


write.csv(
  bootstrap_summary,
  file.path(out_dir, "Summary_bootstrap_Supp.csv"),
  row.names = FALSE
)


#Plots of kept itterations
Keep_plot_all <- ggplot(
  All_models_popDF_keep,
  aes(
    x = Year,
    y = Population,
    group = interaction(Scenario, Iteration)
  )
) +
  geom_line(
    color = "grey",
    alpha = 0.10
  ) +
  stat_summary(
    aes(group = 1),
    fun = mean,
    geom = "line",
    color = "blue",
    linetype = "dashed",
    linewidth = 1
  ) +
  facet_grid(JAGS_Model ~ Scenario, scales = "free_y") +
  theme_classic() +
  labs(
    title = "Population trajectories matching observed trends",
    x = "Years",
    y = "Population"
  )

ggsave(
  file.path(out_dir, "All_models_similar_populations_bootstrap.jpg"),
  plot = Keep_plot_all,
  width = 14,
  height = 12,
  dpi = 300
)


#Violin plot of kept simmulations. Basemodel 

Kept_violin_DF<-All_models_popDF_keep|>
  filter(JAGS_Model=="Base NM")|>
  mutate(
  Scenario=as.factor(Scenario))

Kept_violin<-Kept_violin_DF|>
  
  ggplot(aes(x = Scenario, y = lambda)) +
  geom_violin(aes(fill = Scenario)) +
  scale_fill_viridis_d(
    option = "mako",
    begin = 0.3,
    alpha = 0.5
  ) +
  geom_boxplot(
    width = 0.15,
    color = viridis(12, option = "mako")[1],
    fill = viridis(12, option = "mako")[8],
    linewidth = 1.1
  ) +
  geom_point(
    stat = "summary",
    fun = "mean",
    color = viridis(12, option = "mako")[1],
    fill = viridis(12, option = "mako")[6],
    shape = 21,
    size = 5
  ) +
  geom_hline(
    yintercept = 1,
    linetype = "dashed",
    color = "red",
    linewidth = 1
  ) +
  theme_classic(base_size = 18) +
  theme(
    legend.position = "bottom",
    axis.text.x = element_text(size = 10),
    strip.background = element_rect(
      fill = "grey90",
      color = NA
    ),
    strip.text = element_text(
      face = "bold",
      size = 16
    )
  ) +
  labs(  y = "Lambda",x = "Fishing scenario", fill = "Fishing scenario" )


# Save plot
ggsave(
  file.path(out_dir, "ViolinPlot_KeptBasemodel_bootstrap.jpg"),
  plot = Kept_violin,
  width = 16,
  height = 12,
  dpi = 300
)


# Kept simulation using only kept itterations  -----------------------------

##Extract parameters from selected itterations --------------------------------------------------------------

#Models with 25% fishing mortality kept the highest number of itterations when comparing it with observed population changes across all models. We will use the output of the Base model (considering all posible natural mortality priors) with 20-25% fishing mortality as the new baseline for simmulations

#Kept pop DF DF
kept_pop_DF<-All_models_popDF_keep[All_models_popDF_keep$Scenario==25 & All_models_popDF_keep$JAGS_Model=="Base NM",]

#Kept PArameter summary
kept_params_DF<-All_Summary_keep[All_Summary_keep$Scenario==25 & All_Summary_keep$JAGS_Model=="Base NM",]


##Projection plot------


pop_kept <- ggplot(
  kept_pop_DF,
  aes(
    x = Year,
    y = Population,
    group = Iteration
    
  )
) +
  geom_line(color = "grey", alpha = 0.15) +
  stat_summary(
    fun = mean,
    geom = "line",
    aes(group = 1),
    color = "blue",
    linetype = "dashed",
    linewidth = 1
  ) +
  theme_classic(base_size = 20) +
  theme(axis.text.x = element_text(size = 18)
  ) +
  labs(
    title = " ",
    x = "Years",
    y = "Population"
  )

#Write kept itteration parameter data
ggsave(
  file.path(out_dir, "Kept_populations_bootstrap.jpg"),
  plot = pop_kept,
  width = 14,
  height = 12,
  dpi = 300
)

pop_kept

##Final violin lambda comparison plot---------------

Final_Violin_DF<-Kept_violin_DF|>select(Iteration,Scenario,lambda,JAGS_Model)|>
  filter(Scenario==25)|>
  rename("Growth_Rate"=lambda)|>
  mutate(JAGS_Model="Kept",
         Model = case_when(
                 Scenario == 25  ~ "Kept (25% fishing)"))|>
  rbind(Violin_df[Violin_df$JAGS_Model=="Base NM",])|>
  mutate(
  Model = factor(
    Model,
    levels = c(
      "30% fishing",
      "25% fishing",
      "Kept (25% fishing)",
      "20% fishing",
      "15% fishing",
      "10% fishing",
      "5% fishing",
      "No fishing" ))
  )

#Aestethic options

Model_colors <- Final_Violin_DF |>
  group_by(Model) |>
  summarise(mean_growth = mean(Growth_Rate, na.rm = TRUE))

Final_Violin_DF <- Final_Violin_DF |>
  left_join(Model_colors, by = "Model")

Final_Violin_plot <- ggplot(
  Final_Violin_DF,
  aes(x = Model, y = Growth_Rate)
) +
  geom_violin(
    aes(fill = mean_growth),
    scale = "width",
  ) +
  scale_fill_viridis_c(
    option = "mako",
    direction = 1,
    name = "Mean polulation growth rate",
    begin = 0,
    alpha = 0.8,
    guide = guide_colorbar(
      direction = "horizontal",
      title.position = "top",
      title.hjust = 0.5,
      barwidth = 40,
      barheight = 2
    )
  )+
  geom_boxplot(
    width = 0.15,
    color = viridis(12, option = "mako")[1],
    fill = viridis(12, option = "mako")[8],
    linewidth = 1.1
  ) +
  geom_point(
    stat = "summary",
    fun = "mean",
    color = viridis(12, option = "mako")[1],
    fill = viridis(12, option = "mako")[6],
    shape = 21,
    size = 5
  ) +
  geom_hline(
    yintercept = 1,
    linetype = "dashed",
    color = "red",
    linewidth = 1
  ) +
  theme_classic(base_size = 20) +
  theme(
    legend.position = "bottom",
    axis.text.x = element_text(size = 18)
  ) +
  labs(
    y = "Population Growth Rate",
    x = "Fishing scenario"
  )


# Save plot
ggsave(
  file.path(out_dir, "ViolinPlot_Scenarios_bootstrap.jpg"),
  plot = Final_Violin_plot,
  width = 16,
  height = 12,
  dpi = 300
)


#Growth summary

#DF with summary of groth rate by scenario
summary_Violin_df_kept <- Final_Violin_DF |>
  group_by(Model) |>
  summarise(
    mean_lambda = mean(Growth_Rate, na.rm = TRUE),
    sd_lambda = sd(Growth_Rate, na.rm = TRUE),
    Q.025=quantile(Growth_Rate, probs = 0.025),
    Q.975=quantile(Growth_Rate, probs = 0.975),
    percent = sum(Growth_Rate >= 1, na.rm = TRUE) /
      sum(!is.na(Growth_Rate)),
    
    .groups = "drop"
  )

# Save summary
write.csv(
  summary_Violin_df_kept,
  file.path(out_dir, "growth_by_model_BM_bootstrap.csv"),
  row.names = FALSE
)


# Elasticity --------------------------------------------------------------

##All base models parameter elasticity-------

Fishing_means <- Scenario_violin_df_all |>
  
  group_by(JAGS_Model,Scenario) |>
  summarise(
    mean_lambda = mean(Growth_Rate),
    sd_lambda = sd(Growth_Rate),
    n = n(),
    .groups = "drop"
  )

Fishing_sensitivity <- Fishing_means |>
  group_by(JAGS_Model) |>
  summarise(
    Elasticity = coef(
      lm(log(mean_lambda) ~ log(Scenario + 1))
    )[2],
    .groups = "drop"
  )

Fishing_sensitivity


NM_comparison <- Fishing_means |>
  group_by(Scenario) |>
  mutate(
    Base_lambda = mean_lambda[JAGS_Model == "Base NM"],
    Difference_percent =
      (mean_lambda - Base_lambda) / Base_lambda * 100
  ) |>
  ungroup()

NM_comparison


Sensitivity_DF <- NM_comparison |>
  left_join(
    Fishing_sensitivity,
    by = "JAGS_Model"
  ) |>
  select(JAGS_Model,Scenario,mean_lambda,
    sd_lambda,n,Base_lambda,Difference_percent,
    Elasticity)

# Export CSV
write.csv(
  Sensitivity_DF,
  file.path(out_dir,"Sensitivity_Analysis.csv"),
  row.names = FALSE
)



##Matrix Elasticity------------


extract_kept_matrices <- function(model_results, iterations_keep, model_name) {
  
  keep <- filter(iterations_keep, JAGS_Model == model_name)
  scenario_index <- sapply(model_results, `[[`, "scenario_id")
  
  matrices <- lapply(unique(keep$Scenario), function(s) {
    iter <- unique(keep$Iteration[keep$Scenario == s])
    model_results[[match(s, scenario_index)]]$A_matrices[iter] |>
      setNames(paste0("Iteration_", iter))
  })
  
  setNames(matrices, paste0("Scenario_", unique(keep$Scenario)))
}


A_matrices_keep <- list(
  "Base NM" = extract_kept_matrices(
    BaseM_results, iterations_keep, "Base NM"
  ),
  "Low NM" = extract_kept_matrices(
    lowNM_results, iterations_keep, "Low NM"
  ),
  "High NM" = extract_kept_matrices(
    highNM_results, iterations_keep, "High NM"
  ),
  "Juvenile" = extract_kept_matrices(
    JuvenileM_results, iterations_keep, "Juvenile"
  )
)



#Kept Matrices for Scenario 25

A_t_list_E<-A_matrices_keep[["Base NM"]][["Scenario_25"]]

#Average matrix

A_t_keep_mean <- Reduce("+", A_t_list_E) / length(A_t_list_E)

write.csv(
  A_t_keep_mean,
  file.path(out_dir, "A_t_mean_Keep.csv")
)

elasticity_list <- lapply(A_t_list_E, elas)

# Convert list of matrices to data frame
elasticity_df <- map_dfr(
  seq_along(elasticity_list),
  function(i) {
    mat <- elasticity_list[[i]]
    as_tibble(mat) |>
      mutate(row = row_number()) |>
      pivot_longer(
        cols = -row,
        names_to = "col",
        values_to = "elasticity"
      ) |>
      mutate(
        col = as.integer(gsub("V", "", col)),
        iteration = i
      )
  }
)

##Summirized elasticity ---------------------------------------------------


# Tag important transitions and extract relevant data.
elasticity_df_nonzero <- elasticity_df %>%
  filter(elasticity != 0) %>%
  mutate(
 
    sex = case_when(
      col == 1 ~ "Neonates",
      col %in% 2:4 ~ "Males",
      col %in% 5:8 ~ "Females",
      TRUE           ~ NA_character_
    ),
    
    Stage = case_when(
      col == 1 ~ "Neonates",
      col %in% c(2, 5) ~ "Juveniles",
      col %in% c(3, 6) ~ "Subadults",
      col %in% c(4, 7) ~ "Adults",
      col == 8 ~ "Resting",
      TRUE     ~ NA_character_
    )
  ) %>%
  group_by(iteration, Stage, sex) %>%
  summarise(
    elasticity = sum(elasticity),
    .groups = "drop"
  ) %>%
  mutate(
    Stage = factor(
      Stage,
      levels = c("Neonates", "Juveniles", "Subadults", "Adults", "Resting")
    )
  )

# Average elasticity by stage and sex
Av_stage_elas <- elasticity_df_nonzero |>
  group_by(Stage, sex) |>
  summarise(
    elasticity = mean(elasticity),
    .groups = "drop"
  )

#Check elasticities add up to 1
print(Av_stage_elas)
sum(Av_stage_elas$elasticity)

#Summary table 

elasticity_stage_summary <- elasticity_df_nonzero |>
  group_by(Stage, sex) |>
  summarise(
    Mean_elasticity = mean(elasticity, na.rm = TRUE),
    SD_elasticity = sd(elasticity, na.rm = TRUE),
    Median_elasticity = median(elasticity, na.rm = TRUE),
    Q.025 = quantile(elasticity, 0.025, na.rm = TRUE),
    Q.975 = quantile(elasticity, 0.975, na.rm = TRUE),
    N_iterations = n_distinct(iteration),
    .groups = "drop"
  ) |>
  mutate(Parameter_type = "Stage") |>
  rename(Parameter = Stage)


# Elasticities by transition type
elasticity_transition <- elasticity_df %>%
  filter(elasticity != 0) %>%
  mutate(
    cell = paste0("(", row, ",", col, ")"),
    
    Transition_type = case_when(
      # Survival (staying in the same stage)
      row == col ~ "Survival",
      
      # Growth / stage transitions
      (row == 2 & col == 1) |
        (row == 3 & col == 2) |
        (row == 4 & col == 3) |
        (row == 5 & col == 1) |
        (row == 6 & col == 5) |
        (row == 7 & col == 6) |
        (row == 7 & col == 8) |
        (row == 8 & col == 7) ~ "Growth",
      
      # Reproduction (offspring produced by adult females)
      (row == 1 & col == 4) |
        (row == 1 & col == 7) ~ "Reproduction",
      
      TRUE ~ "Other"
    ),
    
    sex = case_when(
      col == 1 ~ NA,
      col %in% 2:4 ~ "Males",
      col %in% 5:8 ~ "Females",
      TRUE ~ NA_character_
    )
  ) %>%
  group_by(iteration, sex, Transition_type) %>%
  summarise(
    elasticity = sum(elasticity),
    .groups = "drop"
  )



#average by Transition Type
Av_Trans_elas<-elasticity_transition|>group_by(sex,Transition_type)%>%
  summarise(elasticity=mean(elasticity))

#Check they add up to 1
sum(Av_Trans_elas$elasticity)
print(Av_Trans_elas)

#Summary table
elasticity_transition_summary <- elasticity_transition |>
  group_by(Transition_type, sex) |>
  summarise(
    Mean_elasticity = mean(elasticity, na.rm = TRUE),
    SD_elasticity = sd(elasticity, na.rm = TRUE),
    Median_elasticity = median(elasticity, na.rm = TRUE),
    Q.025 = quantile(elasticity, 0.025, na.rm = TRUE),
    Q.975 = quantile(elasticity, 0.975, na.rm = TRUE),
    N_iterations = n_distinct(iteration),
    .groups = "drop"
  ) |>
  mutate(Parameter_type = "Transition") |>
  rename(Parameter = Transition_type)

#Combined summary

elasticity_summary <- bind_rows(
  elasticity_stage_summary,
  elasticity_transition_summary
) |>
  select(
    Parameter_type,
    Parameter,
    sex,
    Mean_elasticity ,
    SD_elasticity,
    Median_elasticity,
    Q.025,
    Q.975,
    N_iterations
  ) |>
  arrange(Parameter_type, sex, Parameter)

write.csv(
  elasticity_summary,
  file.path(out_dir,"elasticity_summary.csv"),
  row.names = FALSE)

#Overal top elasticities
 top_elasticities <- elasticity_summary |>
       group_by(Parameter_type, sex) |>
       slice_max(
            order_by = Median_elasticity,
             n = 1,
             with_ties = FALSE
         ) |>
       ungroup()
 
  top_elasticities

##Elasticity plots --------------------------------------------------------



# Density distributions By Stage


# Plot
Density_stage_elas <- ggplot(elasticity_df_nonzero, aes(x = elasticity)) +
  geom_density(aes(fill = sex), alpha = 0.6) +
  scale_fill_viridis_d(option = "mako",begin=0.5) +   # mako palette for sex categories
  scale_x_continuous(
    breaks = seq(0, 1, by = 0.2),
    limits = c(0, 1)
  ) +
  theme_minimal(base_size = 40) +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    legend.position = "bottom",
    legend.title = element_text(face = "bold"),
    axis.text.x = element_text(size=20)
  ) +
  labs(
    title = "",
    x = "Elasticity value",
    y = "Density",
    fill = "Sex"
  ) +
  facet_wrap(~ Stage, scales = "free", nrow = 1)

print(Density_stage_elas)


print(Density_stage_elas)

# Density distribution by Transition
Density_Trans_elas<-elasticity_transition|>
  filter(sex != "Neonates") |> 
  ggplot(aes(x = elasticity)) +
  geom_density(aes(fill = sex), alpha = 0.7) +
  scale_fill_viridis_d(option = "mako",begin=0.4, end =0.7) +   # mako palette for sex categories
  scale_x_continuous(
    breaks = seq(0, 1, by = 0.2),
    limits = c(0, 1)
  ) +
  theme_minimal(base_size = 40) +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    legend.position = "bottom",
    legend.title = element_text(face = "bold"),
    axis.text.x = element_text(size=25)
  ) +
  labs(
    title = "",
    x = "Elasticity value",
    y = "Density",
    fill = "Sex"
  ) +
  facet_wrap(~ Transition_type, scales = "free", nrow = 1)

print(Density_Trans_elas)


#Barplot by stage

Bar_stage_elas <- Av_stage_elas %>%
  filter(sex != "Neonates") %>%
  ggplot(aes(x = sex, y = elasticity, fill = Stage)) +
  geom_bar(stat = "identity", position = "fill", color = "white") +
  scale_y_continuous(labels = scales::percent_format()) +
  scale_fill_viridis_d(option = "mako",end = 0.3) +   # mako palette for stages
  labs(
    title = "",
    x = NULL,
    y = "Proportion of total elasticity",
    fill = "Stage"
  ) +
  theme_minimal(base_size = 40) +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    legend.position = "bottom",
    legend.title = element_text(face = "bold"),
    plot.margin = margin(t = 0, r = 200, b = 0, l = 0),
    panel.grid = element_blank()
  )

print(Bar_stage_elas)


#Combined By Stage

Combined_plot_stage <- Density_stage_elas + Bar_stage_elas +
  plot_layout(widths = c(2, 1)) 

print(Combined_plot_stage)


ggsave(file.path(out_dir,"ElasticityPlotStages.jpg"), plot = Combined_plot_stage,
       width = 30, height = 12, dpi = 300)


#Barplot by Transition

Bar_Trans_elas<-Av_Trans_elas %>%
  filter(sex != "Neonates") %>%
  ggplot(aes(x = sex, y = elasticity, fill = Transition_type)) +
  geom_bar(stat = "identity", position = "fill", color = "white") +
  scale_y_continuous(labels = scales::percent_format()) +
  scale_fill_viridis_d(option = "viridis",begin = 0.5, direction = -1) +   # mako palette for stages
  labs(
    title = "",
    x = NULL,
    y = "Proportion of total elasticity",
    fill = "Parameter"
  ) +
  theme_minimal(base_size = 40) +
  theme(
    plot.title = element_text(hjust = 0.6, size = 16, face = "bold"),
    legend.position = "bottom",
    legend.title = element_text(face = "bold"),
    plot.margin = margin(t = 0, r = 200, b = 0, l = 0),
    panel.grid = element_blank()
  )


print(Bar_Trans_elas)


#Combined By Transition

Combined_plot_Transition <- Density_Trans_elas + Bar_Trans_elas +
  plot_layout(widths = c(2, 1)) 

print(Combined_plot_Transition)

ggsave(file.path(out_dir,"ElasticityPlot.jpg"), plot = Combined_plot_Transition,
       width = 30, height = 12, dpi = 300)

# Jump to Final------------------------------------------------------------



