#Final Code and Pseudocode for Final Project 
#Rcode
#Nino Koci
#Updated 6/27/2024 18:35pm

#______________________ 1. Stetting up the library _____________________________

#nescessary packages to run this sim
install.packages("PKPDsim")
devtools::install_github("ronkeizer/PKPDplot") 
devtools::install_github("ronkeizer/PKPDsimShiny")


library(PKPDsim)
library(PKPDsimShiny) 
library(PKPDplot) #necessary for helping with compartmental simulation and observation 
library(ggplot2) #this simulation will heavily feature ggplot
library(dplyr) # will help with statistics 

#______________________ 2. Setting up the simulation _____________________________

#using the sim_ode function we can add all the pk and pd equations we need to run this simulation
#we can also specify the  primary compartment and scale that that compartment will be adjusted to to render observations
#sate_int is to specify the initial dose for the compartment 
#we can also state where the initial dose will go to and the bioavailability of the dose

set new_ode_model (code = "
enter all compartment equations in dAdt[compartment]= format,"
                         state_initial concentration for dose in compartment 4 =0,
                         observation compartment = list( compartment =2 (effect compartment), scale(divide by) = V)to get a dCdt function instead
                         dose = list (compartment = 1(where it is ingested), bioavailability(usually 1)=1 )
)
  return new_ode_model for PK
end


pkpdmodel_ibuprofen_pkdata <- new_ode_model(code = "
    dAdt[1] = -KA * A[1]
    dAdt[2] = KA * A[1] -(CL/V) * A[2] + (Q/V2)*A[3] - Q/V*A[2]
    dAdt[3] = -(Q/V2)*A[3] + (Q/V)*A[2]
    conc= A[2]/V
    dAdt[4] = ke0 * (EFF*conc)/(conc+EC50) - ke0*A[4]
  ", 
                           state_init = "A[4] = 0;", 
                           
                           obs = list(cmt = 2, scale = "V"),
                           
                           dose = list(cmt = 1, bioav = 1)
)




parameters <-  list(parameter= value,
)

pk_pd_ibu_pain <- list(   # the parameters for PD Pain ratings
  "KA" = 1.52,
  "V" = 5.45,
  "V2"= 5.2,
  "CL" = 4.64,
  "Q"= 4.1,
  "EFF"=100,
  "EC50"=24.4,
  "ke0"=1.1
)

pk_pd_ibu_ep <- list(   # the parameters for PD Evoked potentials 
  "KA" = 1.52,
  "V" = 5.45,
  "V2"= 5.2,
  "CL" = 4.64,
  "Q"= 4.1,
  "EFF"=100,
  "EC50"=8.71,
  "ke0"=.27
)


run new_regimen(
enter amount(amt) = dose
enter number of doses(n)= 1 pill
enter interval (of doses) = n intervals
)
return regimen
end


reg_ibu <- new_regimen( # the drug regiment
  amt = 400,
  interval = 1,
  n = 1
)


n_ibu_trial<- 16 #number of individuals tested


#simulating the data 
run sim_ode(
  ode = new_ode_model we set up
  n_ind = number of individuals
  omega = cv_to_omega (
    part_cv= list(enter SD of parameter))
  parameters = parameter list we set up for Pain ratings or Evoked Potentials 
  regimen = regimen we set up
  t_obs = c(timepoints)
)
  return simulated data for all compartment 
end 


pkpdsimvalues_ibu <- sim_ode(
  ode = pkpdmodel_ibuprofen_pkdata,
  n_ind = n_ibu_trial,
  omega = cv_to_omega(
    par_cv = list(CL = 0.1, V = 0.1, V2 =0.125, Q = 0.2, ke0 = 0.05)), # the omega matrix is the subject variability for the parameters 
  parameters = pk_pd_ibu_pain,
  regimen = reg_ibu ,
  t_obs = c(0, 0.167,.33, .5, .75, 1, 1.5, 2, 2.5, 4, 5, 6, 8, 10) #timepoints of the observation
)

#ploting all compartments 

pkpdskim1plot_ibu_all_compt <- ggplot(pkpdsimvalues_ibu, aes(x = t, y = y, colour = factor(id))) +
  geom_line() +
  scale_colour_discrete(guide = "none") + 
  facet_wrap(~comp, scales = "free")

plot(pkpdskim1plot_ibu_all_compt)

#______________________ 3. PK model_____________________________

#simulating the data 

run sim_ode(
  ode = new_ode_model we set up
  n_ind = number of individuals
  omega = cv_to_omega (
    part_cv= list(enter SD of parameter))
  parameters = parameter list we set up for Pain ratings
  regimen = regimen we set up
  t_obs = c(timepoints)
  only_obs = T,#will only give the observation compartment which is a dCdt function
  )
  return simulated data for compartment 2_[S_ibu] in Blood Plasma
end

pkpdsimvalues_ibu_pkobs <- sim_ode(
  ode = pkpdmodel_ibuprofen_pkdata,
  n_ind = n_ibu_trial,
  omega = cv_to_omega(
    par_cv = list(CL = 0.1, V = 0.1, V2 =0.125, Q = 0.2, ke0 = 0.05)), 
  parameters = pk_pd_ibu_pain,
  regimen = reg_ibu ,
  t_obs = c(0, 0.167,.33, .5, .75, 1, 1.5, 2, 2.5, 4, 5, 6, 8, 10), 
  only_obs = T
)

pkpdsimvalues_ibu_pkobs_plot <- ggplot(pkpdsimvalues_ibu_pkobs, aes(x = t, y = y, colour = factor(id))) +
  geom_line() +
  scale_colour_discrete(guide = "none") + 
  facet_wrap(~comp, scales = "free") +
  ggtitle("S-Ibuprofen Plasma Concentration vs. Time") +
  xlab("Time(h)") + ylab("[S-Ibuprofen] in Plasma(mg/L)")

plot(pkpdsimvalues_ibu_pkobs_plot)

#pk statistics 

load dlpyr package
Sim_data_for_pk(sort by group t) (use sorted data for SD, and mean of concentration values(y))
  return sorted data
max(sorted data)
  return Cmax
from the sorted data for SD(find the value which corresponds to max(concentration or y values))
  return sdev_Cmax 
from the sorted data for t(find the value which corresponds to max(concentration or y values))
  return tmax_eff_pain 
Set initial auc in sorted data colum AUC = 0
  for counter i in set vector to (2:14)
assign initial loop values for t2 and y2 for row i
assign initial loop values for t1 and y1 for row i-1
set auc = auc + ((y2 + y1) / 2) * (t2 - t1)
  return auc
add auc values to sorted data in colum AUC in row i
  return sum AUC values
print auc
  return max AUC value
print Cmax
print sdev_Cmax
print tmax
  return values for the print function
end
  
  
mean_ibu_pkobs_per_time <- pkpdsimvalues_ibu_pkobs %>% group_by(t) %>% summarise(sdev=sd(y), y=mean(y))
Cmax <- max(mean_ibu_pkobs_per_time$y)
sdev_Cmax <-mean_ibu_pkobs_per_time$sdev[which.max(mean_ibu_pkobs_per_time$y)]
tmax <- mean_ibu_pkobs_per_time$t[which.max(mean_ibu_pkobs_per_time$y)]


mean_ibu_pkobs_per_time$AUC <- 0
auc <- 0

for (i in 2:14) {
  t1 <- mean_ibu_pkobs_per_time[i-1, "t"]
  t2 <- mean_ibu_pkobs_per_time[i, "t"]
  y1 <- mean_ibu_pkobs_per_time[i-1, "y"]
  y2 <- mean_ibu_pkobs_per_time[i, "y"]
  
  auc <- auc + ((y2 + y1) / 2) * (t2 - t1)
  mean_ibu_pkobs_per_time$AUC[i] <- auc
}

print(Cmax)
print(sdev_Cmax)
print(tmax)
print(auc)


#comparing the results with Lötsch et al.
Lötsch_et_al. <- c(20, 2.9, 1, .57, 67.5, 14.9)
PK_model<- c(Cmax, sdev_cmax, tmax, 0, auc, 0)
PKstats <- rbind (Lötsch_et_al., PK_model)
colnames(PKstats) <- c("Cmax(mg/L)", "SD_Cmax", "tmax(h)", "SD_tmax", "AUC(mg h/L)", "SD_AUC")



#______________________ 4. PD model_____________________________


#pd data can also be analyzed with some tweaking to the source code

set new_ode_model (code = "
enter all compartment equations in dAdt[compartment]= format,"
state_initial concentration for dose in compartment 4 =0,
observation compartment = list( compartment =4 (effect compartment), scale(divide by) = V)to get a dCdt function instead
dose = list (compartment = 1(where it is ingested), bioavailability(usually 1)=1 )
)
  return new_ode_model for PD
end


pkpdmodel_ibuprofen_pddata <- new_ode_model(code = "
    dAdt[1] = -KA * A[1]
    dAdt[2] = KA * A[1] -(CL/V) * A[2] + (Q/V2)*A[3] - Q/V*A[2]
    dAdt[3] = -(Q/V2)*A[3] + (Q/V)*A[2]
    conc= A[2]/V
    dAdt[4] = ke0 * (EFF*conc)/(conc+EC50) - ke0*A[4]
  ", 
                                            state_init = "A[4] = 0;", 
                                            
                                            obs = list(cmt = 4, scale = 1),
                                            
                                            dose = list(cmt = 1, bioav = 1)
)



#simulating the data 
run sim_ode(
ode = new_ode_model for PD
n_ind = number of individuals
omega = cv_to_omega (
part_cv= list(enter SD of parameter))
parameters = parameter list we set up for Pain ratings
regimen = regimen we set up
t_obs = c(timepoints)
only_obs = T,(#will only give the observation compartment which is a dAdt function which we will need to relabel as dEdt)
)
  return simulated data for compartment 4_pain 
end

pkpdsimvalues_ibu_pdobs_pain <- sim_ode(
  ode = pkpdmodel_ibuprofen_pddata,
  n_ind = n_ibu_trial,
  omega = cv_to_omega(
    par_cv = list(CL = 0.1, V = 0.1, V2 =0.125, Q = 0.2, ke0 = 0.05)), # the omega matrix is the subject variability for the parameters 
  parameters = pk_pd_ibu_pain,
  regimen = reg_ibu ,
  t_obs = c(0, 0.167,.33, .5, .75, 1, 1.5, 2, 2.5, 4, 5, 6, 8, 10), #timepoints of the observation
  only_obs = T
)

#ploting the PD Pain ratings curve

pkpdsimvalues_ibu_pdobs_pain_plot <- ggplot(pkpdsimvalues_ibu_pdobs_pain, aes(x = t, y = y, colour = factor(id))) +
  geom_line() +
  scale_colour_discrete(guide = "none") + 
  facet_wrap(~comp, scales = "free") +
  ggtitle("S-Ibuprofen %Eff in Pain Raitings vs Time") +
  xlab("Time(h)") + ylab("%Eff in Pain Raiting")

plot(pkpdsimvalues_ibu_pdobs_pain_plot)


#calculating Emax, tmax_eff for PD Pain ratings curve
load dlpyr package
Sim_data_for_pd_pain(sort by group t) (use sorted data for SD, and mean of concentration values(y))
  return sorted data
max(sorted data)
  return Emax_pain
from the sorted data for SD(find the value which corresponds to max(efficacy or y values))
  return sdev_Emax_pain 
from the sorted data for t(find the value which corresponds to max(efficacy or y values))
  return tmax_eff_pain 
print Emax_pain
print sdev_Emax_pain
print tmax_eff_pain
  return values for the print function 
end


mean_ibu_pdobs_per_time_pain <- pkpdsimvalues_ibu_pdobs_pain %>% group_by(t) %>% summarise(sdev=sd(y), y=mean(y))
Emax_pain <- max(mean_ibu_pdobs_per_time_pain$y)
sdev_Emax_pain <-mean_ibu_pdobs_per_time_pain$sdev[which.max(mean_ibu_pdobs_per_time_pain$y)]
tmax_eff_pain <- mean_ibu_pdobs_per_time_pain$t[which.max(mean_ibu_pdobs_per_time_pain$y)]

print(Emax_pain)
print(sdev_Emax_pain)
print(tmax_eff_pain) 


#let's do this for evoked potentials 
run sim_ode(
  ode = new_ode_model we set up
  n_ind = number of individuals
  omega = cv_to_omega (
    part_cv= list(enter SD of parameter))
  parameters = parameter list we set up for Evoked potentials 
  regimen = regimen we set up
  t_obs = c(timepoints)
  only_obs = T,(#will only give the observation compartment which is a dAdt function which we will need to relabel as dEdt)
  )
  return simulated data for compartment 4_pain 
end
  
pkpdsimvalues_ibu_pdobs_ep <- sim_ode(
  ode = pkpdmodel_ibuprofen_pddata,
  n_ind = n_ibu_trial,
  omega = cv_to_omega(
    par_cv = list(CL = 0.1, V = 0.1, V2 =0.125, Q = 0.2, ke0 = 0.05)), # the omega matrix is the subject variability for the parameters 
  parameters = pk_pd_ibu_ep,
  regimen = reg_ibu ,
  t_obs = c(0, 0.167,.33, .5, .75, 1, 1.5, 2, 2.5, 4, 5, 6, 8, 10), #timepoints of the observation
  only_obs = T
)


#plot for PD Evoked Potentials curve

pkpdsimvalues_ibu_pdobs_ep_plot <- ggplot(pkpdsimvalues_ibu_pdobs_ep, aes(x = t, y = y, colour = factor(id))) +
  geom_line() +
  scale_colour_discrete(guide = "none") + 
  facet_wrap(~comp, scales = "free") +
  ggtitle("S-Ibuprofen %Eff in Evoked potentials vs Time") +
  xlab("Time(h)") + ylab("%Eff in n Evoked Potentials")

plot(pkpdsimvalues_ibu_pdobs_ep_plot)

#calculating Emax, tmax_eff for PD Evoked Potentials curve

library dlpyr package
Sim_data_for_pd_ep(sort by group t) (use sorted data for SD, and mean of concentration values(y))
  return sorted data
max(sorted data)
  return Emax_ep
from the sorted data for SD(find the value which corresponds to max(efficacy or y values))
  return sdev_Emax_ep 
from the sorted data for t(find the value which corresponds to max(efficacy or y values))
  return tmax_eff_ep 
print Emax_ep
print sdev_Emax_ep
print tmax_eff_ep
  return values for the print function 
end

mean_ibu_pdobs_per_time_ep <- pkpdsimvalues_ibu_pdobs_ep %>% group_by(t) %>% summarise(sdev=sd(y), y=mean(y))
Emax_ep <- max(mean_ibu_pdobs_per_time_ep$y)
sdev_Emax_ep <-mean_ibu_pdobs_per_time_ep$sdev[which.max(mean_ibu_pdobs_per_time_ep$y)]
tmax_eff_ep <- mean_ibu_pdobs_per_time_ep$t[which.max(mean_ibu_pdobs_per_time_ep$y)]

print(Emax_ep)
print(sdev_Emax_ep)
print(tmax_eff_ep) 


#______________________ 5. Shiny Simulation_____________________________
#shiny app simulation
#just use the same variables from sim(), but change it to PKPDsimShiny::sim_ode_shiny ()

PKPDsimShiny::sim_ode_shiny (
  ode = pkpdmodel_ibuprofen_pkdata,
  n_ind = n_ibu_trial,
  omega = cv_to_omega(
    par_cv = list(CL = 0.1, V = 0.1, V2 =0.125, Q = 0.2, ke0 = 0.05)), # the omega matrix is the subject variability for the parameters 
  parameters = pk_pd_ibu_pain,
  regimen = reg_ibu ,
  t_obs = c(0, 0.167,.33, .5, .75, 1, 1.5, 2, 2.5, 4, 5, 6, 8, 10) #timepoints of the observation
)



