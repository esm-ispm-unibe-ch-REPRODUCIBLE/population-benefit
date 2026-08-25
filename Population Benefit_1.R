## Description of the study  ---------------------------------------------------
## This is a simulation study to compare various formulas for calculating 
## the population benefit of a model predicting individual treatment 
## effect (Efthimiou et al, https://doi.org/10.1002/sim.9665)

# Three estimators will be compared. The one in the original paper vs two 
# new estimators, that areaclso applicable
#  for the case of unequal randomization in the trial used to 
# evaluate the model

# In what follows we assume a trial randomizing patients to a drug or placebo
# We assume for simplicity that the model is informed by a 
# single covariate (sex assigned at birth, male vs female) and that it perfectly 
# predicts the outcome under drug and placebo for males and females

# Set up of the simulation------------------------------------------------------
# parameters of the simulation
N.simulations=2000 # number of trials to generate
N=2000 # total number of individuals randomized in the trial
p.drug=0.8 # probability of being randomized to the drug
p.male=0.5  # probability of being male

# below we fix the parameters that define the outcome according 
# to sex and treatment received
a=10 # placebo, males
b=4 # difference between females and males in placebo
c=1 # difference between drug and placebo in males
d=-2 # difference between effect in females  versus males

# outcomes in the four groups
y.males.pla=a 
y.males.drug=a+c
y.females.pla=a+b
y.females.drug=a+b+c+d

# PB estimand: this is what we want to estimate
estimand.PB1=p.male*y.males.drug+(1-p.male)*y.females.pla-
  (p.male*y.males.drug+(1-p.male)*y.females.drug)

PB_OLD=c()
PB_NEW_1=c()
PB_NEW_2=c()
# simulate --------------------------------------------------------------
for( Nsim in 1: N.simulations){
  
  t=rbinom(N,1, p=p.drug) # 0 placebo, 1 drug
  sex=rbinom(N,1, p=1-p.male) # 0 males, 1 females
  y=a+b*sex+c*t+d*t*sex
  dat1=data.frame(t,sex,y)
  
  
  ## estimate from data 
  dat1$group=1*(sex==0&t==1)+2*(sex==0&t==0)+3*(sex==1&t==1)+4*(sex==1&t==0)
  p.drug.obs=mean(dat1$t==1)
  p.pla.obs=1-p.drug.obs
  
  PB_old=with(dat1, 
              ( sum(y[group==1])+sum(y[group==4]))/
                (sum(group==1)+sum(group==4))-
                ( sum(y[group==1])+sum(y[group==3]))/
                (sum(group==1)+sum(group==3))
  )
  
  PB_new_1=with(dat1, 
                ( 1/p.drug.obs*sum(y[group==1])+1/p.pla.obs*sum(y[group==4]))/
                  (1/p.drug.obs*sum(group==1)+1/p.pla.obs*sum(group==4)) 
                -  ( sum(y[group==1])+sum(y[group==3]))/
                  (sum(group==1)+sum(group==3)))
  
  
  PB_new_2=with(dat1, 
                (1/sum(group==4)*sum(y[group==4])-1/sum(group==3)*sum(y[group==3]))*
                  (sum(group==3)+sum(group==4))/N)
  
  
  PB_OLD=c(PB_OLD,PB_old )
  PB_NEW_1=c(PB_NEW_1, PB_new_1)
  PB_NEW_2=c(PB_NEW_2, PB_new_2)
  print(Nsim)
}

# Obtain metrics 
bias.OLD=mean(PB_OLD-estimand.PB1)
bias.NEW_1=mean(PB_NEW_1-estimand.PB1)
bias.NEW_2=mean(PB_NEW_2-estimand.PB1)

MSE.OLD=mean((PB_OLD-estimand.PB1)^2)
MSE.NEW_1=mean((PB_NEW_1-estimand.PB1)^2)
MSE.NEW_2=mean((PB_NEW_2-estimand.PB1)^2)   


cat("Old estimator: bias=", round(bias.OLD, 4) ,"MSE=",round(MSE.OLD,3), "\n",
    "New estimator 1: bias=", round(bias.NEW_1, 4) ,"MSE=",round(MSE.NEW_1,3),"\n",
    "New estimator 2: bias=", round(bias.NEW_2, 4) ,"MSE=",round(MSE.NEW_2,3))
