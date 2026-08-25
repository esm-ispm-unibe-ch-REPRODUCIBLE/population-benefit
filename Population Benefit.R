## Description of the study  ---------------------------------------------------
## This is a simulation study to compare various formulas for calculating 
## the population benefit of a model predicting individual treatment 
## effect (Efthimiou et al, https://doi.org/10.1002/sim.9665)

# Two formulas will be compared. The one in the original paper vs one that is
# also applicable for the case of unequal randomization in the trial used to 
# evaluate the model

# In what follows we assume a trial randomizing patients to a drug or placebo
# We assume for simplicity that the model is informed by a 
# single covariate (sex assigned at birth, male vs female) and that it perfectly 
# predicts the outcome under drug and placebo for males and females

# Set up of the simulation------------------------------------------------------
# parameters of the simulation
N.simulations=4 # number of trials to generate
N=1000 # total number of individuals randomized in the trial
p.drug=0.75 # probability of being randomized to the drug
p.male=0.8
a=10 # placebo, males
b=5 # difference between females and males in placebo
c=10 # difference between drug and placebo in males
d=-15 # difference between effect in females  versus males

# outcomes in the four groups
y.males.pla=a 
y.males.drug=a+c
y.females.pla=a+b
y.females.drug=a+b+c+d

# estimand
estimand.PB=p.male*y.males.drug+(1-p.male)*y.females.pla-
  (p.male*y.males.pla+(1-p.male)*y.females.drug)

PB_OLD=c()
PB_NEW=c()
PB_NEW2=c()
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
                ( sum(y[group==2])+sum(y[group==3]))/
                (sum(group==2)+sum(group==3))
              )
    
  PB_new=with(dat1, 
                  ( 1/p.drug.obs*sum(y[group==1])+1/p.pla.obs*sum(y[group==4]))/
                    (1/p.drug.obs*sum(group==1)+1/p.pla.obs*sum(group==4))-
                  ( 1/p.drug.obs*sum(y[group==2])+1/p.pla.obs*sum(y[group==3]))/
                    (1/p.drug.obs*sum(group==2)+1/p.pla.obs*sum(group==3))
              )
  
  
  n1=with(dat1, sum(group==1));  n2=with(dat1, sum(group==2)); 
  n3=with(dat1, sum(group==3)); n4=with(dat1, sum(group==4));

  PB_new2=with(dat1, 
                (n1+n2)/N* mean(y[group==1]) +(n3+n4)/N* mean(y[group==4]) 
               -(n1+n2)/N* mean(y[group==2]) -(n3+n4)/N* mean(y[group==3]) 
                )


  PB_OLD=c(PB_OLD,PB_old )
  PB_NEW=c(PB_NEW, PB_new)
  PB_NEW2=c(PB_NEW2, PB_new2)
  print(Nsim)
}

# Obtain metrics 
bias.OLD=mean(PB_OLD-estimand.PB)
bias.NEW1=mean(PB_NEW-estimand.PB)
bias.NEW2=mean(PB_NEW2-estimand.PB)

MSE.OLD=mean((PB_OLD-estimand.PB)^2)
MSE.NEW1=mean((PB_NEW-estimand.PB)^2)              
MSE.NEW2=mean((PB_NEW2-estimand.PB)^2)              


cat("Old estimator: bias=", round(bias.OLD, 4) ,"MSE=",round(MSE.OLD,3), "\n",
    "New estimator 1: bias=", round(bias.NEW1, 4) ,"MSE=",round(MSE.NEW1,3),"\n",
    "New estimator 2: bias=", round(bias.NEW2, 4) ,"MSE=",round(MSE.NEW2,3))
