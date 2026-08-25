## Description of the study  ---------------------------------------------------
## This is a simulation study to compare various formulas for calculating PB0

# Set up of the simulation------------------------------------------------------
# parameters of the simulation
N.simulations=2000 # number of trials to generate
N=250 # total number of individuals randomized in the trial
p.drug=0.5 # probability of being randomized to the drug
p.male=0.5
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
estimand.PB0=p.male*y.males.drug+(1-p.male)*y.females.pla-
  (p.male*y.males.pla+(1-p.male)*y.females.pla)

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
                ( sum(y[group==2])+sum(y[group==4]))/
                (sum(group==2)+sum(group==4))
  )
  
  PB_new_1=with(dat1, 
                ( 1/p.drug.obs*sum(y[group==1])+1/p.pla.obs*sum(y[group==4]))/
                  (1/p.drug.obs*sum(group==1)+1/p.pla.obs*sum(group==4)) 
                -  ( sum(y[group==2])+sum(y[group==4]))/
                  (sum(group==2)+sum(group==4)))
  
  
  PB_new_2=with(dat1, 
                (1/sum(group==1)*sum(y[group==1])-1/sum(group==2)*sum(y[group==2]))*
                  (sum(group==1)+sum(group==2))/N)
  
  
  PB_OLD=c(PB_OLD,PB_old )
  PB_NEW_1=c(PB_NEW_1, PB_new_1)
  PB_NEW_2=c(PB_NEW_2, PB_new_2)
  print(Nsim)
}

# Obtain metrics 
bias.OLD=mean(PB_OLD-estimand.PB0)
bias.NEW_1=mean(PB_NEW_1-estimand.PB0)
bias.NEW_2=mean(PB_NEW_2-estimand.PB0)

MSE.OLD=mean((PB_OLD-estimand.PB0)^2)
MSE.NEW_1=mean((PB_NEW_1-estimand.PB0)^2)
MSE.NEW_2=mean((PB_NEW_2-estimand.PB0)^2)   


cat("Old estimator: bias=", round(bias.OLD, 4) ,"MSE=",round(MSE.OLD,3), "\n",
    "New estimator 1: bias=", round(bias.NEW_1, 4) ,"MSE=",round(MSE.NEW_1,3),"\n",
    "New estimator 2: bias=", round(bias.NEW_2, 4) ,"MSE=",round(MSE.NEW_2,3))
