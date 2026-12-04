##############################################################################################
# This is modified code from:
# Moreno-Betancur M, Lee KJ, Leacy FP, White IR, Simpson JA, Carlin JB. 
# Canonical Causal Diagrams to Guide the Treatment of Missing Data in Epidemiologic Studies. 
# Am J Epidemiol. 2018 Dec 1;187(12):2705-2715. doi: 10.1093/aje/kwy173. 
# Erratum in: Am J Epidemiol. 2025 Mar 4;194(3):877-880. 
# doi: 10.1093/aje/kwae406. PMID: 30124749; PMCID: PMC6269242.
##############################################################################################

setwd("folder where parameters file is saved")

library(boot)
library(broom) 
library(mice)
library(arm)
library(ggplot2)
library(tidyverse)

rm(list = ls())
parms<-read.csv("parameters.csv")
source("Functions April 2026.R")
options(warnings=1000)
options(scipen = 999)

##########################
##Set Constant Parameters#
##########################
set.seed(29387)
n<-600
M<-50
Iter<-5
sim<-1000

##########################
##Set Varying Parameters##
##########################

###Strength of X on Y###
#Run one of the following:
#a. Null X.
truth<-0
#b. Strong X.
truth<-1

###Original or New Data Parameters###
#Run one of the following:
#a. First Set of Data Parameters (Aligns with Moreno 2018).
parms<-parms[1,]
fam<-"gaussian"
gen_x<-function(X){
  X<-rbinom(n,1,inv.logit(X_Int+X_Z1*Z1+X_Z2*Z2+X_U*U)) 
  return(X)}
gen_y<-function(Y){
  Y<-rnorm(n,mean=Y_Int+Y_Z1*Z1+Y_Z2*Z2+(Y_X*truth)*X,sd=Y_SD)
  return(Y)}
#b. Second Set of Data Parameters.
parms<-parms[2,]
fam<-"binomial"
gen_x<-function(X){
  temp<-rnorm(n,mean=X_Int+X_Z1*Z1+X_Z2*Z2+X_U*U,sd=Y_SD)
  X<-as.numeric(scale(temp))
  return(X)}
gen_y<-function(Y){
  Y<-rbinom(n,1,inv.logit(Y_Int+Y_Z1*Z1+Y_Z2*Z2+(Y_X*truth)*X))
  return(Y)}

##########################
##Missing Data Parameters#
##########################
#Use the following code to increase the strength of a given missingness parameter or pattern#
#Do not run any code in this section if the default (reference) parameters are desired#
#You can run both part a) and b) of this code to modify both MNAR/MAR patterns#

#a. Strengthen MAR Patterns#
# List of Possible MAR Patterns:
  #Y_Z2: Z2 predictiveness of missingness on Y.
  #X_Z2: Z2 predictiveness of missingness on X.
  #X_Y: Y predictiveness of missingness on X.
  #Z2_Y: Y predictiveness of missingness on Z2.
  #Y_X: X predictiveness of missingness on Y.
  #Z2_X: X predictiveness of missingness on Z2. 
parms[2,]<-ifelse(substr(names(parms),2,nchar(names(parms)))%in%c("INSERT MAR PATTERN(S) HERE"),parms[1,]*3,parms[1,])
parms<-parms[2,]

#b. Strengthen MNAR Patterns#
# List of Possible MNAR Patterns:
  #deltaX: X predictiveness of missingness on itself. 
  #deltaZ2: Z2 predictiveness of missingness on itself.
  #deltaY: Y predictiveness of missingness on itself. 
parms[2,]<-ifelse(substr(names(parms),1,nchar(names(parms)))%in%c("INSERT MNAR PATTERN(S) HERE"),parms[1,]*3,parms[1,])
parms<-parms[2,]

#c. Strengthen All Missingness Patterns#
nam<-(substr(names(parms),1,1)%in%c("T",LETTERS[1:10])& 
        substr(names(parms),4,4)!="I" & substr(names(parms),5,5)!="I"&
        substr(names(parms),4,4)!="W" & substr(names(parms),5,5)!="W")|
  names(parms)%in%c("deltaZ2", "deltaX" , "deltaY" )
parms[nam]<-parms[nam]*3

####################
##BEGIN SIMULATION##
####################

## Create datasets to collect results#
attach(parms)
resCD<-data.frame()
resT<-data.frame()
resA<-data.frame()
resB<-data.frame()
resC<-data.frame()
resD<-data.frame()
resE<-data.frame()
resF<-data.frame()
resG<-data.frame()
resH<-data.frame()
resI<-data.frame()
resJ<-data.frame()
resK<-data.frame()
resL<-data.frame()
resM<-data.frame()
resN<-data.frame()
resO<-data.frame()
resP<-data.frame()

rpmT<-data.frame()
rpmA<-data.frame()
rpmB<-data.frame()
rpmC<-data.frame()
rpmD<-data.frame()
rpmE<-data.frame()
rpmF<-data.frame()
rpmG<-data.frame()
rpmH<-data.frame()
rpmI<-data.frame()
rpmJ<-data.frame()
rpmK<-data.frame()
rpmL<-data.frame()
rpmM<-data.frame()
rpmN<-data.frame()
rpmO<-data.frame()
rpmP<-data.frame()

## Start simulation loop#

for(i in 1:sim)
{

  ### GENERATE DATA FROM c-DAG

  U<-rnorm(n,0,1)
  Z1<-rbinom(n,1,inv.logit(Z1_Int+Z1_U*U))
  Z2<-rbinom(n,1,inv.logit(Z2_Int+Z2_U*U))
  X<-gen_x(X)
  Y<-gen_y(Y)

  ### COMPLETE DATA ANALYSIS#
  resCD<-rbind(resCD,c(coef(glm(Y~X+Z1+Z2,family=fam))["X"],
                       se.coef(glm(Y~X+Z1+Z2,family=fam))["X"],
                       mean(X),mean(Y),mean(Z1),mean(Z2)))

  ### GENERATE MISSING DATA AND ANALYSE FOR EACH m-DAG#
  
  for(let in c("T",LETTERS[1:16]))
  {
    W<-rnorm(n,0,1)

    if(let=="T")
    {
      MZ2<-rbinom(n,1,inv.logit(TZ2_Int+TZ2_W*W)) 
      MX<-rbinom(n,1,inv.logit(TX_Int+TX_W*W)) 
      MY<-rbinom(n,1,inv.logit(TY_Int+TY_W*W)) 
      
       
    }else if(let=="A")
    {
      MZ2<-rbinom(n,1,inv.logit(AZ2_Int+AZ2_Z1*Z1+AZ2_W*W))
      MX<-rbinom(n,1,inv.logit(AX_Int+AX_Z1*Z1+AX_W*W))
      MY<-rbinom(n,1,inv.logit(AY_Int+AY_Z1*Z1+AY_W*W))

    }else if(let=="B")
    {
      MZ2<-rbinom(n,1,inv.logit(BZ2_Int+BZ2_Z1*Z1+BZ2_X*X+BZ2_W*W))
      MX<-rbinom(n,1,inv.logit(BX_Int+BX_Z1*Z1+BX_Z2*Z2+BX_W*W))
      MY<-rbinom(n,1,inv.logit(BY_Int+BY_Z1*Z1+BY_Z2*Z2+BY_X*X+BY_W*W))

    }else if(let=="C")
    {
      MZ2<-rbinom(n,1,inv.logit(CZ2_Int+CZ2_Z1*Z1+CZ2_X*X+CZ2_Y*Y+CZ2_W*W))
      MX<-rbinom(n,1,inv.logit(CX_Int+CX_Z1*Z1+CX_Z2*Z2+CX_Y*Y+CX_W*W))
      MY<-rbinom(n,1,inv.logit(CY_Int+CY_Z1*Z1+CY_Z2*Z2+CY_X*X+CY_W*W))
      

    }else if(let=="D")
    {

      MZ2<-rbinom(n,1,inv.logit(DZ2_Int+DZ2_Z1*Z1+deltaZ2*Z2+DZ2_W*W))
      MX<-rbinom(n,1,inv.logit(DX_Int+DX_Z1*Z1+deltaX*X+DX_W*W))
      MY<-rbinom(n,1,inv.logit(DY_Int+DY_Z1*Z1+DY_W*W))

    }else if(let=="E")
    {
      MZ2<-rbinom(n,1,inv.logit(EZ2_Int+EZ2_Z1*Z1+EZ2_X*X+deltaZ2*Z2+EZ2_W*W))
      MX<-rbinom(n,1,inv.logit(EX_Int+EX_Z1*Z1+EX_Z2*Z2+deltaX*X+EX_W*W))
      MY<-rbinom(n,1,inv.logit(EY_Int+EY_Z1*Z1+EY_Z2*Z2+EY_X*X+EY_W*W))
      

    }else if(let=="F")
    {

      MZ2<-rbinom(n,1,inv.logit(FZ2_Int+FZ2_Z1*Z1+deltaZ2*Z2+FZ2_Y*Y+FZ2_W*W))
      MX<-rbinom(n,1,inv.logit(FX_Int+FX_Z1*Z1++deltaX*X+FX_Y*Y+FX_W*W))
      MY<-rbinom(n,1,inv.logit(FY_Int+FY_Z1*Z1+FY_W*W))
      
    }else if(let=="G")
    {
      MZ2<-rbinom(n,1,inv.logit(GZ2_Int+GZ2_Z1*Z1+GZ2_X*X+GZ2_W*W))
      MX<-rbinom(n,1,inv.logit(GX_Int+GX_Z1*Z1+GX_Z2*Z2+GX_W*W))
      MY<-rbinom(n,1,inv.logit(GY_Int+GY_Z1*Z1+GY_Z2*Z2+GY_X*X+deltaY*Y+GY_W*W))

    }else if(let=="H")
    {

      MZ2<-rbinom(n,1,inv.logit(HZ2_Int+HZ2_Z1*Z1+HZ2_X*X+HZ2_Y*Y+HZ2_W*W))
      MX<-rbinom(n,1,inv.logit(HX_Int+HX_Z1*Z1+HX_Z2*Z2+HX_Y*Y+HX_W*W))
      MY<-rbinom(n,1,inv.logit(HY_Int+HY_Z1*Z1+HY_Z2*Z2+HY_X*X+deltaY*Y+HY_W*W))
      
    }else if(let=="I")
    {
      MZ2<-rbinom(n,1,inv.logit(IZ2_Int+IZ2_Z1*Z1+IZ2_X*X+IZ2_Y*Y+deltaZ2*Z2+IZ2_W*W))
      MX<-rbinom(n,1,inv.logit(IX_Int+IX_Z1*Z1+IX_Z2*Z2+IX_Y*Y+deltaX*X+IX_W*W))
      MY<-rbinom(n,1,inv.logit(IY_Int+IY_Z1*Z1+IY_Z2*Z2+IY_X*X+IY_W*W))
      
    }else if(let=="J") 
    {
      MZ2<-rbinom(n,1,inv.logit(JZ2_Int+JZ2_Z1*Z1+JZ2_Y*Y+JZ2_X*X+deltaZ2*Z2+JZ2_W*W))
      MX<-rbinom(n,1,inv.logit(JX_Int+JX_Z1*Z1+JX_Y*Y+JX_Z2*Z2+deltaX*X+JX_W*W))
      MY<-rbinom(n,1,inv.logit(JY_Int+JY_Z1*Z1+JY_Z2*Z2+JY_X*X+deltaY*Y+JY_W*W))
                 
    }else if(let=="K")
    {
      MZ2<-rbinom(n,1,inv.logit(CZ2_Int+CZ2_Z1*Z1+CZ2_Y*Y+CZ2_W*W))
      MX<-rbinom(n,1,inv.logit(CX_Int+CX_Z1*Z1+CX_Y*Y+CX_W*W))
      MY<-rbinom(n,1,inv.logit(CY_Int+CY_W*W))
    
    }else if(let=="L")
    {
      MZ2<-rbinom(n,1,inv.logit(GZ2_Int+GZ2_Z1*Z1+GZ2_W*W))
      MX<-rbinom(n,1,inv.logit(GX_Int+GX_Z1*Z1+GX_W*W))
      MY<-rbinom(n,1,inv.logit(GY_Int+GY_Z1*Z1+deltaY*Y+GY_W*W))
      
    }else if(let=="M")
    {
      MZ2<-rbinom(n,1,inv.logit(HZ2_Int+HZ2_Z1*Z1+HZ2_Y*Y+HZ2_W*W))
      MX<-rbinom(n,1,inv.logit(HX_Int+HX_Z1*Z1+HX_Y*Y+HX_W*W))
      MY<-rbinom(n,1,inv.logit(HY_Int+HY_Z1*Z1+deltaY*Y+HY_W*W))
      
    }else if(let=="N")
    {
      MZ2<-rbinom(n,1,inv.logit(JZ2_Int+JZ2_Z1*Z1+deltaZ2*Z2+JZ2_W*W))
      MX<-rbinom(n,1,inv.logit(JX_Int+JX_Z1*Z1+deltaX*X+JX_W*W))
      MY<-rbinom(n,1,inv.logit(JY_Int+JY_Z1*Z1+deltaY*Y+JY_W*W))
      
    }else if(let=="O") 
    {
      MZ2<-rbinom(n,1,inv.logit(JZ2_Int+JZ2_Z1*Z1+JZ2_X*X+deltaZ2*Z2+JZ2_W*W))
      MX<-rbinom(n,1,inv.logit(JX_Int+JX_Z1*Z1+JX_Z2*Z2+deltaX*X+JX_W*W))
      MY<-rbinom(n,1,inv.logit(JY_Int+JY_Z1*Z1+JY_Z2*Z2+JY_X*X+deltaY*Y+JY_W*W))
      
    }else if(let=="P") 
    {
      MZ2<-rbinom(n,1,inv.logit(JZ2_Int+JZ2_Z1*Z1+JZ2_Y*Y+deltaZ2*Z2+JZ2_W*W))
      MX<-rbinom(n,1,inv.logit(JX_Int+JX_Z1*Z1+JX_Y*Y+deltaX*X+JX_W*W))
      MY<-rbinom(n,1,inv.logit(JY_Int+JY_Z1*Z1+deltaY*Y+JY_W*W))
    }

    ## Analyse data#
    nr<-paste("res",let,sep="")
    assign(nr,analyse(get(nr)))
    
    ## Calculate proportions of missingness#
    nm<-paste("rpm",let,sep="")
    assign(nm,missprop(get(nm)))

  }
  print(i)
  flush.console()
}

## Calculate performance indicators#
#Note that the m-DAGs K through P in the current study correspond to the following m-DAGS in the 2018/2025 study: K=C2, L=G2, M=H2, N-P=J2-J4.
RES<-data.frame()
RES<-rbind(RES,res_table0(resCD))
for(ll in c("T",LETTERS[1:16]))
{
  rr<-get(paste("res",ll,sep=""))
  RES<-rbind(RES,res_table(rr[seq(1,2*sim-1,2),])) #Complete Case#
  RES<-rbind(RES,res_table(rr[seq(2,2*sim,2),])) #MICE#
}

RES[,1:10]<-format(round(RES[,1:10],4),trim=T)
names(RES)<-c("RegCoeff","SE","Total_bias","MC_Total_Bias","MSE","MC_MSE","Coverage","MC_Coverage","Width","MC_Width")
RES<-cbind(DAG=c("Complete data","Trivial",rep("",1),"A",rep("",1),"B",rep("",1),"C",rep("",1),"D",rep("",1),"E",rep("",1),
                 "F",rep("",1),"G",rep("",1),"H",rep("",1),"I",rep("",1),"J",rep("",1),"K",rep("",1),"L",rep("",1),"M",rep("",1),
                 "N",rep("",1),"O",rep("",1),"P",rep("",1)),
           Strategy=c("",rep(c("Complete case","MICE"),17)),RES)

##Simulation Quality Assurance Plots (For Checking the Simulation)##
resCD$index<-seq(1:nrow(resCD))
ggplot(resCD,aes(x=resCD[,1],y=index))+geom_point()+ggtitle("Regression Coefficient")+xlab("Coefficient Value")+ylab("Simulation")+
  theme_bw()
ggplot(resCD,aes(x=resCD[,3],y=index))+geom_point()+ggtitle("Mean of X")+xlab("Mean of X")+ylab("Simulation")+theme_bw()
ggplot(resCD,aes(x=resCD[,4],y=index))+geom_point()+ggtitle("Mean of Y")+xlab("Mean of Y")+ylab("Simulation")+theme_bw()
ggplot(resCD,aes(x=resCD[,5],y=index))+geom_point()+ggtitle("Mean of Z1")+xlab("Mean of Z1")+ylab("Simulation")+theme_bw()
ggplot(resCD,aes(x=resCD[,6],y=index))+geom_point()+ggtitle("Mean of Z2")+xlab("Mean of Z2")+ylab("Simulation")+theme_bw()


## Calculate summary stats about missing data
RPM<-data.frame()
for(ll in c("T",LETTERS[1:16]))
{
  rr<-get(paste("rpm",ll,sep=""))
  RPM<-rbind(RPM,colMeans(rr))
}
names(RPM)<-c("Z2","X","Y","Any")
