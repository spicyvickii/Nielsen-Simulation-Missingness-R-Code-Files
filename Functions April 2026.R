##############################################################################################
# This is modified code from:
# Moreno-Betancur M, Lee KJ, Leacy FP, White IR, Simpson JA, Carlin JB. 
# Canonical Causal Diagrams to Guide the Treatment of Missing Data in Epidemiologic Studies. 
# Am J Epidemiol. 2018 Dec 1;187(12):2705-2715. doi: 10.1093/aje/kwy173. 
# Erratum in: Am J Epidemiol. 2025 Mar 4;194(3):877-880. 
# doi: 10.1093/aje/kwae406. PMID: 30124749; PMCID: PMC6269242.
##############################################################################################


# Apply MICE
apply_mice<-function(res,dat)
{
  if(fam=="binomial"){
  dat$Z1<-as.factor(dat$Z1)
  dat$Z2<-as.factor(dat$Z2)
  dat$Y<-as.factor(dat$Y)
  imp<-mice(dat,m=M,method=c("","logreg","norm","logreg"),maxit=Iter,printFlag=F)
  } else{
  dat$Z1<-as.factor(dat$Z1)
  dat$Z2<-as.factor(dat$Z2)
  dat$X<-as.factor(dat$X)  
  imp<-mice(dat,m=M,method=c("","logreg","logreg","norm"),maxit=Iter,printFlag=F)
  }
  res<-rbind(res,c(tidy(pool(with(imp,glm(Y~X+Z1+Z2,family=fam))))$estimate[2],
                   tidy(pool(with(imp,glm(Y~X+Z1+Z2,family=fam))))$std.error[2]))
  return(res)
}

# Apply complete case (CC) analysis
apply_CV<-function(res,dat)
{
  res<-rbind(res,c(coef(glm(Y~X+Z1+Z2,data=dat,na.action=na.omit,family=fam))["X"],
                   se.coef(glm(Y~X+Z1+Z2,data=dat,na.action=na.omit,family=fam))["X"]))
  return(res)
}

# Wrapper function to analyse
analyse<-function(res)
{
  dat<-data.frame(Z1,Z2,X,Y)
  dat$Z2[MZ2==1]<-NA
  dat$X[MX==1]<-NA
  dat$Y[MY==1]<-NA
  
if(all(is.na(dat$Z2))|all(is.na(dat$X))|all(is.na(dat$Y))|
   all(apply(dat[,c(2,3,4)],1,function(x)return(any(is.na(x))))))
{
res<-rbind(res,rep(NA,2))
res<-rbind(res,rep(NA,2))} else
{
res<-apply_CV(res,dat)
res<-apply_mice(res,dat)
}
return(res)
} 

# Get benchmark for bias calculations from complete data analysis  
res_table0<-function(res)
{
  resRow<-vector()
  x_bar<-mean(res[,1],na.rm=T)
  beta<-ifelse(truth==0,0,Y_X)
  sqrt_sim<-sqrt(sim)
  
    resRow<-c(x_bar, #Mean#
              sd(res[,1],na.rm=T), #SD of Mean#
              x_bar-beta, #Total Bias#
              sd(res[,1]-beta,na.rm=T)/sqrt_sim, #Total Bias MCSE#
              mean((beta-res[,1])^2), #Mean Square Error#
              sd((beta-res[,1])^2)/sqrt_sim, #Mean Square Error MCSE#
              sum(ifelse((res[,1]-1.96*res[,2]<=beta)&(res[,1]+1.96*res[,2])>=beta,1,0))/sim, #Coverage#
              sqrt((sum(ifelse((res[,1]-1.96*res[,2])<=beta&(res[,1]+1.96*res[,2])>=beta,1,0))/sim)* #Coverage MCSE#
                  (1-(sum(ifelse((res[,1]-1.96*res[,2])<=beta&(res[,1]+1.96*res[,2])>=beta,1,0))/sim))/sim), 
              mean((res[,1]+1.96*res[,2]-(res[,1]-1.96*res[,2])),na.rm=T), #Width#
              sd((res[,1]+1.96*res[,2])-(res[,1]-1.96*res[,2]))/sqrt_sim #Width MCSE#
    )
  return(resRow)}

# Calculate performance indicators for each approach
res_table<-function(res)
{
  resRow<-vector()
  
  x_bar<-mean(res[,1],na.rm=T)
  beta<-ifelse(truth==0,0,Y_X)
  sqrt_sim<-sqrt(sim)
  
  resRow<-c(x_bar, #Mean#
            sd(res[,1],na.rm=T), #SD of Mean#
            x_bar-beta, #Total Bias#
            sd(res[,1]-beta,na.rm=T)/sqrt_sim, #Total Bias MCSE#
            mean((beta-res[,1])^2), #Mean Square Error#
            sd((beta-res[,1])^2)/sqrt_sim, #Mean Square Error MCSE#
            sum(ifelse((res[,1]-1.96*res[,2]<=beta)&(res[,1]+1.96*res[,2])>=beta,1,0))/sim, #Coverage#
            sqrt((sum(ifelse((res[,1]-1.96*res[,2])<=beta&(res[,1]+1.96*res[,2])>=beta,1,0))/sim)* #Coverage MCSE#
              (1-(sum(ifelse((res[,1]-1.96*res[,2])<=beta&(res[,1]+1.96*res[,2])>=beta,1,0))/sim))/sim), 
            mean(abs((res[,1]-1.96*res[,2])-(res[,1]+1.96*res[,2])),na.rm=T), #Width#
            sd(abs((res[,1]-1.96*res[,2])-(res[,1]+1.96*res[,2])))/sqrt_sim #Width MCSE#
  )
  
  return(resRow)
}
                  
# Calculate proportions of missingness
missprop<-function(rpm)
{
  dat<-data.frame(Z1,Z2,X,Y)
  dat$Z2[MZ2==1]<-NA
  dat$X[MX==1]<-NA
  dat$Y[MY==1]<-NA
  rpm<-rbind(rpm,c(sum(is.na(dat$Z2)),sum(is.na(dat$X)),sum(is.na(dat$Y)),
                   sum(is.na(dat$Z2)|is.na(dat$X)|is.na(dat$Y)))/nrow(dat))
  return(rpm)
} 
