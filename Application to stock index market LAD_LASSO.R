#### define MSE function 
MSE = function(y,lag.d,threshold,coef){
  n = length(y)
  threshold = c(-10^8,threshold,10^8)
  index = list()
  mse = rep(0,length(coef))
  
  for (i in 1:length(coef)){
    index[[i]] = which(y[1:(n-lag.d)] <= threshold[i+1]&y[1:(n-lag.d)] > threshold[i])
    mse[i] = sum(abs(y[index[[i]]+lag.d]^2/ coef[i]^2 -1)) 
  }
  MSE = sum(mse)/(n-lag.d) 
  return(MSE)
}

#### define a function to auto-select a volatlity by threshold variable for forecasting
volatility_autoselect = function(y.lag.d,threshold,C){
  threshold=c(-10^10,threshold,10^10)
  index=rep(0,length(C))
  for (i in 1:length(C)){
    index[i] = ifelse(threshold[i]<y.lag.d & y.lag.d<=threshold[i+1],1,0)
  }
  Volatility=C[which(index==1)]
  return(Volatility)
}


# SZindex= read.csv(
#   file = "D:/?ô?????/????/Threshold ARCH/Application/??֤?ɷ?ָ????ʷ????.csv",
#   header = T)
# szpric = SZindex[727:2592,c(2,3)] #2012/1/4-2022/8/31 
# # ?ٷֱ???????
# return_full = (log(szpric[,1]) - log(szpric[,2]))*100
# ts.plot(return_full^2)
# 
# #??֤??ָ
# SZindex= read.csv(
#   file = "D:/?ô?????/????/Threshold ARCH/Application/??ָ֤???ն?????201201-202208.csv",
#   header = T)
# szpric = SZindex[1092:2593,c(2,3)] #2012/1/4-2022/8/31 729 879
# # ?ٷֱ???????
# return_full = (log(szpric[,1]) - log(szpric[,2]))*100
# ts.plot(return_full)
# lines(SZ.high_RV,col='red')


#????300ָ??
HSindex= read.csv(
  file = "D:/?ô?????/????/Threshold ARCH/Application/????300ָ???ն?????201201-202208.csv",
  header = T)
HSpric = HSindex[729:2594,c(2,3)] #2012/1/4-2022/8/31 729:2594

# ?ٷֱ???????
return_full = (log(HSpric[,1]) - log(HSpric[,2]))*100
ts.plot(return_full^2)





# ?????ؼ???
Box.test(return_full,lag=5,type='Ljung-Box') # residual sequence is uncorrelative
Box.test(return_full^2,lag=5,type='Ljung-Box') #squared residual sequence is correlative, so ARCH effect

#??????ͳ??
summary(return_full)
library(moments)
skewness(return_full) 
kurtosis(return_full)

# ȥ??ֵ????????????
res1 = return_full - mean(return_full)
# delect the zero value residual
res1[which(abs(res1)==0)] = 0.0001
# ?????ؼ???
Box.test(res1,lag=5,type='Ljung-Box') # residual sequence is uncorrelative
Box.test(res1^2,lag=5,type='Ljung-Box') #squared residual sequence is correlative, so ARCH effect
skewness(res1) 
kurtosis(res1)


# split data
m=1000 # forecasting data legth
res1_fit = res1[1:(length(res1)-m)] # in sample data 1-2276??2015/01/02-2021/03/26
res1_fore = res1[(length(res1)-m+1):length(res1)] # out of sample data 2021/03/27-2022/01/20


### lag.d selection by data-driven
opt.mse2 = rep(0,5)
#LAD LASSO
Appli_Index2=list()
for (lag.d in 1:5){
  Appli_Index2[[lag.d]] = LADLASSO_correct(res1_fit,lag.d)
  opt.mse2[lag.d] = MSE(res1_fit,lag.d,threshold = Appli_Index2[[lag.d]]$A,coef=Appli_Index2[[lag.d]]$C)
}

opt.d2 = which.min(opt.mse2) #lag.d=4
### estimate by two step procedure
# LAD-LASSO
Appli_Index12 = Appli_Index2[[opt.d2]]

mse = opt.mse2
result_in = Appli_Index12


### calculate sigma in sample
# standar sigma
lag.d=opt.d2
sigma.est = rep(0,length(res1_fit))
for(i in (lag.d+1):length(res1_fit)){
  sigma.est[i]=volatility_autoselect(res1_fit[i-lag.d],Appli_Index12$A,Appli_Index12$C)
}

TCHARM.res = res1_fit[(lag.d+1):length(res1_fit)]/sigma.est[(lag.d+1):length(res1_fit)]
qqnorm(TCHARM.res)
qqline(TCHARM.res)




### out of sample forecast
TCHARMvol.fore = rep(0,m)
TCHARMres.fore = rep(0,m)
est.fore = list()
n = length(res1_fit)
for (i in 1:(m/100)){
  lag.d = opt.d2
  threshold = Appli_Index12$A
  C = Appli_Index12$C
  
  # initial value; forecast 50 data by every estimator 
  TCHARMvol.fore[(100*(i-1)+1):(100*(i-1)+lag.d)] = res1_fit[(n-lag.d+1):n]
  
  for (j in 1:lag.d){
    TCHARMvol.fore[100*(i-1)+j]= volatility_autoselect(TCHARMvol.fore[100*(i-1)+j],threshold,C)
  }
  
  for(k in (lag.d+1):100){
    TCHARMvol.fore[100*(i-1)+k]=volatility_autoselect(res1_fore[100*(i-1)+k-lag.d],threshold,C)
  }
  
  
  # update estimator by rolling window
  res1_fit = c(res1_fit[101:length(res1_fit)],res1_fore[(100*(i-1)+1):(100*i)])
  #opt.mse2 = rep(0,5)
  #LAD LASSO
  Appli_Index2=list()
  
  if (i==(m/100)){
    end
  } else{
    # for (lag.d in 1:5){
    #   Appli_Index2[[lag.d]] = LADLASSO_correct(res1_fit,lag.d)
    #   opt.mse2[lag.d] = MSE(res1_fit,lag.d,threshold = Appli_Index2[[lag.d]]$A,coef=Appli_Index2[[lag.d]]$C)
    # }
    est.fore = LADLASSO_correct(res1_fit,lag.d)
    #opt.d2 = which.min(opt.mse2) 
    ### estimate by two step procedure
    # LAD-LASSO
    Appli_Index12 = est.fore
  }
}




################## LAD-GARCH
# split data
res1_fit = res1[1:(length(res1)-m)] # in sample data 1-2276??2015/01/02-2021/03/26
res1_fore = res1[(length(res1)-m+1):length(res1)] # out of sample data 2021/03/27-2022/01/20

#estimate
LADGARCH = LAD_GARCH0(res1_fit,c(0.01,0.01,0.01))
LADGARCH.theta = LADGARCH$theta.hat
LADGARCH.res = LADGARCH$resid
LADGARCH.sigma2 = LADGARCH$h
mean(abs(LADGARCH.res^2-1))
LADGARCHvol.est = LADGARCH.sigma2



ts.plot(res1_fit^2,ylim=c(0,50))
lines(LADGARCH.sigma2,col='red')
lines(sigma.est^2,col='blue')


### out of sample forecast
LADGARCHvol.fore = rep(0,m)
LADGARCHres.fore = rep(0,m)
n = length(res1_fit)
for (i in 1:(m/50)){
  LADGARCH.theta = LADGARCH$theta.hat
  LADGARCH.sigma2 = LADGARCH$h
  
  # initial value; forecast 50 data by every estimator 
  LADGARCHvol.fore[50*(i-1)+1] = LADGARCH.theta[1] + LADGARCH.theta[2]*res1_fit[n]^2 + LADGARCH.theta[3]*LADGARCH.sigma2[n]
  
  for (j in 2:50){
    LADGARCHvol.fore[50*(i-1)+j] = LADGARCH.theta[1] + LADGARCH.theta[2]*res1_fore[50*(i-1)+j-1]^2 + LADGARCH.theta[3]*LADGARCHvol.fore[50*(i-1)+j-1]
  }
  
  # update estimator by rolling window
  res1_fit = c(res1_fit[51:length(res1_fit)],res1_fore[(50*(i-1)+1):(50*i)])
  if (i==(m/50)){
    end
  } else{
    #LAD estimator
    LADGARCH = LAD_GARCH0(res1_fit,c(0.01,0.01,0.01))
  }
}




### Evaluation based on RV from high frequence data
# MSE
#RV = SZ.high_RV[729:2594]
RV = HS.high_RV[729:2594]
# estimation
mean((LADGARCHvol.est - RV[1:length(res1_fit)])^2)
mean(((sigma.est[(lag.d+1):length(sigma.est)])^2 - RV[(lag.d+1):length(res1_fit)])^2)

# forecast
# out of sample
mean((RV[(length(res1_fit)+1):length(res1)] - LADGARCHvol.fore)^2)
mean((RV[(length(res1_fit)+1):length(res1)] - TCHARMvol.fore^2)^2)

### QLIKE
# in sample
Q1.in = RV[1:length(res1_fit)]/LADGARCHvol.est #727
Qlike1.in = mean(Q1.in - log(Q1.in) - 1)
Q2.in = RV[(lag.d+1):length(res1_fit)]/(sigma.est[(lag.d+1):length(sigma.est)])^2
Qlike2.in = mean(Q2.in - log(Q2.in) - 1)
# out of sample
Q1.out = RV[(length(res1_fit)+1):length(res1)]/LADGARCHvol.fore
Qlike1.out = mean(Q1.out - log(Q1.out) - 1)
Q2.out = RV[(length(res1_fit)+1):length(res1)]/TCHARMvol.fore^2
Qlike2.out = mean(Q2.out - log(Q2.out) - 1)


ts.plot(RV[1:length(res1_fit)])
lines(LADGARCHvol.est,col='red')
lines((sigma.est[1:length(sigma.est)])^2,col='blue')

ts.plot(RV[(length(res1_fit)+1):length(res1)])
lines(LADGARCHvol.fore,col='red')
lines(TCHARMvol.fore^2,col='blue')

### MAE
# in sample
mean(abs(LADGARCHvol.est - RV[1:length(res1_fit)]))
mean(abs((sigma.est[(lag.d+1):length(sigma.est)])^2 - RV[(lag.d+1):length(res1_fit)]))

# out of sample
mean(abs(RV[(length(res1_fit)+1):length(res1)] - LADGARCHvol.fore))
mean(abs(RV[(length(res1_fit)+1):length(res1)] - TCHARMvol.fore^2))





################ potential threshold in first step

lambda.opt = function(y,lag.d,lambda){
  # ??һ??LAD-LASSO
  #1# Initialize things
  n=length(y)
  y.order=order(y[-c((n-lag.d+1):n)]) 
  
  #y.order=y.order[-which(y.order==1)]
  
  X_thres=y[y.order]  ## threshold variable
  
  # original y
  y.original2 = y[y.order+lag.d]^2
  
  #y=y[y.order+lag.d]^2					#Sorted y
  #y=log(y[y.order+lag.d]^2)
  y=log((y[y.order+lag.d])^2)
  nn=length(y)
  
  X=matrix(1,nrow=nn,ncol=nn)
  X[!lower.tri(X, diag = TRUE)] <- 0
  #beta.or=LAD(y,X,intercept=F)
  beta.or = rep(0,nn)
  #beta.or=solve(t(X)%*%X)%*%X%*%y
  beta.lad=MTE::LADlasso(y,X,beta.ini= beta.or,lambda=lambda,adaptive = F,intercept=F)
  pos.A.index=which(beta.lad$beta!=0)
  
  RSS1 = sum((y-X%*%beta.lad$beta)^2)
  RSS2 = sum(abs(y-X%*%beta.lad$beta))
  return(list(threshold=X_thres[pos.A.index],loss1 = RSS1,loss2 = RSS2,nonset = pos.A.index))
}

### optimal lambda
lambda = seq(0.001,0.05,0.001)
loss1 = rep(0,length(lambda))
loss2 = rep(0,length(lambda))
nonzero.num = rep(0,length(lambda))
for(i in 1:length(lambda)){
  fit = lambda.opt(y = res1_fit,lag.d = 1,lambda = lambda[i])
  loss1[i] = fit$loss1
  loss2[i] = fit$loss2
  nonzero.num[i] = length(fit$nonset) 
  print(i)
}

BIC = rep(0,length(lambda))
for(j in 1:length(lambda)){
  BIC[j] = log(loss2[j]/length(res1_fit)) + log(length(res1_fit))/length(res1_fit)*(nonzero.num[j])
}


lambda_opt = lambda[34] #lambda[which.min(BIC)]
firststep.fit = lambda.opt(y = res1_fit,lag.d = 1,lambda = 0.033)
#### potential thresholds and sigmas
X_thres[firststep.fit$nonset]


# Fit = lars::lars(X,y,type = 'lasso')
# bic = rep(0,length(Fit$lambda))
# nonzero = rep(0,length(Fit$lambda))
# for(i in 1:length(Fit$lambda)){
#   nonzero[i] = length(which(Fit$beta[i,]!=0))
#   bic[i] = log(Fit$RSS[i]/length(y)) + log(length(y))/length(y)*(nonzero[i])
# }
#   
# lambda.opt = Fit$lambda[which.min(bic[-1])]  
# Fit$beta[which.min(bic),] 
# 
# CV = lars::cv.lars(X,y,trace=TRUE,max.steps=80)
# lambda.cv = CV$index[which.min(CV$cv)]
# which(!Fit$beta[6,]==0)
# which(Fit$lambda==lambda.cv)
# Fit$lambda[1628]
# 
# which(Fit$beta[1628,]!=0)
