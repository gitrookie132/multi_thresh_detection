######
## Simulation of TAR process
######

# simTAR=function(n,rept0,rho=list(seq1=c(1,0.1),seq2=c(1,0.5,0.8),seq3=c(2,0.1,-0.6)),theta=c(-0.5,0.6),sigma0=1,lag.d=1){
# # Checking
# n.seg=length(rho)
# if((length(theta)+1)!=n.seg){print("Number of segments must be 1+number of threshold");break}
# 
# #Simulation
# burnin=500
# epsilon=matrix(rnorm((n+burnin)*rept0),ncol=rept0)*sigma0
# y=matrix(0,nrow=n+burnin,ncol=rept0)
# 
# #len.rho is a (n.seg by 1) vector containing the order of each segment
# len.rho=rep(0,n.seg)
# for (i in 1:n.seg){
# 	len.rho[i]=length(rho[[i]])-1
# }
# 
# temp.max=max(len.rho)
# 
# y[1:temp.max,]=epsilon[1:temp.max,]
# 
# for (i in (temp.max+1):(n+burnin)){
# 	y[i,]=rho[[1]]%*%c(1,y[(i-1):(i-len.rho[1]),])+epsilon[i,]	
# 	for (j in 2:n.seg){
# 		y[i,]=y[i,]+(rho[[j]]%*%c(1,y[(i-1):(i-len.rho[j]),])-rho[[j-1]]%*%c(1,y[(i-1):(i-len.rho[j-1]),]))*(y[i-lag.d,]>theta[j-1])	
# 	} 
# }
# y=y[(burnin+1):(n+burnin),]
# 
# theta<<-theta
# 
# return(list(y=y,para=rho,cp=theta))
# }
#
# Reg.Var=simTAR(1000,1)


######
## Estimation algorithm: LASSO for threshold GARCH model (TGARCH)
######
#kMax=10;M.lag=1;lag.d=1;int=1;gap0=3;lambdaT=3;n=1000;Reg.Var=simulate_two_regime_data(n=1000,rept0=1)
est.LARS=function(Reg.Var=NULL, r=NULL,kMax=5,M.lag=1,lag.d=1,int=1,gap0=3,lambdaT=1.5,n=1000){
# Reg.Var: 可选，数据对象（如sim_result），如果为NULL则自动生成
# kMax: 最大允许门限数, M.lag: 最大AR滞后阶数, lag.d: 门限滞后, int: 是否包含截距, gap0: 门限间隔, lambdaT: IC惩罚项, n: 样本量


  if (is.null(Reg.Var) & is.null(r)) {
    stop("请提供 Reg.Var 对象 或 直接提供收益率序列 r")
  }
  
  if (!is.null(Reg.Var)) {
    if (!("r" %in% names(Reg.Var))) {
      stop("Reg.Var 对象必须包含元素 r")
    }
    r = Reg.Var$r
  }
  
  if (is.null(Reg.Var) & !is.null(r)) {
    # 如果只有r，就给个默认的para和threshold，避免后面出错
    Reg.Var = list(
      para = NA,
      threshold = NA
    )
  }
  
#首先要对sim_two_regime_garch生成的数据去除离群值
q1=quantile(r,0.25)
q3=quantile(r,0.75)
iqr=q3-q1
r=r[r >= (q1 - 1.5*iqr) & r <= (q3 + 1.5*iqr)]

y <- r^2
#对数据做一个标准化变换，使数据有正有负
y_mean=mean(y,na.rm=TRUE)
y_sd=sd(y,na.rm=TRUE)
y=(y-y_mean)/y_sd

n=length(y)

if (M.lag>lag.d){
y.order=order(r[-c(1:(M.lag-lag.d),(n-lag.d+1):n)])
} else{
y.order=order(r[-c((n-lag.d+1):n)])
}

# 构建设计矩阵X和X2，包含epsilon^2和v的滞后项（ARMA(1,1)结构）
#X不再是阈值变量，因为阈值变量是r，这里X是r的平方,X是第一个增加到设计矩阵的变量，和滞后变量r同下标
X = y[y.order+M.lag-lag.d]
r=r[y.order+M.lag-lag.d]
# 在X2后添加滞后阶项
X2 = list()
if (int == 1) {
  X2[[1]] = rep(1, length(X))
}
if (M.lag - lag.d > 0) {
  for (j in 1:(M.lag - lag.d)) {
    X2[[int + M.lag - j]] = y[y.order + j - 1]
  }
}
if (lag.d > 1) {
  for (j in (M.lag - lag.d + 2):M.lag) {
    X2[[int + M.lag + 1 - j]] = y[y.order + j - 1]
  }
}
#这一步去掉X2中的na值
X2=do.call(cbind,X2)
X2[is.na(X2)]=0
X.temp=X2
X2=list()
for(col in 1:ncol(X.temp)){
  X2[[col]]=X.temp[,col]
}

y = y[y.order + M.lag]  
M.lag = length(X2)
nn = length(X)
mu.hat = rep(0, nn)

## Group LARS algorithm, see yuan and lin 2006 JRSSSB
back.seq=nn:1
front.seq=1:nn
front.seq.gap=front.seq[1:(nn-M.lag)]
net=c(-(gap0:1),1:gap0)
old.A.index=0
tol=1e-8

k=0
c.hat=NULL
X.A0=NULL
x.uA=NULL
temp.temp=matrix(0,nn,kMax)

while(k<kMax){
  ##################
#2.a# Step.a) Current correlation
resid=y-mu.hat
# 初始化c.hat列表和abs.c.hat
c.hat = list()
for (i in 0:M.lag) {
  c.hat[[i+1]] = numeric(length(front.seq.gap))
}
abs.c.hat = numeric(length(front.seq.gap))

#先对X计算，再将滞后阶信息X2加上
c.hat[[1]]=cumsum(X[nn:1]*resid[nn:1])[back.seq[front.seq.gap]]
abs.c.hat=c.hat[[1]]^2
if (M.lag>0){
  for (i in 1:M.lag){
    # 对X2的每一个元素分别计算
    c.hat[[i+1]]=cumsum(X2[[i]][nn:1]*resid[nn:1])[back.seq[front.seq.gap]]
    abs.c.hat=abs.c.hat+c.hat[[i+1]]^2
  }
}

# 计算平均值
abs.c.hat = abs.c.hat / (M.lag+1)
##########################
# 以下代码保持不变
#2.b# step.b) Find the active set (A.index)
Cap.C.hat=max(abs.c.hat[!(front.seq.gap%in%old.A.index)])
new.A.index=sort(unique(c(old.A.index[old.A.index>0],front.seq.gap[abs.c.hat>=Cap.C.hat-tol])))
add.var=new.A.index[!(new.A.index%in%old.A.index)]
for (i in 1:(M.lag+1)){
c.hat[[i]]=c.hat[[i]][!(front.seq.gap%in%(add.var+net))]
}
solve.a=abs.c.hat[!(front.seq.gap%in%(add.var+net))]
front.seq.gap=front.seq.gap[!(front.seq.gap%in%(add.var+net))]
A.index=new.A.index
n.A.index=length(A.index[A.index>0])
old.A.index=new.A.index
#####################################
#2.c# step.d) Find current direction 
pos.A.index=A.index[A.index>0]
# 2.c步中的修改
if (k==0){
# 处理X
  X.A0[[1]]=as.matrix(outer(X[1:nn],rep(1,length(pos.A.index)))*sapply(pos.A.index,function(x){c(rep(0,x-1),rep(1,nn+1-x))}))
  X.A=X.A0[[1]]
if (M.lag>0){
  for (i in 1:M.lag){
# 处理X2[[i]]
    X.A0[[i+1]]=as.matrix(outer(X2[[i]][1:nn],rep(1,length(pos.A.index)))*sapply(pos.A.index,function(x){c(rep(0,x-1),rep(1,nn+1-x))}))
    X.A=cbind(X.A,X.A0[[i+1]])
}
}
X.A[is.na(X.A)]=0
G.A=t(X.A)%*%X.A
Inv.X=solve(G.A+(1e-5)*diag(nrow(G.A)),t(X.A))
gamma.A.k=Inv.X%*%resid
X.old=X.A
u.A=X.A%*%gamma.A.k
ttt=u.A
} else{
  #print(add.var)
  X.new=matrix(0,nn,M.lag+1)
  X.new[,1]=as.matrix(outer(X[1:nn],rep(1,length(add.var)))*sapply(add.var,function(x){c(rep(0,x-1),rep(1,nn+1-x))}))
  if (M.lag>0){
    for (i in 1:M.lag){
      X.new[,i+1]=as.matrix(outer(X2[[i]][1:nn],rep(1,length(add.var)))*sapply(add.var,function(x){c(rep(0,x-1),rep(1,nn+1-x))}))
    }
  }	
  BB=t(X.old)%*%X.new
  DD=t(X.new)%*%X.new
  
  H=solve((t(BB)%*%Inv.X%*%X.new-DD)+(1e-5)*diag(nrow(DD)),t(X.new))           # H=(B'A^{-1}B-D)^{-1}t(X2)
  HBAX1=H%*%X.old%*%Inv.X	
  InvXnew=Inv.X%*%X.new
  Inv.X=rbind(Inv.X-InvXnew%*%HBAX1+InvXnew%*%H,HBAX1-H)
  gamma.A.k=Inv.X%*%resid
  X.old=cbind(X.old,X.new)
  u.A=X.old%*%gamma.A.k
}

#############################
#2.e# step.e) Updata mu.hat
# 处理X，考虑X可能是矩阵的情况
x.uA[[1]]=cumsum(X[nn:1]*u.A[nn:1])[back.seq[front.seq.gap]]
solve.b=c.hat[[1]]*x.uA[[1]]
solve.c=x.uA[[1]]^2
if (M.lag){
for (i in 1:M.lag){
x.uA[[i+1]]=cumsum(X2[[i]][nn:1]*u.A[nn:1])[back.seq[front.seq.gap]]
solve.b=solve.b+c.hat[[i+1]]*x.uA[[i+1]]
solve.c=solve.c+x.uA[[i+1]]^2
}
}
solve.b=solve.b/(M.lag+1)
solve.c=solve.c/(M.lag+1)
solve.d=Cap.C.hat
solve.index1=(abs(solve.c-solve.d)<tol)
solve.index2=(abs(solve.c-solve.d)<tol)&(abs(solve.b-solve.d)<tol)
solve.index3=(abs(solve.c-solve.d)>tol)
alphaJ=rep(1,length(front.seq.gap))
linear.solve=(solve.a[solve.index1]-solve.d)/(solve.b[solve.index1]-solve.d)/2
alphaJ[solve.index1]=linear.solve
alphaJ[solve.index2]=NA
temp.s.a=solve.a[solve.index3]
temp.s.b=solve.b[solve.index3]
temp.s.c=solve.c[solve.index3]
temp.alpha=sqrt(abs((temp.s.b-solve.d)^2-(temp.s.a-solve.d)*(temp.s.c-solve.d)))
alpha1=(temp.s.b-solve.d+temp.alpha)/(temp.s.c-solve.d)
alpha2=(temp.s.b-solve.d-temp.alpha)/(temp.s.c-solve.d)
alphaJ[solve.index3]=alpha1*(alpha1>0)*(alpha1<=1)+alpha2*(alpha2>0)*(alpha2<=1)
temp=alphaJ[!(front.seq.gap%in%A.index)]
temp=temp[!is.na(temp)]
alpha.minJ=min(temp[temp>0])
temp.ind=(alpha.minJ==alphaJ)*(1:length(alphaJ))
if (k==0){
pre.A.index=pos.A.index
order.A.index=pos.A.index
} else{
order.A.index=c(order.A.index,pos.A.index[!(pos.A.index%in%pre.A.index)])
pre.A.index=pos.A.index
}
mu.hat=mu.hat+alpha.minJ*u.A
k=n.A.index
options(digit=3)
}

#unique is for removing redundent variables
order.A.index=unique(order.A.index[-(is.na(order.A.index)|(order.A.index==1))*(1:length(order.A.index))])
order.A.index<<-order.A.index
pos.A.index<<-pos.A.index
if (pos.A.index[1]!=1){pos.A.index=c(1,pos.A.index)}
if (pos.A.index[2]-pos.A.index[1]<gap0){pos.A.index=pos.A.index[-2]}


#找到每个区制内的观测值数量
rho=Reg.Var$para
theta=Reg.Var$threshold
n.in.seg=rep(0,length(rho))
n.in.seg[1]=sum(r<=theta[1])
if (length(rho)>2){
  for (ii in 2:(length(rho)-1)){
  n.in.seg[ii]=sum((r>theta[ii-1])&(r<theta[ii]))
}}
n.in.seg[length(rho)]=n-sum(n.in.seg[1:length(n.in.seg)-1])
print("N.in.seg")
print(n.in.seg)

#在这里再还原为原来的y
y=y*y_sd+y_mean
X=X*y_sd+y_mean
if (length(X2)>=2){
for (i in 2:length(X2)){
  X2[[i]]=X2[[i]]*y_sd+y_mean
}}
result=StepRegGpGen10_JOE(y,r,X,X2,pos.A.index,lambdaT)
return(result)
}


# #demo
# result = est.LARS(Reg.Var=NULL,kMax=10, M.lag=1, lag.d=1, int=1, gap0=3, lambdaT=1.5, n=1000,rho=list(rho1=list(omega=0.005, alpha=0.05, beta=0.8),rho2=list(omega=0.1, alpha=0.3, beta=0.6)))
# print(result)
