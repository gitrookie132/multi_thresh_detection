rm(list=ls(all=TRUE))
#library(lars)
#library(corpcor)

# 05 Aug 2012. Estimation of TAR(p) model
# Use group lasso by Yuan and lin 2006 JRSSB

source("StepRegGpGen.R")
source("Sim_two_regime_data.r")
source("Estimation_TARp_Lasso.r")


##########################
## General implementation0
###########################
Imple=function(rept=1000,nn=1000,rho0=list(seq1=c(0.6,0.1),seq2=c(0.1,0.1)),theta0=c(0),sigma0=1,k.Max=10,M.lag=1,lag.d=1,int=1,gap0=5,lambdaT=20){
    count = rbind(0:5, rep(0,6), rep(0,6))
    Thre = NULL; Thre[[2]] = c(0,0); Thre[[1]] = 0; Thre[[3]] = c(0,0,0); Thre[[4]] = c(0,0,0,0); Thre[[5]] = rep(0,5);
    OrderA = NULL
    for (i in 1:rept) {
        Reg.Var = simulate_two_regime_data(n=nn,rept0=1,rho=rho0,theta=theta0,sigma0=sigma0,lag.d=lag.d,dist="norm")
        # result = est.LARS(sim_result, k.Max, M.lag, lag.d, int, gap0, lambdaT)
        result = est.LARS(Reg.Var,r=NULL,k.Max, M.lag, lag.d, int, gap0, lambdaT, nn)
        kk = min(length(result$A), 5)
        count[2, kk+1] = count[2, kk+1] + 1
        if ((kk > 0) & (kk < 6)) {
            if (count[2, kk+1] == 1) {
                Thre[[kk]] = result$A
            } else {
                if (kk == 1) {
                    Thre[[kk]] = c(Thre[[kk]], result$A)
                } else {
                    Thre[[kk]] = rbind(Thre[[kk]], result$A)
                }
            }
        }
    }
    return(count)
}
 # Imple(rept=50,rho0=list(seq1=c(6e-5,1.1),seq2=c(1e-5,0.45),seq3=c(2e-5,0.55)),theta0=c(-0.002,0.002),lambdaT=3.86)
 #Imple(rept=100,rho0=list(seq1=c(6e-5,1.1),seq2=c(1e-5,0.45)),theta0=c(0),lambdaT=12.79)
#Imple(rept=100,rho0=list(seq1=c(1e-4,0.96),seq2=c(1e-5,0.36)),theta0=c(0),lambdaT=12.79)
#Imple(rept=50,rho0=list(seq1=c(1e-4,0.96),seq2=c(1e-5,0.36),seq3=c(1.1e-4,0.46)),theta0=c(-0.005,0.005),lambdaT=4.16)
# count=Imple(rept=1,nn=400,rho0=list(seq1=c(2.7,0.8,-0.2),seq2=c(6,1.9,-1.2),seq3=c(1,0.7,-0.3)),theta0=c(5,12),sigma00=1,k.Max=40,M.lag=2,lag.d=2,int=1,gap0=5,info.crit(5,400))
# omega alpha 用MLE估，全正数怎么做自回归，把阈值改成非对称的（0，0.2），加权最小二乘
# 1 0.6
# 0.01 0.1
# 0.1 0.6
info.crit=function(kk,T){
if (kk==1){ #BIC
	return(log(T))
} else if (kk==2){ #AIC
	return(2)
} else if (kk==3){ #HQ
	return(2*log(log(T)))
} else if (kk==4){ #BIC2
	return(2*log(T))
} else if (kk==5){ #BIC3
	return(3*log(T))
}
}
###########################
###### 主循环：自动保存参数+结果 ######

# 定义所有 DGP 设置
DGP_list <- list(
  DGP2 = list(
    rho = list(seq1=c(1e-4,0.96),seq2=c(1e-5,0.36),seq3=c(1.1e-4,0.46)),
    theta = c(-0.005,0.005)
  ),
  DGP1 = list(
    rho = list(seq1=c(6e-5,1.1),seq2=c(1e-5,0.45),seq3=c(2e-5,0.55)),
    theta=c(-0.002,0.002)
  )
)

BIC_setting    <- 2
rept_setting   <- 100
nn_list        <- c(1000, 3000, 5000)

# # 如果已经有历史结果，不要覆盖
# if(!exists("all_results")) all_results <- list()
# 遍历每个 DGP
for(dgp_name in names(DGP_list)){
  dgp_params <- DGP_list[[dgp_name]]
  
  for(nn in nn_list){
    cat("Running", dgp_name, "with nn =", nn, "\n")
    
    res <- Ling(
      nn     = nn,
      BIC    = BIC_setting,
      rept0  = rept_setting,
      rho    = dgp_params$rho,
      theta  = dgp_params$theta
    )
    
    # -------- 自动生成结果名称（支持 rho 多段） --------
    rho_str <- ""
    for(k in seq_along(dgp_params$rho)){
      seq_k <- dgp_params$rho[[k]]
      rho_str <- paste0(rho_str,
                        "_rho", k, "_", seq_k[1], "_", seq_k[2])
    }
    
    name <- paste0(dgp_name, "_n", nn, rho_str, "_theta1_", dgp_params$theta[1],"_theta2_", dgp_params$theta[2])
    # --------------------------------------------------
    
    all_results[[name]] <- res
  } 
}

# all_results 中现在包含所有 DGP + nn 的结果，方便统一分析这段代码，如果是dgp列表里rho包含三个元素，做对应的修改
###########################
## Make Table
###########################
MakeTable=function(Tablek,rept0){
	nn.ind=c(1000,3000,5000)

Table4.set=c(0.5,0.7,0.9,0.999)
Table5.set=list(
  list(seq1=c(6e-5,1.1),seq2=c(1e-5,0.45),seq3=c(2e-5,0.55))
             )
theta=list(c2=c(-0.002,0.002))
Final=NULL

for (nn0 in nn.ind){

	if (Tablek==4){
	   Table.ans=matrix(0,length(Table4.set),5)
	   for (jj in 1:length(Table4.set)){
	   for (mm in 1:5){
		count=Imple(rept=rept0,nn=nn0,rho0=Table4.set[jj],theta0=NULL,sigma00=1,k.Max=20,M.lag=1,lag.d=1,int=0,gap0=5,lambdaT=2*info.crit(mm,nn0))		
		Table.ans[jj,mm]=count[2,1]/rept0
 	   }
	   }
	   Final=rbind(Final,Table.ans)
	}

	if (Tablek==5){
	   Table.ans=matrix(0,length(Table5.set),5)
	   for (jj in 1:length(Table5.set)){
	   for (mm in 1:5){	   
		count=Imple(rept=rept0,nn=nn0,rho0 =Table5.set[[jj]],theta0=theta[[jj]],k.Max=10,M.lag=1,lag.d=1,int=1,gap0=5,lambdaT=info.crit(mm,nn0))
		Table.ans[jj,mm]=count[2,length(theta[[jj]])+1]/rept0
 	   }
	   }
	   Final=rbind(Final,Table.ans)
	}


}
	return(Final)
}
MakeTable(5,50)


###########存一下结果################
# 规范命名：纯英文+明确含义，避免中文导致的兼容性问题
total_info <- list(
  # 数据矩阵：matrix类型（3行5列数值矩阵）
  data_matrix = matrix(
    data = c(
      0.41, 0.32, 0.51, 0.51, 0.27,
      0.49, 0.34, 0.60, 0.21, 0.19,
      0.53, 0.00, 0.72, 0.18, 0.06
    ),
    nrow = 3,
    ncol = 5,
    byrow = TRUE
  ),
  # rho参数：嵌套list类型（内部含3个数值向量）
  param_rho = list(
    list(
      seq1 = c(6e-5, 1.1),  # numeric vector: rho seq1 values
      seq2 = c(1e-5, 0.45), # numeric vector: rho seq2 values
      seq3 = c(2e-5, 0.55)  # numeric vector: rho seq3 values
    )
  ),
  # theta参数：list类型（内部含1个数值向量）
  param_theta = list(
    c2 = c(-0.002, 0.002)  # numeric vector: theta c2 values
  ),
  # 软间隔参数：numeric类型（单数值）
  param_soft_margin = 1e-3  # numeric: soft margin value
)
###########################
###########################


###########################
###########################
## Li and Ling's simulation example
### Ling's paper
###########################
#这个是没嵌入的，速度快
Ling=function(nn,BIC,rept0){
  
  count=rbind(0:5,rep(0,6),rep(0,6))
  Thre=NULL;Thre[[2]]=c(0,0);Thre[[1]]=0;Thre[[3]]=c(0,0,0);Thre[[4]]=c(0,0,0,0);
  OrderA=NULL
  Beta=NULL;Beta[[1]]=matrix(0,2,2);Beta[[2]]=matrix(0,3,2);Beta[[3]]=matrix(0,4,2);Beta[[4]]=matrix(0,5,2);
  Beta2=NULL;Beta2[[1]]=matrix(0,2,2);Beta2[[2]]=matrix(0,3,2);Beta2[[3]]=matrix(0,4,2);Beta2[[4]]=matrix(0,5,2);
  
  
  for (i in 1:rept0){
    print(i)
    sim_result = simulate_two_regime_data(
      n = nn, rept0 = 1,
      rho = list(seq1 = c(1,0.6), seq2 = c(0.1,0.1)),
      theta = c(0), sigma0 = 1, lag.d = 1,dist = "laplace"
    )
    
    result = est.LARS(sim_result,r=NULL, 10, 1, 1, 1, 5, BIC*log((nn)), n = nn)
    
    kk=length(result$A)
    count[2,kk+1]=count[2,kk+1]+1
    
    if (kk>0){
      if (count[2,kk+1]==1){
        Thre[[kk]]=result$A
        count[3,kk+1]=count[3,kk+1]+1
        Beta[[kk]]=result$B
        Beta2[[kk]]=(result$B^2)
        
      } else {
        Thre[[kk]]=rbind(Thre[[kk]],result$A)
        count[3,kk+1]=count[3,kk+1]+1
        Beta[[kk]]=Beta[[kk]]+result$B
        Beta2[[kk]]=Beta2[[kk]]+(result$B^2)
      }
    }	
  }
  print("COUNT")
  print(count)
  print("Threshold")
  print(apply(Thre[[1]],2,mean))
  print(apply(Thre[[1]],2,sd))
  ###########################
  print("Beta")
  Mean=Beta[[1]]/count[3,2]
  Vari=Beta2[[1]]/count[3,2]-Mean^2
  print(Mean)
  print(Vari)
  ###########################
  ###########################
}
#这个是嵌入QMLE参数估计的Ling函数，速度慢
Ling = function(nn, BIC, rept0, rho, theta = c(0)){
  
  count = rbind(0:5, rep(0,6), rep(0,6))
  Thre = NULL
  Thre[[1]] = c(0)
  Thre[[2]] = c(0,0)
  Thre[[3]] = c(0,0,0)
  Thre[[4]] = c(0,0,0,0)
  
  # Gaussian 相关参数初始化
  Beta  = list(matrix(0,2,2), matrix(0,3,2), matrix(0,4,2), matrix(0,5,2))
  Beta2 = list(matrix(0,2,2), matrix(0,3,2), matrix(0,4,2), matrix(0,5,2))
  
  # Laplace 相关定义：已注释（包括参数初始化）
  # BetaL  = list(matrix(0,2,2), matrix(0,3,2), matrix(0,4,2), matrix(0,5,2))
  # BetaL2 = list(matrix(0,2,2), matrix(0,3,2), matrix(0,4,2), matrix(0,5,2))
  
  for(i in 1:rept0){
    cat("Simulation:", i, "\n")
    
    sim_result = simulate_two_regime_data(
      n = nn, rept0 = 1,
      rho = rho, theta = theta, sigma0 = 1,
      lag.d = 1, dist = "norm"
    )
    
    result = est.LARS(sim_result, r=NULL, 10, 1, 1, 1, 5, BIC*log(log(nn)), n = nn)
    
    kk = min(length(result$A), 5)
    count[2, kk+1] = count[2, kk+1] + 1 
    
    if(kk > 0){
      if(count[2, kk+1] == 1){
        
        Thre[[kk]] = result$A
        count[3, kk+1] = 1
        
        # Gaussian 估计过程
        qm = tgarch_qmle(sim_result$r, thresholds = result$A, p=1, q=0)
        Beta[[kk]]  = qm$est
        Beta2[[kk]] = qm$est^2
        
        # Laplace 估计过程：已注释
        # qmL = tgarch_qmle_laplace(sim_result$r, thresholds = result$A, p=1, q=0)
        # BetaL[[kk]]  = qmL$est
        # BetaL2[[kk]] = qmL$est^2
        
      } else {
        
        Thre[[kk]] = rbind(Thre[[kk]], result$A)
        count[3, kk+1] = count[3, kk+1] + 1
        
        # Gaussian 估计过程（累积求和）
        qm = tgarch_qmle(sim_result$r, thresholds = result$A, p=1, q=0)
        Beta[[kk]]  = Beta[[kk]] + qm$est
        Beta2[[kk]] = Beta2[[kk]] + qm$est^2
        
        # Laplace 估计过程（累积求和）：已注释
        # qmL = tgarch_qmle_laplace(sim_result$r, thresholds = result$A, p=1, q=0)
        # BetaL[[kk]]  = BetaL[[kk]] + qmL$est
        # BetaL2[[kk]] = BetaL2[[kk]] + qmL$est^2
      }
    }
  }
  
  # Gaussian (for 1 threshold)：均值和方差计算
  Mean1  = Beta[[2]]  / count[3,3]
  Var1   = Beta2[[2]] / count[3,3] - Mean1^2
  
  # Laplace (for 1 threshold)：均值和方差计算：已注释
  # MeanL1 = BetaL[[1]] / count[3,2]
  # VarL1  = BetaL2[[1]]/ count[3,2] - MeanL1^2
  
  return(list(
    config = list(
      nn = nn,
      BIC = BIC,
      rept0 = rept0,
      rho = rho,
      theta = theta
    ),
    count = count,
    threshold_mean = apply(Thre[[2]], 2, mean),
    threshold_sd   = apply(Thre[[2]], 2, sd),
    Gaussian_mean  = Mean1,
    Gaussian_var   = Var1,
    # Laplace 相关返回结果：已注释
    # Laplace_mean   = MeanL1,
    # Laplace_var    = VarL1,
    raw_thresholds = Thre,
    Beta = Beta,
    Beta2 = Beta2
    # Laplace 相关参数返回：已注释
    # BetaL = BetaL,
    # BetaL2 = BetaL2
  ))
}
######主循环：自动保存参数+结果########
rho_setting = list(seq1=c(1e-4,0.96),
                   seq2=c(1e-5,0.36),
                   seq3=c(1.1e-4,0.46))

theta_setting = c(-0.005,0.005)
BIC_setting = 2
rept_setting = 100

nn_list = c(1000, 3000, 5000)

# all_results = list()#注意不要随便运行，会清空已有的结果

for(nsize in nn_list){
  cat("Running nn =", nsize, "\n")
  
  res = Ling(
    nn = nsize,
    BIC = BIC_setting,
    rept0 = rept_setting,
    rho = rho_setting,
    theta = theta_setting
  )
  
  # 名字中加入参数，方便区分
  name = paste0(
    "n", nsize,
    "_rho1_", rho_setting$seq1[1], "_", rho_setting$seq1[2],
    "_rho2_", rho_setting$seq2[1], "_", rho_setting$seq2[2],
    "_theta_", theta_setting
  )
  
  all_results[[name]] = res
}

#Ling(10000,2,100)
# Ling(600,2,10)
#
# Ling(1200,5,100)


###########################
### Long Time Series ######
###########################

LongTime=function(nn,BIC,rept0,rho0=list(seq1=c(1,-0.4),seq2=c(0.6,1),seq3=c(-1,-0.2)),theta0=c(-0.8,0.5),kMax0,M.lag0,lag.d0,gap0){

count=rbind(0:12,rep(0,13),rep(0,13))
Thre=NULL;Thre[[2]]=c(0,0);Thre[[1]]=0;Thre[[3]]=c(0,0,0);Thre[[4]]=c(0,0,0,0);
OrderA=NULL

for (i in 1:rept0){
    print(i)
    sim_result = simulate_two_regime_data(nn)
    result = est.LARS(20, 1, 1, 1, 5, BIC*log(nn), nn)
    kk=length(result$A)
    count[2,kk+1]=count[2,kk+1]+1
    if (kk>0){
    if (count[2,kk+1]==1){
    Thre[[kk]]=result$A
    count[3,kk+1]=count[3,kk+1]+1
    Beta[[kk]]=result$B
    Beta2[[kk]]=(result$B^2)
    
    } else {
    Thre[[kk]]=rbind(Thre[[kk]],result$A)
    count[3,kk+1]=count[3,kk+1]+1
    Beta[[kk]]=Beta[[kk]]+result$B
    Beta2[[kk]]=Beta2[[kk]]+(result$B^2)
    }
    }	
}
# print("COUNT")
# print(count)
# print("Threshold")
# print(apply(Thre[[8]],2,mean))
# print(apply(Thre[[8]],2,sd))
# ###########################
 }
# rho1=list(seq1=c(-0.6,-0.6),seq2=c(1.6,0.3,0.9),seq3=c(-0.6,-0.9),seq4=c(1.6,0.7,0.5),seq5=c(-0.6,0.1),seq6=c(1.6,-0.9),seq7=c(-0.6,0.9),seq8=c(1.6,-0.8,-0.2),seq9=c(-0.6,-1.1))
# LongTime(nn=50000,BIC=3,rept0=1000,rho0=rho1,theta0=c(-3.5,-2.5,-1.5,-0.5,0.5,1.5,2.5,3.5),kMax0=40,M.lag0=3,lag.d0=1,gap0=500)
# ###########################
# rho1=list(seq1=c(2.25,-0.6),seq2=c(3,0.3,0.9),seq3=c(4,-0.9),seq4=c(9,0.7,0.5),seq5=c(8,0.1),seq6=c(11,-0.9),seq7=c(9,0.9),seq8=c(12,-0.8,-0.2),seq9=c(9,-1.1))
# LongTime(nn=30000,BIC=3,rept0=10,rho0=rho1,theta0=c(-3.5,-2.5,-1.5,-0.5,0.5,1.5,2.5,3.5),kMax0=40,M.lag0=2,lag.d0=1,gap0=300)
# ###########################
                                                                                                                                                                                                             




