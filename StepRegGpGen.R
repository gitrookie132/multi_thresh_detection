### Stepwise regression for model selection
## Use the sequential method proposed by JOE

##############################################################################
### Stepwise regression with Groups of variables
### Then further select variables in each group
## USE MDL
##############################################################################

StepRegGpGen10_JOE<-function(y,r,X,X.Gp,pos.A.index,lambdaT){
  X=as.matrix(X)
  if(!is.numeric(y)) stop("y 不是数值型向量，实际类型为: ", class(y))
  if(!is.matrix(X) && !is.data.frame(X)) stop("X 不是矩阵或数据框，实际类型为: ", class(X))
  
  if(!is.list(X.Gp)) stop("X.Gp 不是列表，实际类型为: ", class(X.Gp))
  if(length(y) != nrow(as.matrix(X))) stop(paste0("y 长度(", length(y), ")与 X 行数(", nrow(as.matrix(X)), ")不一致"))
  if(length(X.Gp) > 0 && length(y) != length(X.Gp[[1]])) stop("y 长度与 X.Gp[[1]] 长度不一致")
  
  n.col=ncol(as.matrix(X))
  n.Gp=length(X.Gp)
  nn=length(y)
  thresh_var=r
  
  ## Location of Threshold
  if (pos.A.index[1]==1){
    A.index=c(pos.A.index,nn+1)
  } else {
    A.index=c(1,pos.A.index,nn+1)
    if (A.index[2]-A.index[1]<n.Gp+1){
      A.index=A.index[-2]
    }
  }
  
  ## MDL with all variables
  
  # Big matrix that stores the temp.rss for all combination of pieces
  n.full=length(A.index)-2
  full.index=1:n.full
  temp.sigma=rep(0,n.full)
  Combin=matrix(0,n.full+2,n.full+2)
  
  # mdl for the First Big piece
  temp=Do.fit(y,X,X.Gp,1,nn)
  last.mdl=log(temp)+lambdaT/nn*(n.Gp+1)
  Combin[1,n.full]=temp
  
  do.step=1
  curr.seg=2
  
  temp.Index=(1:n.full)+1
  curr.Thre=c(1,length(A.index))
  curr.Sum=temp
  
  while (do.step==1){
    # browser()
    temp.const<-lambdaT/nn*(n.Gp+1)*curr.seg
    ## Refer to equation (27) in the JOE paper.
    ## K=n.Gp+1  
    ## Forward selection
    # browser()
    temp.sum=rep(0,length(temp.Index))
    sum.ind=1
    for (r in temp.Index) {		  # For each potential threshold, do regression
      ## To find the upper and lower limit where the existing threshold is
      
      lower=max(curr.Thre[curr.Thre<r])       
      upper=curr.Thre[curr.Thre>r][1]
      
      if (Combin[lower,r]==0){
        piece1=Do.fit(y,X,X.Gp,A.index[lower],(A.index[r]-1))
        Combin[lower,r]=piece1
      }
      if (Combin[r,upper]==0){
        piece2=Do.fit(y,X,X.Gp,A.index[r],A.index[upper]-1)
        Combin[r,upper]=piece2
      }
      
      temp.sum[sum.ind]=sum(curr.Sum[-sum(curr.Thre<r)])+Combin[lower,r]+Combin[r,upper]
      sum.ind=sum.ind+1
    }
    IC=log(temp.sum)+temp.const	
    # decide which is the best
    if (min(IC)-last.mdl>0){
      do.step=0
    } else {
      last.mdl=min(IC)
      r=temp.Index[temp.sum==min(temp.sum)]
      lower=max(curr.Thre[curr.Thre<r])       
      upper=curr.Thre[curr.Thre>r][1]    
      curr.Thre=sort(c(curr.Thre,r))
      
      del.ind=sum(curr.Thre<r)
      if (del.ind==1){
        if (del.ind+1<=length(curr.Sum)){	
          curr.Sum=c(Combin[lower,r],Combin[r,upper],curr.Sum[(del.ind+1):length(curr.Sum)])
        } else {
          curr.Sum=c(Combin[lower,r],Combin[r,upper])				
        }
      } else if (del.ind==length(curr.Sum)){					
        curr.Sum=c(curr.Sum[1:(del.ind-1)],Combin[lower,r],Combin[r,upper])
      } else{
        curr.Sum=c(curr.Sum[1:(del.ind-1)],Combin[lower,r],Combin[r,upper],curr.Sum[(del.ind+1):length(curr.Sum)])
      }
      
      curr.seg=curr.seg+1
      temp.Index=temp.Index[temp.Index!=r]
    }
    
    if (curr.seg==length(A.index)-1){
      do.step=0
    }
    
    
  }
  res.ind=A.index[curr.Thre]
  res=thresh_var[A.index[curr.Thre[-c(1,length(curr.Thre))]]]
  
  beta0=matrix(0,nrow=length(res)+1,ncol=n.Gp+1)
  rss=0
  for (jj in 1:(length(res)+1)){
    beta0[jj,]=Last.fit(y,X,X.Gp,res.ind[jj],res.ind[jj+1]-1)	
    rss=rss+Do.fit(y,X,X.Gp,res.ind[jj],res.ind[jj+1]-1)	
  }
  print("IC")
  print(log(rss)+temp.const)
  
  return(list(A=res,B=beta0))
  
}

Do.fit=function(y,X,X.Gp,ll,uu){
  
  n.Gp=length(X.Gp)
  yx=X[ll:uu]
  yy<-y[ll:uu]
  
  if (length(yy)<n.Gp+1) {     # If No of obs (i.e. length(yy)) < no. parameter (i.e. n.Gp+1) 
    for (kk in 1:(length(yy)-1)){
      yx<-cbind(yx,X.Gp[[kk]][ll:uu])          
    }
  } else {
    if (n.Gp > 0) { # 检查组数是否大于0
      for (kk in 1:n.Gp){
        yx <- cbind(yx, X.Gp[[kk]][ll:uu])          
      }
    } # 结束检查
  }
  
  Mat<-as.matrix(yx)
  
  n.y=length(yy)
  temp.yx=t(Mat)%*%yy
  temp.rss=t(yy)%*%yy-t(temp.yx)%*%solve(t(Mat)%*%Mat+(1e-5)*diag(nrow(t(Mat)%*%Mat)),temp.yx)
  if (temp.rss<=0){temp.rss=1000} #penalize the case where no. of obs = no. of para, (i.e. temp.rss=0 by default)		
  if (n.y<15){temp.rss=100+1000*temp.rss}
  return(temp.rss)
  #if (n.y-ncol(Mat)>0){temp.df=n.y-ncol(Mat)} else {temp.df=1}
  #temp.sigma[r]<-log(n.Gp+1)+(n.y)/2*log(2*(pi)*(temp.rss)/temp.df)+((n.Gp+1)/2+1)*2
  
}

Last.fit=function(y,X,X.Gp,ll,uu){
  
  n.Gp=length(X.Gp)
  yx=X[ll:uu]
  yy<-y[ll:uu]
  
  if (n.Gp > 0) { # 检查组数是否大于0
    for (kk in 1:n.Gp){
      yx<-cbind(yx,X.Gp[[kk]][ll:uu])          
    }
  } # 结束检查
  
  Mat<-as.matrix(yx)
  
  n.y=length(yy)
  temp.yx=t(Mat)%*%yy
  temp.sol=solve(t(Mat)%*%Mat+(1e-5)*diag(nrow(t(Mat)%*%Mat)),temp.yx)
  
  return(temp.sol)
  
}



#####以下采用wols作每个区块的参数估计#########
Do.fit <- function(y, X, X.Gp, ll, uu){
  n.Gp <- length(X.Gp)
  yx <- X[ll:uu]
  yy <- y[ll:uu]
  
  if (n.Gp > 0){
    for (kk in 1:n.Gp){
      yx <- cbind(yx, X.Gp[[kk]][ll:uu])
    }
  }
  
  Mat <- as.matrix(yx)
  n.y <- length(yy)
  
  # --- Step 1: 初步OLS估计 ---
  temp.yx <- t(Mat) %*% yy
  beta_ols <- solve(t(Mat) %*% Mat + 1e-5*diag(ncol(Mat)), temp.yx)
  resid_ols <- yy - Mat %*% beta_ols
  
  # --- Step 2: 构造权重矩阵 ---
  w <- 1 / (resid_ols^2 + 1e-6)
  W <- diag(w)
  
  # --- Step 3: WLS 估计 ---
  temp.yx_w <- t(Mat) %*% W %*% yy
  temp.rss <- t(yy) %*% W %*% yy - t(temp.yx_w) %*% solve(t(Mat) %*% W %*% Mat + 1e-5*diag(ncol(Mat)), temp.yx_w)
  
  if (temp.rss <= 0){ temp.rss <- 1000 }
  if (n.y < 15){ temp.rss <- 100 + 1000 * temp.rss }
  
  return(temp.rss)
}

Last.fit <- function(y, X, X.Gp, ll, uu){
  n.Gp <- length(X.Gp)
  yx <- X[ll:uu]
  yy <- y[ll:uu]
  
  if (n.Gp > 0){
    for (kk in 1:n.Gp){
      yx <- cbind(yx, X.Gp[[kk]][ll:uu])
    }
  }
  
  Mat <- as.matrix(yx)
  
  # --- Step 1: 初步OLS ---
  temp.yx <- t(Mat) %*% yy
  beta_ols <- solve(t(Mat) %*% Mat + 1e-5*diag(ncol(Mat)), temp.yx)
  resid_ols <- yy - Mat %*% beta_ols
  
  # --- Step 2: 构造权重矩阵 ---
  w <- 1 / (resid_ols^2 + 1e-6)
  W <- diag(w)
  
  # --- Step 3: WLS最终估计 ---
  temp.yx_w <- t(Mat) %*% W %*% yy
  beta_wls <- solve(t(Mat) %*% W %*% Mat + 1e-5*diag(ncol(Mat)), temp.yx_w)
  
  return(beta_wls)
}
