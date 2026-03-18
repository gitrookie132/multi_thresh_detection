# Estimation algorithm: LASSO for TAR model
####
LADLASSO_correct=function(y,lag.d){
  ### Reg.Var: data object from SimTAR, kMax: maximum allowed threshold, M.lag: maximum AR lag, lag.d: threshold lag, 
  ### int: use of intercept (0/1); gap0: delete gap0 neighorhood around each newly found threshold to further speed up; lambdaT:penalty constant for IC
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
  beta.lad=MTE::LADlasso(X,y,beta.ini= beta.or,lambda=0.01,adaptive = F,intercept=F)
  pos.A.index=which(beta.lad$beta!=0)

  
  ######################  ?ڶ?????ǰѡ???㷨?????޹��ƣ?
  nn=length(y)
  
  ## Location of Threshold
  if (pos.A.index[1]==1){
    A.index=c(pos.A.index,nn)
  } else {
    A.index=c(1,pos.A.index,nn)
    if (A.index[2]-A.index[1]<2){
      A.index=A.index[-2]
    }
  }
  # remove close indexs
  #A.index[-which(A.index[2:length(A.index)]-A.index[1:(length(A.index)-1)]<5)]
  A.index = A.index[!(A.index[2:length(A.index)]-A.index[1:(length(A.index)-1)]<2)]
  
  # Big matrix that stores the temp.rss for all combination of pieces
  n.full=length(A.index)-2
  full.index=1:n.full
  temp.sigma=rep(0,n.full)
  Combin=matrix(0,n.full+2,n.full+2)
  
  # BIC for the First Big piece
  temp=Do.fit(y,1,nn)
  #last.bic2=log(temp)+lambdaT/nn*(n.Gp+1)
  #last.bic2=log(temp) + log(nn)/nn# BIC2 
  last.bic2=temp + log(nn)*2# BIC2 
  Combin[1,n.full+2]=temp
  
  do.step=1
  curr.seg=2
  
  temp.Index=(1:n.full)+1
  curr.Thre=c(1,length(A.index))
  curr.Sum=temp
  
  
  while (do.step==1){
    temp.const<-log(nn)*(curr.seg)*2
    #temp.const<-log(nn)/nn*2*(curr.seg)
    
    ## Forward selection
    temp.sum=rep(0,length(temp.Index))
    
    sum.ind=1
    for (r in temp.Index) {		  # For each potential threshold, do regression
      ## To find the upper and lower limit where the existing threshold is
      #r=3
      lower=max(curr.Thre[curr.Thre<r])       
      upper=curr.Thre[curr.Thre>r][1]
      
      if (Combin[lower,r]==0){
        piece1<-Do.fit(y,A.index[lower],(A.index[r]-1))
        Combin[lower,r]<- piece1
      }
      if (Combin[r,upper]==0){
        piece2<-Do.fit(y,A.index[r],A.index[upper]-1)
        Combin[r,upper]<-piece2
      }
      
      temp.sum[sum.ind]=sum(curr.Sum[-sum(curr.Thre<r)])+Combin[lower,r]+Combin[r,upper]
      sum.ind=sum.ind+1
    }
    #IC=log(temp.sum)+temp.const	
    IC=temp.sum + temp.const
    # decide which is the best
    
    if (min(IC)>last.bic2){
      do.step=0
    } else {
      last.bic2=min(IC)
      r=temp.Index[temp.sum==min(temp.sum)][1]
      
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
  res=X_thres[A.index[curr.Thre[-c(1,length(curr.Thre))]]]
  
  sigma0=rep(0,length(res)+1)
  beta0=rep(0,length(res)+1)
  rss=0
  ES_i2=rep(0,length(sigma0))
  s_i2=rep(0,length(sigma0))
  
  if (length(res)==0){
    ES_i2[1]=Last.fit_correct(y,res.ind[1],res.ind[2])[[1]]
    s_i2[1]=Last.fit_correct(y,res.ind[1],res.ind[2])[[2]]
  } else{
    for (jj in 1:length(res)){
      ES_i2[jj]=Last.fit_correct(y,res.ind[jj],res.ind[jj+1]-1)[[1]]
      s_i2[jj]=Last.fit_correct(y,res.ind[jj],res.ind[jj+1]-1)[[2]]
    }
    ES_i2[length(res)+1]=Last.fit_correct(y,res.ind[length(res)+1],res.ind[length(res)+2])[[1]]
    s_i2[length(res)+1]=Last.fit_correct(y,res.ind[length(res)+1],res.ind[length(res)+2])[[2]]
  }
  
  
  C_0=mean(y.original2)/(sum(ES_i2)/nn)
  for (k in 1:length(sigma0)){
    sigma0[k]=sqrt(s_i2[k]*C_0)
  }
  

  return(list(A=res,B=length(res),C=sigma0))
  
}


############## ??ǰѡ???͵????㷨???躯??
Do.fit=function(y,ll,uu){
  yy<-y[ll:uu]
  temp.rss=sum(abs(yy-median(yy)))
  return(temp.rss)
}

Last.fit_correct=function(y,ll,uu){
  logy_i<-y[ll:uu] # fat tail
  y.abs=exp(logy_i)
  s_i2=exp(median(logy_i))
  S_i2=s_i2*(uu-ll+1)
  return(list(S_i2,s_i2))
}








