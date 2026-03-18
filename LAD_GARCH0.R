##################initial value for y_{t-p} and h_{t-q} is 1
LAD_GARCH0<-function(y,initial){
  ##dependent variable
  n<-length(y)
  ##independent variable
  h<-c()###independent variable
  
  fr<-function(theta.hat){
    h[1]<- theta.hat[1]/(1-theta.hat[2]-theta.hat[3])
    for (i in 2:n){
      h[i]<-theta.hat[1]+theta.hat[2]*y[i-1]^2+theta.hat[3]*h[i-1]
    }
    mean(abs(log(y^2)-log(h)))
  }
  ui <- rbind(diag(1,3),c(0,rep(-1,2)))
  ci <- c(rep(0,3),-1)
  theta.hat <- constrOptim(initial,fr,ui=ui,ci=ci,method = "Nelder-Mead")$par
  
  h[1]<- theta.hat[1]/(1-theta.hat[2]-theta.hat[3])
  for (i in 2:n){
    h[i]<-theta.hat[1]+theta.hat[2]*y[i-1]^2+theta.hat[3]*h[i-1]
  }
  resid <- y/sqrt(h)
  return(result = list(theta.hat = theta.hat, hupdata_garch = h, resid = resid))
}

