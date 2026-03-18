# -----------------------------------------------------------
# 简化且实用的序贯 LM 检验（基于 Medeiros & Veiga 2009 的思想）
# - H0 下使用已知门限的“分段 GARCH(1,1)”来估计 h_hat
# - 使用简化的辅助回归量 v_t = [y_{t-1}, h_{t-1} * s_t, y_{t-1}^2 * s_t]
# - 计算 LM 统计量：LM = T * (SSR0 - SSR1) / SSR0
# - 提供稳健版本 LMR（基于 Wooldridge / Lundbergh & Terasvirta）
# -----------------------------------------------------------


# -----------------------------------------------------------
# 函数：拟合 H0 下的“分段 GARCH(1,1)”模型
# 输入： y —— 去均值的收益率序列
#       cvec —— 门限向量（已知 H 个门限）
# 输出： par（每个 regime 的参数），h_hat（估计方差）
# -----------------------------------------------------------

fit_segmented_garch <- function(y, cvec, tol = 1e-8, maxit = 5000){
  Tn <- length(y)
  
  # s_t = y_{t-1}（论文中常用的过渡变量）
  ylag <- c(NA, y[-Tn])
  
  H <- length(cvec)           # 门限个数
  nreg <- H + 1               # regime 个数 = H+1
  
  # 根据 y_{t-1} 判断属于哪个 regime
  regime_id <- function(ytm1, cvec){
    if(is.na(ytm1)) return(1)
    return(sum(ytm1 > cvec) + 1)
  }
  regids <- sapply(ylag, regime_id, cvec = cvec)
  
  # 每个 regime 的参数（alpha, beta, lambda）
  # 初始值设得保守一些
  par_init <- rep(c(1e-6, 0.90, 0.05), nreg)
  
  # 分段 GARCH 的 QML 负对数似然
  negloglik <- function(par){
    pars <- matrix(par, ncol = 3, byrow = TRUE)
    alpha <- pars[,1]
    beta  <- pars[,2]
    lambda <- pars[,3]
    
    h <- numeric(Tn)
    h[1] <- var(y, na.rm=TRUE)
    
    for(t in 2:Tn){
      rid <- regids[t]
      h[t] <- alpha[rid] + beta[rid]*h[t-1] + lambda[rid]*y[t-1]^2
      if(h[t] <= 0) h[t] <- 1e-8
    }
    
    ll <- -0.5 * (log(h) + y^2 / h)
    nll <- -sum(ll, na.rm=TRUE)
    
    # 参数不可行时加大惩罚项
    if(any(alpha <= 0) || any(beta < 0) || any(lambda < 0))
      nll <- nll + 1e10
    if(!is.finite(nll)) nll <- 1e12
    
    return(nll)
  }
  
  # 参数边界
  lower <- rep(c(tol, 0, 0), nreg)
  upper <- rep(c(Inf, 0.9999, Inf), nreg)
  
  # 使用 nlminb 进行 QML 优化
  opt <- nlminb(start=par_init, objective=negloglik,
                lower=lower, upper=upper,
                control=list(eval.max=5000, iter.max=maxit))
  
  pars_est <- matrix(opt$par, ncol=3, byrow=TRUE)
  
  # 使用估计参数计算 h_hat
  alpha <- pars_est[,1]; beta <- pars_est[,2]; lambda <- pars_est[,3]
  h_hat <- numeric(Tn)
  h_hat[1] <- var(y, na.rm=TRUE)
  
  for(t in 2:Tn){
    rid <- regids[t]
    h_hat[t] <- alpha[rid] + beta[rid]*h_hat[t-1] + lambda[rid]*y[t-1]^2
    if(h_hat[t] <= 0) h_hat[t] <- 1e-8
  }
  
  return(list(pars = pars_est, h_hat = h_hat, opt = opt, regids = regids))
}



# -----------------------------------------------------------
# 函数：一次 LM 检验（简化版本）
# 输入： y —— 收益序列
#       cvec —— 当前 H0 下的门限向量
# 输出： LM, LMR 等
# -----------------------------------------------------------

LM_test_once_simplified <- function(y, cvec, robust = TRUE, return_regression = FALSE){
  Tn <- length(y)
  
  # H0：拟合分段 GARCH 得到 h_hat
  seg <- fit_segmented_garch(y, cvec)
  h0 <- seg$h_hat
  
  # u_t = y_t^2 / h0_t - 1
  ut <- y^2 / h0 - 1
  
  # 构造滞后一期变量
  ut1  <- ut[-1]
  ylag <- y[-Tn]
  hlag <- h0[-Tn]
  st <- ylag      # s_t = y_{t-1}
  
  # 构造简化的辅助回归量 v_t = [y_{t-1}, h_{t-1} s_t, y_{t-1}^2 s_t]
  v1 <- ylag
  v2 <- hlag * st
  v3 <- (ylag^2) * st
  
  Xaux <- cbind(v1, v2, v3)
  df <- data.frame(ut1 = ut1, v1 = v1, v2 = v2, v3 = v3)
  
  # 回归 ut1 ~ Xaux
  reg_full <- lm(ut1 ~ v1 + v2 + v3, data=df)
  SSR1 <- sum(reg_full$residuals^2)
  SSR0 <- sum(ut1^2)
  
  LM <- length(ut1) * (SSR0 - SSR1) / SSR0
  pval_LM <- 1 - pchisq(LM, df=3)
  
  # F 统计量（可选）
  k <- 3
  Fstat <- (SSR0 - SSR1) / k / (SSR1 / (length(ut1)-k-1))
  pval_F <- 1 - pf(Fstat, k, length(ut1)-k-1)
  
  out <- list(LM = LM, pvalue_LM = pval_LM,
              F = Fstat, pvalue_F = pval_F,
              seg = seg, reg_full = reg_full)
  
  # -----------------------------------------------------------
  # 稳健 LMR（论文中推荐）
  # 步骤：
  # 1. 回归 u_t 对 z（这里用的是与 v 相同的）
  # 2. 得到残差 rhat
  # 3. 再回归 1 对 (y^2/h0)^{-1} * rhat
  # -----------------------------------------------------------
  
  if(robust){
    reg_u_on_z <- lm(ut1 ~ v1 + v2 + v3, data=df)
    rhat <- reg_u_on_z$residuals
    
    denom <- y[-1]^2 / h0[-1]
    denom[denom == 0] <- 1e-8
    
    z_for_rob <- (1 / denom) * rhat
    
    reg_rob <- lm(rep(1, length(z_for_rob)) ~ z_for_rob)
    SSR_rob <- sum(reg_rob$residuals^2)
    
    LMR <- length(z_for_rob) - SSR_rob
    pval_LMR <- 1 - pchisq(LMR, df=3)
    
    out$LMR <- LMR
    out$pvalue_LMR <- pval_LMR
  }
  
  if(return_regression) out$df <- df
  return(out)
}



# -----------------------------------------------------------
# 函数：序贯 LM 检验 —— 网格搜索门限
# 输入： y —— 收益率序列
#       maxH —— 最大可检测门限数
#       alpha —— 初始显著性水平（每步会减半）
#       grid_points —— 网格数量，用于候选门限
# 输出： 门限个数 H 及其位置
# -----------------------------------------------------------

# ---------- 修正版：明确返回门限数与 regime 数，
#并改进信息提示,在每一步排除已接受或过近的候选阈值，避免重复接受同一 c ----------

determine_regimes_grid <- function(y, maxH = 4, alpha = 0.05,
                                   grid_points = 50,
                                   min_pct = 0.05,
                                   max_pct = 0.95,
                                   min_dist = 1e-6,   # 与已接受阈值的最小距离阈值
                                   verbose = TRUE){
  
  H <- 0
  found_c <- c()
  results <- list()
  current_alpha <- alpha
  
  repeat{
    if(verbose) cat(sprintf("\n=== 进行第 %d 个门限的检验 (显著性水平=%.4f) ===\n",
                            H+1, current_alpha))
    
    # 在分位点上构造候选门限（去重）
    probs <- seq(min_pct, max_pct, length.out = grid_points)
    cand_grid <- unique(as.numeric(quantile(y, probs = probs, na.rm = TRUE)))
    
    # 排除与已接受阈值过近的候选值
    if(length(found_c) > 0){
      keep_idx <- sapply(cand_grid, function(cand){
        min(abs(cand - found_c)) > min_dist
      })
      cand_grid <- cand_grid[keep_idx]
    }
    
    # 如果没有候选点了，停止
    if(length(cand_grid) == 0){
      if(verbose) cat("候选阈值集合空（已无可选新阈或 min_dist 过大），序贯检验结束。\n")
      break
    }
    
    best_p <- 1
    best_out <- NULL
    best_c <- NA
    
    for(cand in cand_grid){
      cvec_try <- sort(c(found_c, cand))
      out <- tryCatch(
        LM_test_once_simplified(y, cvec_try, robust=FALSE),
        error = function(e) list(pvalue_LMR = 1, pvalue_LM = 1)
      )
      p_try <- if(!is.null(out$pvalue_LMR)) out$pvalue_LMR else out$pvalue_LM
      if(is.na(p_try)) p_try <- 1
      if(p_try < best_p){
        best_p <- p_try
        best_out <- out
        best_c <- cand
      }
    }
    
    if(verbose) cat("当前最佳候选门限 c =", signif(best_c,6), "对应 p-value =", signif(best_p,6), "\n")
    
    # 如果最佳候选已经非常接近已接受阈（理论上不会，但以防数值问题），则停止
    if(length(found_c) > 0 && !is.na(best_c) && min(abs(best_c - found_c)) <= min_dist){
      if(verbose) cat("最佳候选与已有阈值距离过近，停止以避免重复选择。\n")
      break
    }
    
    # 判断是否接受新门限
    if(!is.na(best_c) && best_p < current_alpha){
      H <- H + 1
      found_c <- sort(c(found_c, best_c))
      results[[length(results)+1]] <- list(c = best_c, p = best_p, out = best_out)
      
      if(verbose) cat(sprintf("接受门限：%g 。目前已接受门限数 = %d， 相应 regime 数 = %d\n",
                              best_c, H, H+1))
      
      # 如果已达到允许的最大门限数，则停止（此时已接受 maxH 个门限）
      if(H >= maxH){
        if(verbose) cat(sprintf("已达到设置的最大门限数 maxH = %d，算法停止。\n", maxH))
        break
      }
      
      # 更新显著性水平（paper 建议类似做法，例如每步减半）
      current_alpha <- current_alpha / 2
      
    }else{
      if(verbose) cat("无显著候选门限，序贯检验结束。\n")
      break
    }
  }
  
  return(list(num_thresholds = H,
              num_regimes = H + 1,
              thresholds = found_c,
              trace = results))
}




# -------------------------------
# 使用示例（假设 y 是你的收益率序列）：
# ------------------ 使用示例：重复100次进行门限个数判别 ------------------

set.seed(123)

nrep <- 50        # 重复次数
H_results <- numeric(nrep)   # 存放每次识别的门限数

# 参数（根据你自己的设定）
nn      <- 3000
rho0=list(seq1=c(6e-5,1.1),seq2=c(1e-5,0.45),seq3=c(2e-5,0.55))
theta0=c(-0.002,0.002)     
sigma0  <- 1
lag.d   <- 1

for(rep in 1:nrep){
  
  # -------- 生成数据（你的函数） --------
  y <- simulate_two_regime_data(
    n     = nn,
    rept0 = 1,
    rho   = rho0,
    theta = theta0,
    sigma0= sigma0,
    lag.d = lag.d,
    dist  = "norm"
  )
  y=y$r
  # -------- 调用序贯 LM 检验确定门限数 --------
  out <- determine_regimes_grid(y,
                                maxH = 3,     # 允许最多找到3个门限
                                alpha = 0.05,
                                grid_points = 80,
                                verbose = FALSE)
  
  H_results[rep] <- out$num_thresholds
  
  cat("完成第", rep, "次；识别门限数 H =", out$num_thresholds, "\n")
}


# -------- 统计 100 次频数 --------
tab <- table(H_results)
print(tab)

cat("\n========== 结果汇总 ==========\n")
cat("识别 H = 0 的次数：", tab["0"], "\n")
cat("识别 H = 1 的次数：", tab["1"], "\n")
cat("识别 H = 2 的次数：", tab["2"], "\n")
cat("识别 H = 3 的次数：", tab["3"], "\n")

