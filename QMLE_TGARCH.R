tgarch_qmle <- function(y, thresholds, p = 1, q = 1, init_params = NULL,
                                    use_log_transform = TRUE, verbose = TRUE,
                                    nstarts = 5, global_maxeval = 1500) {
  # 依赖包
  if (!requireNamespace("nloptr", quietly = TRUE)) stop("请先安装包：nloptr")
  library(nloptr)
  
  T <- length(y)
  K <- length(thresholds)
  all_thresholds <- c(-Inf, thresholds, Inf)
  n_regime_params <- 1 + p + q
  n_params <- (K+1) * n_regime_params
  
  regime_index <- function(ytlag) findInterval(ytlag, vec = all_thresholds, rightmost.closed = FALSE)
  
  # 如果没有提供初始值，构造一组候选初始值（多起点）
  build_initial_candidates <- function() {
    # 基于每个区制的经验初始化（与之前类似）
    base_init <- numeric(n_params)
    counts <- integer(K+1)
    for (t in seq(2, T)) counts[regime_index(y[t-1])] <- counts[regime_index(y[t-1])] + 1
    for (k in 1:(K+1)) {
      inds <- which(sapply(2:T, function(tt) regime_index(y[tt-1])) == k)
      if (length(inds) < 10) {
        v <- var(y, na.rm = TRUE); beta_init <- 0.85; alpha_init <- 0.10
      } else {
        v <- var(y[inds], na.rm = TRUE)
        acf1 <- try(acf(y[inds]^2, plot = FALSE)$acf[2], silent = TRUE)
        beta_init <- if (!inherits(acf1, "try-error") && !is.na(acf1)) min(0.98, max(0.4, acf1)) else 0.85
        alpha_init <- max(0.01, 1 - beta_init) / (p + 1e-6)
      }
      omega_init <- max(1e-8, v * (1 - beta_init - alpha_init * p))
      start <- (k-1)*n_regime_params + 1
      base_init[start] <- omega_init
      if (p>0) base_init[(start+1):(start+p)] <- rep(alpha_init, p)
      if (q>0) base_init[(start+1+p):(start+p+q)] <- rep(beta_init, q)
    }
    
    # 生成若干初始候选
    candidates <- list()
    # 候选 1: 基础
    candidates[[1]] <- base_init
    # 候选 2: 全部参数乘以 0.5（更小）
    candidates[[2]] <- pmax(1e-8, base_init * 0.5)
    # 候选 3: 全部参数乘以 2（更大）
    candidates[[3]] <- base_init * 2
    # 候选 4..nstarts: 对于每个区制尝试“高 alpha，低 beta”的组合（针对爆炸区制）
    idxc <- 4
    for (replic in 1:(nstarts-3)) {
      cand <- base_init
      for (k in 1:(K+1)) {
        start <- (k-1)*n_regime_params + 1
        # 随机抖动并尝试高 alpha 值
        cand[start] <- cand[start] # omega 保持
        if (p>0) cand[(start+1):(start+p)] <- pmax(1e-8, cand[(start+1):(start+p)] * runif(1, 0.5, 3.0))
        if (q>0) cand[(start+1+p):(start+p+q)] <- pmax(1e-8, cand[(start+1+p):(start+p+q)] * runif(1, 0.2, 1.2))
      }
      candidates[[idxc]] <- cand
      idxc <- idxc + 1
    }
    return(candidates)
  }
  
  candidates <- build_initial_candidates()
  if (verbose) {
    cat("生成", length(candidates), "个初始候选用于多起点优化。\n")
  }
  
  # 参数映射：raw -> positive (exp) 或 raw 不变
  pack <- function(raw) if (use_log_transform) exp(raw) else raw
  unpack <- function(params) if (use_log_transform) log(params) else params
  
  # 强化的负对数似然：若遇到数值病态，直接返回大惩罚
  negloglik_from_raw <- function(raw_params) {
    params <- pack(raw_params)
    regimes <- vector("list", K+1)
    for (k in 1:(K+1)) {
      start <- (k-1)*n_regime_params + 1
      end <- k*n_regime_params
      regimes[[k]] <- params[start:end]
    }
    
    # 初始化
    sigma2 <- rep(var(y, na.rm = TRUE), T)
    ll <- numeric(T)
    eps <- 1e-12
    big_penalty <- 1e18
    start_t <- max(1, max(p, q) + 1)
    
    # 若任何参数非有限（Inf/NaN），直接惩罚
    if (any(!is.finite(params)) || any(params <= 0)) return(big_penalty)
    
    for (t in seq(start_t, T)) {
      idx <- regime_index(y[t-1])
      pars <- regimes[[idx]]
      omega <- pars[1]
      alpha <- if (p > 0) pars[2:(1+p)] else numeric(0)
      beta  <- if (q > 0) pars[(2+p):(1+p+q)] else numeric(0)
      
      arch_term <- 0
      if (p > 0) {
        lags <- (t-1):(t-p)
        arch_vals <- y[lags]^2
        arch_term <- sum(alpha * arch_vals, na.rm = TRUE)
      }
      garch_term <- 0
      if (q > 0) {
        lags <- (t-1):(t-q)
        garch_term <- sum(beta * sigma2[lags], na.rm = TRUE)
      }
      
      candidate <- omega + arch_term + garch_term
      
      # 若 candidate 非有限或小于等于 0，返回大惩罚（避免用 eps 代替，使优化器能避开该区域）
      if (!is.finite(candidate) || candidate <= 0) return(big_penalty)
      # 若方差非常巨大，视为数值病态，也惩罚
      if (candidate > 1e12) return(big_penalty)
      
      sigma2[t] <- candidate
      ll[t] <- -0.5 * (log(2*pi) + log(sigma2[t]) + (y[t]^2)/sigma2[t])
    }
    
    nll <- -sum(ll[start_t:T], na.rm = TRUE)
    return(nll)
  }
  
  best_res <- list(value = Inf)
  # 多起点循环：对每个候选先做 nloptr 粗搜，再做 optim 精细化
  for (i in seq_along(candidates)) {
    init <- candidates[[i]]
    raw_init <- if (use_log_transform) log(init) else init
    
    if (verbose) cat("起点", i, "开始全局粗搜索...\n")
    
    # 全局粗搜索（多评估次数）
    global_try <- try(
      nloptr(x0 = raw_init,
             eval_f = function(x) negloglik_from_raw(x),
             opts = list(algorithm = "NLOPT_LN_SBPLX", maxeval = global_maxeval, xtol_rel = 1e-6)),
      silent = TRUE
    )
    
    if (!inherits(global_try, "try-error") && !is.null(global_try$solution)) {
      start_local <- global_try$solution
    } else {
      start_local <- raw_init
    }
    
    # 局部精化（BFGS）
    local_try <- try(
      optim(par = start_local, fn = function(x) negloglik_from_raw(x),
            method = "BFGS", control = list(maxit = 2000, reltol = 1e-8)),
      silent = TRUE
    )
    
    if (inherits(local_try, "try-error")) next
    
    if (local_try$value < best_res$value) {
      best_res <- local_try
      best_res$init_index <- i
    }
    if (verbose) cat("起点", i, "完成，当前最优负似然：", best_res$value, "\n")
  }
  
  if (is.infinite(best_res$value)) stop("所有起点均失败，请检查模型/数据或增加起点/调整惩罚策略。")
  
  final_raw <- best_res$par
  final_params <- pack(final_raw)
  est_matrix <- matrix(final_params, nrow = K+1, byrow = TRUE)
  colnames(est_matrix) <- c("omega", if (p>0) paste0("alpha",1:p) else NULL, if (q>0) paste0("beta",1:q) else NULL)
  rownames(est_matrix) <- paste0("Regime", 1:(K+1))
  
  counts <- integer(K+1)
  for (t in seq(2, T)) counts[regime_index(y[t-1])] <- counts[regime_index(y[t-1])] + 1
  
  return(list(est = est_matrix, value = best_res$value, convergence = best_res$convergence,
              loglik = -best_res$value, counts = counts, init_index = best_res$init_index,
              final_raw = final_raw))
}
