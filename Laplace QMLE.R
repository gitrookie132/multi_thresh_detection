
tgarch_qmle_laplace <- function(y, thresholds, p = 1, q = 1, init_params = NULL,
                                         use_log_transform = TRUE, verbose = TRUE,
                                         nstarts = 5, global_maxeval = 800) {
  # 依赖包检查
  if (!requireNamespace("nloptr", quietly = TRUE)) stop("请先安装包：nloptr")
  library(nloptr)
  
  T <- length(y)
  K <- length(thresholds)
  # 包含 -Inf 与 Inf 的门限向量，用于区制划分
  all_thresholds <- c(-Inf, thresholds, Inf)
  
  # 每个区制参数个数：omega + p 个 alpha + q 个 beta
  n_regime_params <- 1 + p + q
  n_params <- (K+1) * n_regime_params
  
  # 判断 t-1 的值属于哪个区制
  regime_index <- function(ytlag) findInterval(ytlag, vec = all_thresholds, rightmost.closed = FALSE)
  
  # -----------------------
  # 构造一组初始化候选（多起点）
  # -----------------------
  build_initial_candidates <- function() {
    base_init <- numeric(n_params)
    counts <- integer(K+1)
    for (t in seq(2, T)) counts[regime_index(y[t-1])] <- counts[regime_index(y[t-1])] + 1
    
    for (k in 1:(K+1)) {
      inds <- which(sapply(2:T, function(tt) regime_index(y[tt-1])) == k)
      if (length(inds) < 10) {
        v <- var(y, na.rm = TRUE)
        beta_init <- 0.85
        alpha_init <- 0.10
      } else {
        v <- var(y[inds], na.rm = TRUE)
        # 简单以平方收益自相关作为 beta 的启发式估计
        acf1 <- try(acf(y[inds]^2, plot = FALSE)$acf[2], silent = TRUE)
        beta_init <- if (!inherits(acf1, "try-error") && !is.na(acf1)) min(0.98, max(0.4, acf1)) else 0.85
        alpha_init <- max(0.01, 1 - beta_init) / (p + 1e-6)
      }
      omega_init <- max(1e-8, v * (1 - beta_init - alpha_init * p))
      start <- (k-1)*n_regime_params + 1
      base_init[start] <- omega_init
      if (p > 0) base_init[(start+1):(start+p)] <- rep(alpha_init, p)
      if (q > 0) base_init[(start+1+p):(start+p+q)] <- rep(beta_init, q)
    }
    
    candidates <- list()
    candidates[[1]] <- base_init
    candidates[[2]] <- pmax(1e-8, base_init * 0.5)
    candidates[[3]] <- base_init * 2
    # 其余起点：对参数做随机放大/缩小，包含高 alpha 的情形
    idxc <- 4
    for (replic in 1:(nstarts-3)) {
      cand <- base_init
      for (k in 1:(K+1)) {
        start <- (k-1)*n_regime_params + 1
        if (p > 0) cand[(start+1):(start+p)] <- pmax(1e-8, cand[(start+1):(start+p)] * runif(1, 0.5, 3.0))
        if (q > 0) cand[(start+1+p):(start+p+q)] <- pmax(1e-8, cand[(start+1+p):(start+p+q)] * runif(1, 0.2, 1.2))
      }
      candidates[[idxc]] <- cand
      idxc <- idxc + 1
    }
    return(list(candidates = candidates, counts = counts))
  }
  
  tmp <- build_initial_candidates()
  candidates <- tmp$candidates
  counts <- tmp$counts
  if (verbose) {
    cat("生成", length(candidates), "个初始候选用于多起点优化；各区制样本量：\n")
    print(counts)
  }
  
  # -----------------------
  # 参数变换工具：raw <-> positive（使用 exp 映射）
  # -----------------------
  pack <- function(raw) if (use_log_transform) exp(raw) else raw
  unpack <- function(params) if (use_log_transform) log(params) else params
  
  # -----------------------
  # Laplace 负对数似然（对 raw 参数）
  # 采用 Laplace 概率密度： f(eps) = (1/(sqrt(2) σ)) exp(-sqrt(2) |eps| / σ)
  # 对数密度（取负号以供最小化）: -( -log(sqrt(2)) - log σ - sqrt(2)|eps|/σ ) = log(sqrt(2)) + log σ + sqrt(2)|eps|/σ
  # 但函数内部我们实现的是返回用于 optim 的目标（越小越好）
  # 我们对病态数值采取“强惩罚”（直接返回很大的数）。
  # -----------------------
  negloglik_from_raw <- function(raw_params) {
    params <- pack(raw_params)
    # 若 params 非有限或非正，直接惩罚
    if (any(!is.finite(params)) || any(params <= 0)) return(1e18)
    
    # 拆分参数到各区制
    regimes <- vector("list", K+1)
    for (k in 1:(K+1)) {
      start <- (k-1)*n_regime_params + 1
      end <- k*n_regime_params
      regimes[[k]] <- params[start:end]
    }
    
    # sigma^2 初始值（全样本方差）
    sigma2 <- rep(var(y, na.rm = TRUE), T)
    ll <- numeric(T)
    sqrt2 <- sqrt(2)
    const_log <- 0.5 * log(2)
    big_penalty <- 1e18
    start_t <- max(1, max(p, q) + 1)
    
    for (t in seq(start_t, T)) {
      idx <- regime_index(y[t-1])
      pars <- regimes[[idx]]
      omega <- pars[1]
      alpha <- if (p > 0) pars[2:(1+p)] else numeric(0)
      beta  <- if (q > 0) pars[(2+p):(1+p+q)] else numeric(0)
      
      # 计算 ARCH 项（基于 y^2）
      arch_term <- 0
      if (p > 0) {
        lags <- (t-1):(t-p)
        arch_vals <- y[lags]^2
        arch_term <- sum(alpha * arch_vals, na.rm = TRUE)
      }
      
      # 计算 GARCH 项（基于滞后 sigma2）
      garch_term <- 0
      if (q > 0) {
        lags <- (t-1):(t-q)
        garch_term <- sum(beta * sigma2[lags], na.rm = TRUE)
      }
      
      candidate <- omega + arch_term + garch_term
      
      # 若出现数值异常（非正、非有限或过大），直接返回大惩罚，避免优化器在病态区游荡
      if (!is.finite(candidate) || candidate <= 0) return(big_penalty)
      if (candidate > 1e12) return(big_penalty)
      
      sigma2[t] <- candidate
      sigma_t <- sqrt(sigma2[t])
      eps_t <- y[t]  # 均值已剔除，Laplace 的位置参数 0
      # Laplace log-density（取负号最小化）
      ll[t] <- const_log + log(sigma_t) + sqrt2 * abs(eps_t) / sigma_t
    }
    
    # 若 start_t>1，前面几项亦按初始化 sigma2 计算（保证没有 NA）
    if (start_t > 1) {
      for (t in 1:(start_t-1)) {
        if (!is.finite(sigma2[t]) || sigma2[t] <= 0) return(big_penalty)
        sigma_t <- sqrt(sigma2[t])
        eps_t <- y[t]
        ll[t] <- const_log + log(sigma_t) + sqrt2 * abs(eps_t) / sigma_t
      }
    }
    
    nll <- sum(ll[start_t:T], na.rm = TRUE)
    return(nll)
  }
  
  # -----------------------
  # 多起点优化：对每个初始化候选做全局粗搜（nloptr）再局部精化（optim）
  # -----------------------
  best_res <- list(value = Inf)
  for (i in seq_along(candidates)) {
    init <- candidates[[i]]
    raw_init <- if (use_log_transform) log(init) else init
    
    if (verbose) cat("起点", i, "：开始全局粗搜索...\n")
    
    global_try <- try(
      nloptr(x0 = raw_init,
             eval_f = function(x) negloglik_from_raw(x),
             opts = list(algorithm = "NLOPT_LN_SBPLX", maxeval = global_maxeval, xtol_rel = 1e-6)),
      silent = TRUE
    )
    
    if (!inherits(global_try, "try-error") && !is.null(global_try$solution)) start_local <- global_try$solution else start_local <- raw_init
    
    local_try <- try(
      optim(par = start_local, fn = function(x) negloglik_from_raw(x),
            method = "BFGS", control = list(maxit = 2000, reltol = 1e-8)),
      silent = TRUE
    )
    
    if (inherits(local_try, "try-error")) next
    
    if (local_try$value < best_res$value) {
      best_res <- local_try
      best_res$init_index <- i
      if (verbose) cat("当前最优来自起点", i, " 负似然 =", best_res$value, "\n")
    }
  }
  
  if (is.infinite(best_res$value)) stop("所有起点优化失败：请检查数据或增加初始候选/调整惩罚策略。")
  
  final_raw <- best_res$par
  final_params <- pack(final_raw)
  est_matrix <- matrix(final_params, nrow = K+1, byrow = TRUE)
  colnames(est_matrix) <- c("omega", if (p>0) paste0("alpha",1:p) else NULL, if (q>0) paste0("beta",1:q) else NULL)
  rownames(est_matrix) <- paste0("Regime", 1:(K+1))
  
  # 统计每个区制样本数（诊断用）
  counts_final <- integer(K+1)
  for (t in seq(2, T)) counts_final[regime_index(y[t-1])] <- counts_final[regime_index(y[t-1])] + 1
  
  return(list(
    est = est_matrix,
    value = best_res$value,
    convergence = best_res$convergence,
    loglik = -best_res$value,   # 返回对数似然（Laplace）
    counts = counts_final,
    init_candidates = candidates,
    final_raw = final_raw,
    init_index = best_res$init_index
  ))
}
