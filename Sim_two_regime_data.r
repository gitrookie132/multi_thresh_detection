######
## Simulation of Two-Regime GARCH Process
######

# 加载所需的包
library(tseries)
library(fGarch)
library(VGAM)

# 模拟两个区制的数据
simulate_two_regime_data <- function(n, rept0,
                                     rho = list(seq1 = c(1, 0.6), seq2 = c(0.1, 0.1)),
                                     theta = c(0),
                                     sigma0 = 1,
                                     lag.d = 1,
                                     plot_each = 10,
                                     dist = "norm",          # 分布类型："norm","t", "skewt", "laplace"
                                     dist_params = list()) { # 分布参数
  n.seg = length(rho)
  if ((length(theta) + 1) != n.seg) {
    stop("Number of segments must be 1 + number of thresholds")
  }
  burnin = 100
  
  # 生成扰动项
  if (dist == "norm") {
    epsilon = matrix(rnorm((n + burnin) * rept0), ncol = rept0) * sigma0
    
  } else if (dist == "t") {
    # 标准化 t 分布：除以 sqrt(df / (df - 2)) 使 Var=1
    df = ifelse(is.null(dist_params$df), 4, dist_params$df)
    raw_t = rt((n + burnin) * rept0, df = df)
    epsilon = matrix(raw_t / sqrt(df / (df - 2)), ncol = rept0) * sigma0
    
  } else if (dist == "skewt") {
    if (!requireNamespace("fGarch", quietly = TRUE)) {
      stop("请安装 fGarch 包：install.packages('fGarch')")
    }
    df = ifelse(is.null(dist_params$df), 4, dist_params$df)
    gamma = ifelse(is.null(dist_params$gamma), 0.5, dist_params$gamma)
    # fGarch::rsstd 生成的是标准化的 skew-t（Var=1），所以不用再调整
    epsilon = matrix(fGarch::rsstd((n + burnin) * rept0, nu = df, xi = gamma),
                     ncol = rept0) * sigma0
    
  } else if (dist == "laplace") {
    if (!requireNamespace("VGAM", quietly = TRUE)) {
      stop("请安装 VGAM 包：install.packages('VGAM')")
    }
    mu = ifelse(is.null(dist_params$mu), 0, dist_params$mu)
    b = 1 / sqrt(2)  # 使 Var=1 的标准化拉普拉斯尺度参数
    epsilon = matrix(VGAM::rlaplace((n + burnin) * rept0, location = mu, scale = b),
                     ncol = rept0) * sigma0
    
  } else {
    stop("Unsupported distribution type. Use 'norm', 't', 'skewt', or 'laplace'.")
  }
  
  
  r = matrix(0, nrow = n + burnin, ncol = rept0)
  sigma2 = matrix(0, nrow = n + burnin, ncol = rept0)
  
  len.rho = rep(0, n.seg)
  for (i in 1:n.seg) {
    len.rho[i] = length(rho[[i]]) - 1
  }
  temp.max = max(len.rho)
  
  r[1:temp.max, ] = sqrt(abs(rho[[1]][1] / (1 - rho[[1]][2])))
  sigma2[1:temp.max, ] = abs(rho[[1]][1] / (1 - rho[[1]][2]))
  
  regime_colors <- c("red", "blue", "green", "purple", "orange", "brown", "pink", "gray", "olive", "cyan")
  regime_names <- paste0("区制", 1:n.seg)
  plot(1, type = "n", xlim = c(1, n), ylim = c(min(r) - 1, max(r) + 1),
       xlab = "时间", ylab = "收益率", main = "ARCH模型多区制数据模拟")
  
  colors = matrix(NA, nrow = n + burnin, ncol = rept0)
  
  for (i in (temp.max + 1):(n + burnin)) {
    sigma2[i, ] = rho[[1]] %*% rbind(1, r[(i - 1):(i - len.rho[1]), ]^2)
    for (j in 2:n.seg) {
      sigma2[i, ] = sigma2[i, ] +
        (rho[[j]] %*% rbind(1, r[(i - 1):(i - len.rho[j]), ]^2) -
           rho[[j - 1]] %*% rbind(1, r[(i - 1):(i - len.rho[j - 1]), ]^2)) *
        (r[i - lag.d, ] > theta[j - 1])
    }
    r[i, ] = epsilon[i, ] * sqrt(sigma2[i, ])
    
    regime = 1
    for (j in 1:length(theta)) {
      if (r[i - lag.d, ] > theta[j]) {
        regime = j + 1
      }
    }
    colors[i, ] = regime_colors[regime]
    
    if (i > burnin && (i - burnin) %% plot_each == 0) {
      points(i - burnin, r[i, ]^2, col = colors[i, ], pch = 16)
      if (i == burnin + plot_each) {
        legend("topright", legend = regime_names[1:n.seg],
               col = regime_colors[1:n.seg], pch = 16)
      }
    }
  }
  
  r = r[(burnin + 1):(n + burnin), ]
  sigma2 = sigma2[(burnin + 1):(n + burnin), ]
  threshold = theta
  
  return(list(r = r, sigma2 = sigma2, threshold = threshold,
              para = rho, colors = colors[(burnin + 1):(n + burnin), ]))
}

# 拟合 GARCH 模型
fit_garch_model <- function(y) {
  tryCatch({
    fit <- garch(y, order = c(1, 1))
    return(fit)
  }, error = function(e) {
    cat(paste0("模型拟合过程中出现错误: ", e, "\n"))
    return(NULL)
  })
}

# 绘制条件方差图
plot_conditional_variance <- function(sigma2_est, s, threshold = NULL, sigma2_true = NULL) {
  par(mar = c(5, 4, 4, 2) + 0.1)
  time_index <- 1:length(sigma2_est)
  plot(time_index, sigma2_est, type = "l", xlab = "时间", ylab = "条件方差", main = "GARCH模型估计与真实条件方差对比", col = rgb(0,0,1,0.5), lwd = 2)
  if (!is.null(sigma2_true)) {
    lines(time_index, sigma2_true, col = "blue", lwd = 2)
  }
  if (!is.null(threshold)) {
    abline(h = threshold, col = "red", lty = 2, lwd = 2)
  }
  legend_labels <- c("GARCH Estimated Variance")
  legend_cols <- c("black")
  legend_lty <- c(1)
  legend_lwd <- c(2)
  if (!is.null(sigma2_true)) {
    legend_labels <- c(legend_labels, "Simulated True Variance")
    legend_cols <- c(legend_cols, "blue")
    legend_lty <- c(legend_lty, 1)
    legend_lwd <- c(legend_lwd, 2)
  }
  if (!is.null(threshold)) {
    legend_labels <- c(legend_labels, "Threshold")
    legend_cols <- c(legend_cols, "red")
    legend_lty <- c(legend_lty, 2)
    legend_lwd <- c(legend_lwd, 2)
  }
  legend("topright", legend = legend_labels, col = legend_cols, lty = legend_lty, lwd = legend_lwd)
}

# # 主程序
# n <- 1000
# sim_result <- simulate_two_regime_data(n)
# y <- sim_result$y
# sigma2 <- sim_result$sigma2
# s <- sim_result$s
# threshold <- sim_result$threshold
# 
# fit_result <- fit_garch_model(y)
# if (!is.null(fit_result)) {
#   sigma2_est <- as.numeric(fitted(fit_result)[,1])^2
#   # 保证长度一致
#   min_len <- min(length(sigma2_est), length(sigma2), length(s))
#   sigma2_est <- sigma2_est[1:min_len]
#   sigma2 <- sigma2[1:min_len]
#   s <- s[1:min_len]
#   y <- y[1:min_len]
#   epsilon <- y
#   v <-  (epsilon ^ 2 - sigma2_est)
#   plot_conditional_variance(sigma2_est, s, threshold, sigma2_true = sigma2)
#   cat("估计的条件均值参数: ", fit_result$coef["a0"], "\n")
#   cat("估计的 GARCH(1,1) 参数 (omega, alpha, beta): ",
#       fit_result$coef["a0"], fit_result$coef["a1"], fit_result$coef["b1"], "\n")
# }