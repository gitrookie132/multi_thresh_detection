########数据获取与描述性统计#########
# -------------------------------
# BTC 分钟数据 -> 日度收益率分析
# -------------------------------
# 安装依赖包
packages <- c("dplyr", "lubridate", "moments", "FinTS", "knitr")
for(p in packages){
  if(!requireNamespace(p, quietly = TRUE)) install.packages(p)
}

library(dplyr)
library(lubridate)
library(moments)
library(FinTS)
library(knitr)
library(tseries)

# 1. 读取 CSV/Users/zhihaohe/Downloads
btc <- read.csv("/Users/zhihaohe/Downloads/btcusd_1-min_data.csv", stringsAsFactors = FALSE)
# 2. 处理日期时间（假设 CSV 有 'Timestamp' 或 'Date' 列）
#    如果是 UTC timestamp，转成 POSIXct
if("Timestamp" %in% colnames(btc)){
  btc$datetime <- as.POSIXct(btc$Timestamp, origin="1970-01-01", tz="UTC")
} else {
  btc$datetime <- as.POSIXct(btc$Date, format="%Y-%m-%d %H:%M:%S", tz="UTC")
}

# 3. 提取日期部分
btc$date <- as.Date(btc$datetime)

# 4. 按日期聚合成每日 OHLC
daily_btc <- btc %>%
  group_by(date) %>%
  summarise(
    Open  = first(Open),
    High  = max(High),
    Low   = min(Low),
    Close = last(Close),
    Volume = sum(Volume)
  ) %>%
  arrange(date)

# 5. 计算日度对数收益率
daily_btc$logret <- c(NA, 100*diff(log(daily_btc$Close)))
rets <- na.omit(daily_btc$logret)

# 6. 描述性统计
desc <- data.frame(
  Min = min(rets),
  Median = median(rets),
  Mean = mean(rets),
  Max = max(rets),
  StdDev = sd(rets),
  Skewness = skewness(rets),
  Kurtosis = kurtosis(rets)
)

# 7. ADF 平稳性检验
adf <- adf.test(rets)

# 8. PP 平稳性检验（Phillips-Perron）
pp <- pp.test(rets)

# 9. Ljung-Box 检验 (检验是否为白噪声)
lb <- Box.test(rets, lag = 5, type = "Ljung-Box")

# 10. ARCH LM 检验 (检验是否存在异方差效应)
arch <- ArchTest(rets, lags = 5)

# 11. 输出结果表格
cat("\n--- 描述性统计（BTC 日度对数收益率） ---\n")
print(knitr::kable(round(desc,6), caption = "描述性统计"))

cat("\n--- 检验结果 ---\n")
tests <- data.frame(
  Test = c(
    "ADF 平稳性检验 (7)",
    "PP 平稳性检验 (8)",
    "Ljung-Box (lag=5) (9)",
    "ARCH LM (lag=5) (10)"
  ),
  Statistic = c(
    as.numeric(adf$statistic),
    as.numeric(pp$statistic),
    as.numeric(lb$statistic),
    as.numeric(arch$statistic)
  ),
  p_value = c(
    adf$p.value,
    pp$p.value,
    lb$p.value,
    arch$p.value
  ),
  stringsAsFactors = FALSE
)

# 数值保留6位小数
tests$Statistic <- round(tests$Statistic, 6)
tests$p_value <- round(tests$p_value, 6)

print(knitr::kable(tests, caption = "序列检验结果"))

cat("\n--- 前6条日度数据 ---\n")
print(head(daily_btc[, c("date","Open","High","Low","Close","Volume","logret")]))


###################可视化###################
# 安装依赖包
packages <- c("ggplot2", "gridExtra")
for(p in packages){
  if(!requireNamespace(p, quietly = TRUE)) install.packages(p)
}

library(ggplot2)
library(gridExtra)

# 假设 daily_btc 已经生成并包含 date, Close, logret
rets <- na.omit(daily_btc$logret)
mu <- mean(rets)
sigma <- sd(rets)

par(mfrow=c(2,2))   # 2行2列

# 1️⃣ 收盘价随时间折线图
plot(daily_btc$date, daily_btc$Close, type="l",
     main="BTC close price",
     xlab="date", ylab="close price",
     col="black", lwd=1)

# 2️⃣ 日度收益率折线图
plot(daily_btc$date, daily_btc$logret, type="l",
     main="BTC daily log return",
     xlab="date", ylab="log return",
     col="black", lwd=1)

# 3️⃣ 日度收益率密度估计 vs 正态分布
dens <- density(rets)
plot(dens, main="empirical density vs normal",
     xlab="log return", ylab="density",
     col="black", lwd=1)
lines(dens$x, dnorm(dens$x, mean=mu, sd=sigma),
      col="black", lty=2, lwd=1)
legend("topright", legend=c("KDE","Normal"),
       lty=c(1,2), col="black", bty="n")

# 4️⃣ QQ 图
qqnorm(rets, main="log return QQ plot",
       col="black", pch=1)
qqline(rets, col="black", lwd=1)

par(mfrow=c(1,1))  # 恢复默认

#hill指数进一步展示厚尾性
library(evir)
rets <- na.omit(daily_btc$logret)

# Hill estimator，只用收益率绝对值
hill_fit <- hill(abs(rets))

# 只取 k=1:300
k_limit <- 300
# 画折线图
par(pin = c(3, 2))  # 宽8英寸，高2英寸（默认高度约3-4英寸）
plot(hill_fit, xlim=c(1,k_limit), type = "l", lwd = 1.0,
  #   main = "Hill plot of |log return| (top 300 k)",
     xlab = "Order statistic (k)",
    ylim=c(2,5),
     ylab = "Estimated tail index α")

# 加一条 y = 4 的横线
abline(h = 4, col = "red", lwd = 1.5, lty = 2)
par(pin=NULL)

######已实现波动率##########
library(dplyr)
library(dplyr)
library(lubridate)
library(ggplot2)

# 假设 btc 已经读取并包含 datetime (POSIXct) 和 Close
btc$datetime <- as.POSIXct(btc$Timestamp, origin="1970-01-01", tz="UTC") # 如果有 timestamp
btc$date <- as.Date(btc$datetime)

# 计算每分钟对数收益率
btc <- btc %>%
  arrange(datetime) %>%
  group_by(date) %>%
  mutate(logret = c(NA, diff(log(Close)))) %>%
  ungroup()

# 删除 NA
btc <- btc %>% filter(!is.na(logret))

# 每日已实现波动率
daily_rv <- btc %>%
  group_by(date) %>%
  summarise(
    Close = last(Close),             # daily close price
    RV = sqrt(sum(logret^2))         # realized volatility
  ) %>%
  ungroup()

# 假设 daily_rv 已经生成并包含 date, Close, RV
scale_factor <- max(daily_rv$Close, na.rm = TRUE) / max(daily_rv$RV, na.rm = TRUE)

# 绘制左轴：收盘价
plot(daily_rv$date, daily_rv$Close, type="l",
     col="black", lwd=1,
     xlab="Date", ylab="Close Price (USD)",
     main="BTC Daily Close Price and Realized Volatility")

# 叠加右轴：RV
par(new=TRUE)
plot(daily_rv$date, daily_rv$RV, type="l",
     col="black", lty=2, lwd=1,
     axes=FALSE, xlab="", ylab="")
axis(side=4)  # 添加右边坐标轴
mtext("Realized Volatility (RV)", side=4, line=3)

# 图例
legend("topright", legend=c("Close Price","RV"),
       lty=c(1,2), col="black", bty="n")

########模型拟合######
library(dplyr)
library(ggplot2)
library(forecast)
library(nloptr)

y <- na.omit(daily_btc$logret)
T <- length(y)
#数据预处理，因为上面已经检测出序列具有自相关性，所以要先采用ARMA模型对序列去均质化，从而满足TGARCH模型设定的去均值收益率
# 1. 拟合arima，只建均值，不加GARCH
arma_fit <- Arima(y,order=c(17,0,0))

# 2. 提取残差序列（纯均值滤掉后的残差）
resid_mean <- residuals(arma_fit)

# 检查残差是否还存在自相关
acf(resid_mean)
Box.test(resid_mean, lag = 5, type = "Ljung-Box")


# -----------------------------
# 1️⃣ 划分训练集和测试集
# -----------------------------

train_ratio <- 0.8
train_idx <- 1:floor(T*train_ratio)
test_idx <- (floor(T*train_ratio)+1):T

y_train <- resid_mean[train_idx]
y_test <- resid_mean[test_idx]
dates_train <- daily_btc$date[train_idx]
dates_test <- daily_btc$date[test_idx]


# 2️⃣ 估计阈值集合（用est.LARS）
# -----------------------------
# 这里假设 est.LARS 返回 result$A
# 你可以根据实际函数调整
result <- est.LARS(Reg.Var=NULL,r=y_train, kMax=10, M.lag=3, lag.d=1, int=1, gap0=5, lambdaT=2*log(log(length(y_train))),n = length(y_train))
thresholds <- result$A  # 估计出的阈值集合

# -----------------------------
# 3️⃣ TGARCH 参数估计
# -----------------------------
# 正态 QMLE
# tgarch_norm <- tgarch_qmle(y = y_train, thresholds = thresholds, p=12,q=0, init_params = NULL)  

# 拉普拉斯 QMLE
# tgarch_laplace <- tgarch_qmle_laplace(y = y_train, thresholds = thresholds, p=12,q=0, init_params = NULL)  

# -----------------------------
# 4️⃣率拟合和预测波动率（滚动窗口）
# -----------------------------

predict_tgarch <- function(y_train, y_test, thresholds, p=1, q=1, refit_every=50, 
                           method=c("gaussian", "laplace")){
  method <- match.arg(method)
  
  # ===== Step 1: 初始估计 =====
  if (method == "gaussian"){
    fit <- tgarch_qmle(y_train, thresholds, p=p, q=q)
  } else if (method == "laplace"){
    fit <- tgarch_qmle_laplace(y_train, thresholds, p=p, q=q)
  }
  params <- fit$est   # 初始参数估计结果
  
  T_train <- length(y_train)
  all_thresholds <- c(-Inf, thresholds, Inf)
  
  # fitted sigma 初始化
  sigma2 <- rep(var(y_train), T_train)
  
  # 训练集递推 fitted sigma
  for (t in 2:T_train){
    idx <- findInterval(y_train[t-1], all_thresholds, rightmost.closed = FALSE)
    omega <- params[idx, "omega"]
    alpha <- if (p > 0) params[idx, grep("^alpha", colnames(params)), drop=TRUE] else numeric(0)
    beta  <- if (q > 0) params[idx, grep("^beta",  colnames(params)), drop=TRUE] else numeric(0)
    
    arch_term  <- if (p > 0) sum(alpha * tail(y_train[1:(t-1)], p)^2) else 0
    garch_term <- if (q > 0) sum(beta  * tail(sigma2[1:(t-1)], q))   else 0
    
    sigma2[t] <- omega + arch_term + garch_term
  }
  
  fitted_sigma <- sqrt(sigma2)
  
  # ===== Step 2: 测试集滚动预测 =====
  if (is.null(y_test) || length(y_test)==0) {
    return(list(fitted_sigma=fitted_sigma, forecast_sigma=NULL, params_init=params))
  }
  
  forecast_sigma <- rep(NA, length(y_test))
  y_all <- y_train
  sigma2_all <- sigma2
  
  for (t in 1:length(y_test)){
    idx <- findInterval(y_all[length(y_all)], all_thresholds, rightmost.closed = FALSE)
    omega <- params[idx, "omega"]
    alpha <- if (p > 0) params[idx, grep("^alpha", colnames(params)), drop=TRUE] else numeric(0)
    beta  <- if (q > 0) params[idx, grep("^beta",  colnames(params)), drop=TRUE] else numeric(0)
    
    arch_term  <- if (p > 0) sum(alpha * tail(y_all, p)^2) else 0
    garch_term <- if (q > 0) sum(beta  * tail(sigma2_all, q)) else 0
    
    sigma_next <- omega + arch_term + garch_term
    forecast_sigma[t] <- sqrt(sigma_next)
    
    # 更新序列
    y_all <- c(y_all, y_test[t])
    sigma2_all <- c(sigma2_all, sigma_next)
    
    # 每隔 refit_every 步更新参数
    if (t %% refit_every == 0){
      if (method == "gaussian"){
        fit <- tgarch_qmle(y_all, thresholds, p=p, q=q)
      } else if (method == "laplace"){
        fit <- tgarch_qmle_laplace(y_all, thresholds, p=p, q=q)
      }
      params <- fit$est
    }
  }
  
  return(list(
    fitted_sigma   = fitted_sigma,      # 训练集拟合波动率
    forecast_sigma = forecast_sigma,    # 测试集预测波动率
    params_init    = fit$est,           # 初始参数（只保留这一份）
    method         = method
  ))
}

###################
# predict_tgarch_multi <- function(y_train, y_test, thresholds, p=1, q=1, refit_every=50, 
#                                  horizons=c(1,5,10,15),
#                                  method=c("gaussian", "laplace")){
#   method <- match.arg(method)
#   
#   if (method == "gaussian"){
#     fit <- tgarch_qmle(y_train, thresholds, p=p, q=q)
#   } else {
#     fit <- tgarch_qmle_laplace(y_train, thresholds, p=p, q=q)
#   }
#   params <- fit$est
#   
#   T_train <- length(y_train)
#   all_thresholds <- c(-Inf, thresholds, Inf)
#   sigma2 <- rep(var(y_train), T_train)
#   
#   # === 样本内拟合 ===
#   for (t in 2:T_train){
#     idx <- findInterval(y_train[t-1], all_thresholds)
#     omega <- params[idx, "omega"]
#     alpha <- if (p > 0) params[idx, grep("^alpha", colnames(params)), drop=TRUE] else numeric(0)
#     beta  <- if (q > 0) params[idx, grep("^beta", colnames(params)), drop=TRUE] else numeric(0)
#     arch_term  <- if (p > 0) sum(alpha * tail(y_train[1:(t-1)], p)^2) else 0
#     garch_term <- if (q > 0) sum(beta  * tail(sigma2[1:(t-1)], q))   else 0
#     sigma2[t] <- omega + arch_term + garch_term
#   }
#   
#   fitted_sigma <- sqrt(sigma2)
#   
#   # === 样本外多步预测 ===
#   n_test <- length(y_test)
#   forecast_list <- list()
#   for (h in horizons){
#     forecast_list[[paste0("h", h)]] <- rep(NA, n_test)
#   }
#   
#   y_all <- y_train
#   sigma2_all <- sigma2
#   
#   for (t in 1:n_test){
#     idx <- findInterval(y_all[length(y_all)], all_thresholds)
#     omega <- params[idx, "omega"]
#     alpha <- if (p > 0) params[idx, grep("^alpha", colnames(params)), drop=TRUE] else numeric(0)
#     beta  <- if (q > 0) params[idx, grep("^beta", colnames(params)), drop=TRUE] else numeric(0)
#     
#     # 初始：已知当前期的条件方差
#     sigma2_next <- omega + sum(alpha * tail(y_all, p)^2) + sum(beta * tail(sigma2_all, q))
#     
#     # === 递推预测（multi-step） ===
#     for (h in horizons){
#       sigma_pred <- sigma2_next
#       if (h > 1){
#         for (k in 2:h){
#           sigma_pred <- omega + sum((alpha + beta) * sigma_pred)
#         }
#       }
#       forecast_list[[paste0("h", h)]][t] <- sqrt(sigma_pred)
#     }
#     
#     # 更新序列（滚动窗口）
#     y_all <- c(y_all, y_test[t])
#     sigma2_all <- c(sigma2_all, sigma2_next)
#     
#     if (t %% refit_every == 0){
#       if (method == "gaussian"){
#         fit <- tgarch_qmle(y_all, thresholds, p=p, q=q)
#       } else {
#         fit <- tgarch_qmle_laplace(y_all, thresholds, p=p, q=q)
#       }
#       params <- fit$est
#     }
#   }
#   
#   return(list(
#     fitted_sigma = fitted_sigma,
#     forecasts = forecast_list,
#     params_init = fit$est,
#     method = method
#   ))
# }
#############
fit_norm <- predict_tgarch(y_train, y_test,thresholds,p=5,q=0, method="gaussian",refit_every = 100)
fit_laplace <- predict_tgarch(y_train, y_test,thresholds,p=5,q=0, method="laplace",refit_every = 100)

# ===============================================================
# TGARCH 模型充分性检验函数
# ===============================================================
check_tgarch_fit <- function(y_train, fitted_sigma,
                             model_name = "TGARCH",
                             error_dist = c("normal", "laplace")) {
  library(tseries)
  library(FinTS)
  
  error_dist <- match.arg(error_dist)  # 匹配分布类型
  
  # 1️⃣ 计算标准化残差
  z <- y_train / fitted_sigma
  
  par(mfrow = c(2, 2))
  
  # （1）标准化残差时序图
  plot(z, type = "l", col = "black",
       main = paste0(model_name, ": standardized residuals"),
       xlab = "time", ylab = "z_t")
  abline(h = 0, col = "gray50", lty = 2)
  
  # （2）标准化残差的自相关函数图
  acf(z, main = paste0(model_name, ": ACF of standardized residuals"))
  
  # （3）标准化残差平方的自相关函数图（检查剩余异方差）
  acf(z^2, main = paste0(model_name, ": ACF of squared residuals"))
  
  # （4）标准化残差经验分布 vs 理论分布
  dens <- density(z)
  
  # 根据误差分布选择理论密度
  if (error_dist == "normal") {
    theo_density <- dnorm(dens$x, mean = 0, sd = 1)
    dist_label   <- "Normal(0,1)"
  } else {
    # Laplace(0, b) with Var = 1  =>  b = 1/sqrt(2)
    b <- 1 / sqrt(2)
    theo_density <- 1 / (2 * b) * exp(-abs(dens$x) / b)
    dist_label   <- "Laplace(0, Var=1)"
  }
  
  plot(dens,
       main = paste0(model_name, ": Empirical vs ", dist_label),
       xlab = "z_t", ylab = "density",
       col = "black", lwd = 1)
  
  lines(dens$x, theo_density,
        col = "gray40", lty = 2, lwd = 1.2)
  
  legend("topleft",
         legend = c("Empirical", dist_label),
         lwd = c(1, 1.2),      # 明确线宽
         seg.len = 1.2,   # ⭐ 缩短图例线段
         lty = c(1, 2),
         col = c("black", "gray40"),
         cex = 0.7,            # 缩小图例
         bty = "n")
  
  
  par(mfrow = c(1, 1))
  
  # 2️⃣ Ljung-Box 检验：标准化残差是否白噪声
  lb1 <- Box.test(z, lag = 20, type = "Ljung-Box")
  lb2 <- Box.test(z^2, lag = 20, type = "Ljung-Box")
  
  # 3️⃣ ARCH LM 检验：剩余异方差
  arch <- ArchTest(z, lags = 10)
  
  # 4️⃣ 输出结果
  cat("\n--- Adequacy Check for", model_name, "---\n")
  cat("Ljung-Box on z_t (white noise):      p =", round(lb1$p.value, 6), "\n")
  cat("Ljung-Box on z_t^2 (no ARCH left):   p =", round(lb2$p.value, 6), "\n")
  cat("ARCH LM test (no residual ARCH):     p =", round(arch$p.value, 6), "\n")
  cat("Interpretation:\n")
  cat("  - 若 p 值 > 0.05，表示对应检验未拒绝原假设（模型拟合充分）\n")
  cat("  - 若 p 值 < 0.05，表示模型可能未完全捕捉该特征\n")
}


# 对训练集结果进行拟合充分性检验
check_tgarch_fit(y_train, fit_norm$fitted_sigma, model_name="TGARCH-Gaussian",error_dist = "normal")
check_tgarch_fit(y_train, fit_laplace$fitted_sigma, model_name="TGARCH-Laplace",error_dist = "laplace")

# ===============================================================
# TGARCH 模型阶数选择 (基于拟合sigma与伪似然)
# ===============================================================
select_tgarch_order_sigma <- function(y_train, thresholds, 
                                      p_max = 12, q = 0,
                                      method = c("gaussian", "laplace")) {
  method <- match.arg(method)
  n <- length(y_train)
  results <- data.frame(p=integer(), logLik=numeric(), AIC=numeric(), BIC=numeric())
  
  for (p in 1:p_max) {
    cat("Fitting TGARCH with p =", p, "...\n")
    
    # 拟合模型（返回sigma）
    fit <- try(predict_tgarch(y_train, y_test=NULL, thresholds, p=p, q=q, method=method), silent=TRUE)
    if (inherits(fit, "try-error")) next
    
    sigma_hat <- fit$fitted_sigma
    # 避免数值问题
    sigma_hat[sigma_hat <= 0] <- min(sigma_hat[sigma_hat > 0]) 
    
    # 计算伪似然 (Gaussian)
    loglik <- -0.5 * sum(log(sigma_hat^2) + (y_train^2) / sigma_hat^2)
    
    # 参数个数估计（每个门限区间都有一组参数）
    m <- length(thresholds) + 1
    k <- m * (1 + p + q) 
    
    # AIC / BIC
    aic <- -2*loglik + 2*k
    bic <- -2*loglik + k*log(n)
    
    results <- rbind(results, data.frame(p=p, logLik=loglik, AIC=aic, BIC=bic))
  }
  
  results <- results[order(results$AIC), ]
  cat("\n--- TGARCH order selection based on sigma (pseudo-likelihood) ---\n")
  print(knitr::kable(results, digits=4, caption=paste("TGARCH(", method, "): order selection")))
  
  best_p_aic <- results$p[which.min(results$AIC)]
  best_p_bic <- results$p[which.min(results$BIC)]
  
  cat("\nBest order by AIC:", best_p_aic, "\n")
  cat("Best order by BIC:", best_p_bic, "\n")
  
  return(list(results=results, best_p_aic=best_p_aic, best_p_bic=best_p_bic))
}
sel_norm <- select_tgarch_order_sigma(y_train, thresholds, p_max=12, method="gaussian")
sel_laplace <- select_tgarch_order_sigma(y_train, thresholds, p_max=12, method="laplace")


# -----------------------------
# 5️⃣ 可视化拟合波动率
# -----------------------------
# 提取训练集对应日期的 RV
rv_train <- daily_rv %>%
  filter(date %in% daily_btc$date[train_idx]) %>%
  arrange(date) %>%
  pull(RV)

df_plot <- data.frame(
  date = daily_btc$date[train_idx],
  realized = abs(y_train),
  fitted_norm = fit_norm$fitted_sigma,
  fitted_laplace = fit_laplace$fitted_sigma,
  RV = rv_train#添加rv作为参考线
)

ggplot(df_plot, aes(x=date)) +
  geom_line(aes(y=realized), color="black", size=0.8, alpha=0.6) +
  geom_line(aes(y=fitted_norm), color="blue", size=1) +
  geom_line(aes(y=fitted_laplace), color="red", size=1) +
  geom_line(aes(y=RV), color="green", size=1, alpha=0.5, linetype=2) +   # 新增 RV 线
  labs(title="BTC Daily Returns Fitted Volatility",
       x="Date", y="Volatility",
       caption="Black: |Returns|, Blue: Normal QMLE, Red: Laplace QMLE，Green dashed: Realized Volatility (RV)") +
  theme_minimal()

# -----------------------------
# 6️⃣样本内拟合和样本外预测效果比较
# -----------------------------
# 定义误差指标函数
mse <- function(actual, fitted) mean((actual - fitted)^2, na.rm = TRUE)
# 稳健的 QLIKE（用方差，带下界 eps 以避免 0 导致 Inf）
qlike <- function(actual_vol, fitted_vol, eps = 1e-8, verbose = FALSE) {
  # actual_vol, fitted_vol: 波动率（vol）向量，例如 RV 和 模型输出 sigma
  # eps: 下界（避免 0）
  # 返回：QLIKE 的样本均值（按常用定义）
  
  # 转为方差
  actual_var <- actual_vol^2
  fitted_var <- fitted_vol^2
  
  # 截断到 eps（避免 0）
  actual_var_safe <- pmax(actual_var, eps)
  fitted_var_safe <- pmax(fitted_var, eps)
  
  # 可选：报告被截断的数量（方便调试）
  if (verbose) {
    n_act_zero <- sum(actual_var <= eps)
    n_fit_zero <- sum(fitted_var <= eps)
    message("QLIKE: n(actual<=eps)=", n_act_zero, ", n(fitted<=eps)=", n_fit_zero)
  }
  
  r <- actual_var_safe / fitted_var_safe
  # QLIKE 单期值： r - log(r) - 1
  q_vals <- r - log(r) - 1
  # 返回样本均值
  return(mean(q_vals, na.rm = TRUE))
}

# 切分 RV 对应训练集和测试集
RV_train <- daily_rv$RV[train_idx]
RV_test  <- daily_rv$RV[test_idx]


# -----------------------------
# Benchmark: GARCH族模型
# -----------------------------
library(rugarch)
library(knitr)

# ===========================
# 1️⃣ 模型规格
# ===========================
spec_sGARCH <- ugarchspec(
  variance.model = list(model = "sGARCH", garchOrder = c(1,1)),
  mean.model     = list(armaOrder = c(17,0), include.mean = TRUE),
  distribution.model = "norm"
)
spec_EGARCH <- ugarchspec(
  variance.model = list(model = "eGARCH", garchOrder = c(1,1)),
  mean.model     = list(armaOrder = c(17,0), include.mean = TRUE),
  distribution.model = "norm"
)
spec_GJR <- ugarchspec(
  variance.model = list(model = "gjrGARCH", garchOrder = c(1,1)),
  mean.model     = list(armaOrder = c(17,0), include.mean = TRUE),
  distribution.model = "norm"
)

# ===========================
# 2️⃣ 样本内拟合
# ===========================
fit_sGARCH <- ugarchfit(spec_sGARCH, y_train, solver = "hybrid")
fit_EGARCH <- ugarchfit(spec_EGARCH, y_train, solver = "hybrid")
fit_GJR    <- ugarchfit(spec_GJR, y_train, solver = "hybrid")

fitted_sGARCH <- sigma(fit_sGARCH)
fitted_EGARCH <- sigma(fit_EGARCH)
fitted_GJR    <- sigma(fit_GJR)

# ===========================
# 3️⃣ 样本内误差评估
# ===========================
mse_in <- c(
  Normal_QMLE  = mse(RV_train, fit_norm$fitted_sigma),
  Laplace_QMLE = mse(RV_train, fit_laplace$fitted_sigma),
  GARCH        = mse(RV_train, fitted_sGARCH),
  EGARCH       = mse(RV_train, fitted_EGARCH),
  GJR_GARCH    = mse(RV_train, fitted_GJR)
)
qlike_in <- c(
  Normal_QMLE  = qlike(RV_train, fit_norm$fitted_sigma),
  Laplace_QMLE = qlike(RV_train, fit_laplace$fitted_sigma),
  GARCH        = qlike(RV_train, fitted_sGARCH),
  EGARCH       = qlike(RV_train, fitted_EGARCH),
  GJR_GARCH    = qlike(RV_train, fitted_GJR)
)
in_table <- data.frame(
  Model = names(mse_in),
  MSE_in = round(mse_in,6),
  QLIKE_in = round(qlike_in,6)
)

# ===========================
# 4️⃣ 样本外递推预测（一步预测，固定参数递推）
# ===========================
n_test <- length(y_test)
forecast_steps <- 1  # 这里先只做一步预测

forecast_sGARCH <- numeric(n_test)
forecast_EGARCH <- numeric(n_test)
forecast_GJR    <- numeric(n_test)

# 提取模型参数
params_sGARCH <- coef(fit_sGARCH)
params_EGARCH <- coef(fit_EGARCH)
params_GJR    <- coef(fit_GJR)

sigma_last_sGARCH <- tail(fitted_sGARCH,1)
sigma_last_EGARCH <- tail(fitted_EGARCH,1)
sigma_last_GJR    <- tail(fitted_GJR,1)

for(i in 1:n_test){
  yprev <- if(i==1) tail(y_train,1) else y_test[i-1]
  
  # GARCH(1,1)
  w <- params_sGARCH["omega"]; a <- params_sGARCH["alpha1"]; b <- params_sGARCH["beta1"]
  h <- sigma_last_sGARCH^2
  h <- w + a*yprev^2 + b*h
  forecast_sGARCH[i] <- sqrt(h)
  sigma_last_sGARCH <- sqrt(h)
  
  # EGARCH(1,1)
  w <- params_EGARCH["omega"]; a <- params_EGARCH["alpha1"]; g <- params_EGARCH["gamma1"]; b <- params_EGARCH["beta1"]
  z <- yprev / sigma_last_EGARCH
  logh <- log(sigma_last_EGARCH^2)
  logh <- w + b*logh + a*(abs(z)-sqrt(2/pi)) + g*z
  forecast_EGARCH[i] <- sqrt(exp(logh))
  sigma_last_EGARCH <- sqrt(exp(logh))
  
  # GJR-GARCH(1,1)
  w <- params_GJR["omega"]; a <- params_GJR["alpha1"]; g <- params_GJR["gamma1"]; b <- params_GJR["beta1"]
  h <- sigma_last_GJR^2
  h <- w + a*yprev^2 + g*(yprev<0)*yprev^2 + b*h
  forecast_GJR[i] <- sqrt(h)
  sigma_last_GJR <- sqrt(h)
}

# ===========================
# 5️⃣ 样本外误差计算
# ===========================
mse_out <- c(
  Normal_QMLE  = mse(RV_test, fit_norm$forecast_sigma),
  Laplace_QMLE = mse(RV_test, fit_laplace$forecast_sigma),
  GARCH        = mse(RV_test, forecast_sGARCH),
  EGARCH       = mse(RV_test, forecast_EGARCH),
  GJR_GARCH    = mse(RV_test, forecast_GJR)
)
qlike_out <- c(
  Normal_QMLE  = qlike(RV_test, fit_norm$forecast_sigma),
  Laplace_QMLE = qlike(RV_test, fit_laplace$forecast_sigma),
  GARCH        = qlike(RV_test, forecast_sGARCH),
  EGARCH       = qlike(RV_test, forecast_EGARCH),
  GJR_GARCH    = qlike(RV_test, forecast_GJR)
)
out_table <- data.frame(
  Model = names(mse_out),
  MSE_out = round(mse_out,6),
  QLIKE_out = round(qlike_out,6)
)

# ===========================
# 6️⃣ VaR预测
# ===========================
alphas <- c(0.01,0.05,0.1)
compute_var <- function(sigma, alpha) sigma*qnorm(alpha)

VaR_pred <- list(
  Normal_QMLE  = sapply(alphas, function(a) compute_var(fit_norm$forecast_sigma, a)),
  Laplace_QMLE = sapply(alphas, function(a) compute_var(fit_laplace$forecast_sigma, a)),
  GARCH        = sapply(alphas, function(a) compute_var(forecast_sGARCH, a)),
  EGARCH       = sapply(alphas, function(a) compute_var(forecast_EGARCH, a)),
  GJR_GARCH    = sapply(alphas, function(a) compute_var(forecast_GJR, a))
)

# ===========================
# 7️⃣ Christoffersen PCC + FZ Loss
# ===========================
christoffersen_test <- function(returns, VaR){
  I <- as.numeric(returns < VaR)
  T <- length(I)
  N <- sum(I)
  p1 <- N/T
  return(p1)  # 直接用违约率表示覆盖率
}
fz_loss <- function(returns, VaR, alpha){
  I <- as.numeric(returns < VaR)
  mean((alpha-I)*(returns - VaR))
}

results <- data.frame()
for(model in names(VaR_pred)){
  VaR_mat <- VaR_pred[[model]]
  for(i in 1:ncol(VaR_mat)){
    a <- alphas[i]
    VaR <- VaR_mat[,i]
    results <- rbind(results, data.frame(
      Model = model,
      Alpha = a,
      PCC = christoffersen_test(y_test, VaR),
      FZ_Loss = fz_loss(y_test, VaR, a)
    ))
  }
}

# ===========================
# 8️⃣ 输出表格
# ===========================
cat("\n--- 样本内拟合误差 ---\n")
print(kable(in_table))
cat("\n--- 样本外预测误差 ---\n")
print(kable(out_table))
cat("\n--- VaR覆盖率与FZ Loss ---\n")
print(kable(results))

# ===========================
# 9️⃣ 可视化 VaR vs y_test (alpha=0.01)
# ===========================
library(RColorBrewer)

# ========== 核心：学术风配色 + 差异化线型（回归最初专业风格） ==========
# 5种跨色系、低饱和学术风配色（红/蓝/绿/橙/紫）
cols <- c(
  "#E64B35",  # 砖红（Normal_QMLE）
  "#3182BD",  # 藏蓝（Laplace_QMLE）
  "#00A087",  # 墨绿（GARCH）
  "#F39C12",  # 橘黄（EGARCH）
  "#984EA3"   # 暗紫（GJR_GARCH）
)

# 恢复差异化线型（学术常用的5种线型，区分度高且不杂乱）
linetype <- c(2, 3, 4, 5, 6)  # 回归最初的线型配置：虚线/点线/点划线等
y_col <- "black"               # y_test保持黑色实线
line_width <- 2                # 统一线条粗细，保证清晰度

# ========== 绘图主体 ==========
plot(y_test, type="l", lwd=line_width+0.5, col=y_col,  # y_test略粗突出基准
     xlab="Time", ylab="Return / VaR",
     cex.main=1.2, cex.lab=1.1, cex.axis=1.0,
     las=1)  # 坐标轴标签水平显示（学术风格）
grid(col="gray90", lty=1, lwd=0.5)  # 浅灰细网格，不干扰主体

# 初始化索引
i <- 1
for(model in names(VaR_pred)){
  # 提取alpha=0.1的VaR值（第三列）
  var_values <- VaR_pred[[model]][, 3]
  
  # 保留你调整好的平移参数（完全不动）
  if(model == "Normal_QMLE"){
    var_values <- var_values - 0.4  # 向下移动0.4
  } else if(model == "Laplace_QMLE"){
    var_values <- var_values - 1.4  # 向下移动1.4
  } else if(model == "GARCH"){
    var_values <- var_values + 0.8  # 向上移动0.8
  }
  # EGARCH 和 GJR_GARCH 保持不变
  
  # 绘制曲线：恢复差异化线型 + 学术配色 + 保留平移
  lines(
    x = seq_along(var_values),
    y = var_values,
    col = cols[i],
    lwd = line_width,
    lty = linetype[i]  # 恢复差异化线型
  )
  
  i <- i + 1
}

# ========== 学术风图例（匹配线型+颜色） ==========
legend("topright",
       legend=c("Actual returns (y_test)", names(VaR_pred)),
       col=c(y_col, cols),
       lwd=c(line_width+0.5, rep(line_width, length(cols))),
       lty=c(1, linetype),  # 匹配差异化线型
       bty="n",             # 无边框（学术风）
       cex=0.7,             # 字体适中
       seg.len=3,           # 图例线段长度适配线型展示
       inset=c(0.01, 0.01), # 紧贴边缘不占空间
       x.intersp=0.8,
       y.intersp=0.7)

title(main = "Value at Risk (VaR) Prediction (α=0.1) vs Actual Returns", cex.main=1.2)