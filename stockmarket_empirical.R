library(riingo)

library(dplyr)
library(purrr)
library(riingo)
library(forecast)
library(tibble)
library(moments)   # 提供 skewness() 和 kurtosis()

riingo_set_token("ff0f80a8a8872eb22f98cb63da2156a923413d4c")

tickers <- c(
  "EWN",  # Netherlands (AEX)
  "EWO",  # Austria (ATX)
  "EWQ",  # France (CAC40)
  "EWG",  # Germany (DAX)
  "EWU",  # UK (FTSE100)
  "EWH",  # Hong Kong (Hang Seng)
  "EWZ",  # Brazil (IBOVESPA)
  "EWJ",  # Japan (Nikkei225)
  "EWL",  # Switzerland (SMI)
  "SPY"   # USA (S&P500)
)

# 设置时间范围
start_date <- as.Date("1990-01-02")
end_date <- as.Date("2007-08-01")
# -------------------------
# ① 下载 ETF + 计算 logret
# -------------------------
get_ret <- function(ticker, start_date, end_date) {
  df <- riingo_prices(ticker, start_date = start_date, end_date = end_date) %>%
    select(date, adjClose) %>%
    arrange(date) %>%
    mutate(logret = 100*log(adjClose / lag(adjClose))) %>%
    filter(!is.na(logret))
  df
}

# -------------------------
# ② 对每个 ETF：ARMA 去均值 → 得到干净残差
# -------------------------
get_resid_arma <- function(df) {
  
  y <- df$logret
  
  # 用 AIC 自动选择 ARMA
  arma_fit <- auto.arima(y, seasonal = FALSE, stepwise = FALSE, approximation = FALSE)
  
  resid <- residuals(arma_fit)
  
  # 注：ACF/LB 检验不退出程序，只用于人工查看
  print(arma_fit)
  print(acf(resid, main = "ACF of residuals"))
  print(Box.test(resid, lag = 10, type = "Ljung-Box"))
  
  return(resid)
}
#划分训练集测试集
split_75 <- function(df) {
  n <- nrow(df)
  cutoff <- floor(0.75 * n)
  
  list(
    train = df[1:cutoff, ],
    test  = df[(cutoff+1):n, ]
  )
}



# -------------------------
# ③ est.LARS 阈值估计
# -------------------------
estimate_threshold <- function(resid) {
  est.LARS(
    Reg.Var = NULL,
    r = resid,
    kMax = 6,
    M.lag = 1,
    lag.d = 1,
    int = 1,
    gap0 = 5,
    lambdaT = 1.2*log((log(length(resid)))),
    n = length(resid)
  )$A
}

# -------------------------
# 主流程：对所有 ETF 执行 ①②③
# -------------------------
data_list <- map(tickers, ~ get_ret(.x, start_date, end_date))
names(data_list) <- tickers
# 对 data_list 中每个 ETF 做 0.75 切分
temp_list <- map(data_list, split_75)#分成两个变量
train_list <- map(temp_list, "train")
test_list  <- map(temp_list, "test")

resid_list <- map(train_list, get_resid_arma)
threshold_list <- map(resid_list, estimate_threshold)

threshold_list
#########描述性统计###########
# 计算描述性统计量的函数
desc_stats <- function(x) {
  tibble(
    mean   = mean(x, na.rm = TRUE),
    sd     = sd(x, na.rm = TRUE),
    skew   = skewness(x, na.rm = TRUE),
    kurt   = kurtosis(x, na.rm = TRUE))
}
# 对每个指数计算 logret 的描述性统计量，这里是对训练样本计算的
result_table <- map_dfr(
  train_list,
  ~ desc_stats(.x$logret),
  .id = "Index"
)

############已实现波动率###########
library(dplyr)
library(lubridate)
library(riingo)
library(purrr)


# 你的指数对应的 ETF
tickers <- c(
  "EWN","EWO","EWQ","EWG","EWU",
  "EWH","EWZ","EWJ","EWL","SPY"
)

# -------------------------------
# ① 下载 5 分钟频率的高频数据
# -------------------------------
# 函数：下载 5 分钟频率 IEX 高频数据，并进行基础处理
get_intraday <- function(ticker, start = "2015-11-19", end ='2025-11-19' ){
  df <- riingo_iex_prices(
    ticker = ticker,
    start_date = start,
    end_date = end,
    resample_frequency = "5min"
  )
  
  # riingo_iex_prices 返回中 “date” 列就是 POSIXct (dttm) 类型 :contentReference[oaicite:3]{index=3}  
  df <- df %>%
    mutate(
      timestamp = date,           # 重命名 date 列为 timestamp（更语义清晰）
      date = as.Date(date)        # 再加一列日日期
    ) %>%
    select(ticker, date, timestamp, close)
  
  return(df)
}


# 下载所有 ETF 高频数据
intraday_list <- map(tickers, get_intraday)
names(intraday_list) <- tickers

# -------------------------------
# ② 计算每个 ETF 的已实现波动率 RV
# -------------------------------
compute_rv <- function(df) {
  df %>%
    arrange(timestamp) %>%
    group_by(date) %>%
    mutate(logret = c(NA, diff(log(close)))) %>%
    filter(!is.na(logret)) %>%
    summarise(
      Close = last(close),
      RV = sqrt(sum(logret^2))
    ) %>%
    ungroup()
}

# 对全部 ETF 计算 RV
daily_rv_list <- map(intraday_list, compute_rv)
names(daily_rv_list) <- tickers

daily_rv_list
