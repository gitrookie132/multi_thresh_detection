# 加载必要的库（这里主要使用基础 R 功能）
n <- 10000
sigma <- matrix(0, nrow = n, ncol = 1)
z <- matrix(rnorm(n, mean = 0, sd = 1), nrow = n, ncol = 1)
r <- matrix(0, nrow = n, ncol = 1)
r[1, ] <- z[1, ]

for (t in 1:(n - 1)) {
  sigma[t + 1, ] <- 0.1 + 0.5 * (r[t, ] ** 2)
  r[t + 1, ] <- z[t + 1, ] * sqrt(sigma[t + 1, ])
}

m <- 5000
# 修正：确保 ry 和 rx 的行数一致
ry <- (r[(m + 2):n, ]) ** 2  # 从 m+2 开始，以匹配 rx 的行数
rx_part1 <- matrix(1, nrow = (n - m - 1), ncol = 1)
rx_part2 <- (r[(m + 1):(n - 1), ]) ** 2  # 从 m+1 开始，与 ry 的滞后一致
rx <- cbind(rx_part1, rx_part2)

# 验证维度
cat("rx 维度:", dim(rx), "\n")
cat("ry 维度:", dim(ry), "\n")

 theta <- solve(t(rx) %*% rx) %*% (t(rx) %*% ry)
 theta

#加权最小二乘
omega=as.vector(rx%*%theta)
omega=diag((omega)^(-2))
theta_telta=solve(t(rx) %*%omega %*% rx) %*% (t(rx) %*% omega %*% ry)
theta_telta