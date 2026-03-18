# 生成三区制TGARCH(1)过程数据
n <- 20000
sigma <- matrix(0, nrow = n, ncol = 1)
z <- matrix(rnorm(n, mean = 0, sd = 1), nrow = n, ncol = 1)
r <- matrix(0, nrow = n, ncol = 1)
r[1, ] <- z[1, ]

# 三区制TGARCH(1)参数
c1 <- 0.3   # 区制1参数 c (r_{t-1} >= 1)
alpha1 <- 0.2   # 区制1参数 alpha

c2 <- 0.01     # 区制2参数 c (-1 <= r_{t-1} < 1)
alpha2 <- 0.1 # 区制2参数 alpha

c3 <- 0.1    # 区制3参数 c (r_{t-1} < -1)
alpha3 <- 0.2  # 区制3参数 alpha

# 阈值
threshold1 <- 0.3
threshold2 <- -0.3

for (t in 1:(n - 1)) {
  # 根据 r_{t-1} 的值选择区制参数
  if (r[t, ] >= threshold1) {
    sigma[t + 1, ] <- c1 + alpha1 * (r[t, ] ** 2)
  } else if (r[t, ] >= threshold2) {
    sigma[t + 1, ] <- c2 + alpha2 * (r[t, ] ** 2)
  } else {
    sigma[t + 1, ] <- c3 + alpha3 * (r[t, ] ** 2)
  }
  r[t + 1, ] <- z[t + 1, ] * sqrt(sigma[t + 1, ])
}

# OLS估计三个区制的参数
m <- 5000

# 区分三个区制的观测
state1_indices <- which(r[m:(n - 2), ] >= threshold1) + m
state2_indices <- which(r[m:(n - 2), ] >= threshold2 & r[m:(n - 2), ] < threshold1) + m
state3_indices <- which(r[m:(n - 2), ] < threshold2) + m

# 区制1: r_{t-1} >= 1
ry_state1 <- (r[(state1_indices + 1), ]) ** 2
rx_state1_part1 <- matrix(1, nrow = length(state1_indices), ncol = 1)
rx_state1_part2 <- (r[state1_indices, ]) ** 2
rx_state1 <- cbind(rx_state1_part1, rx_state1_part2)

# 区制2: -1 <= r_{t-1} < 1
ry_state2 <- (r[(state2_indices + 1), ]) ** 2
rx_state2_part1 <- matrix(1, nrow = length(state2_indices), ncol = 1)
rx_state2_part2 <- (r[state2_indices, ]) ** 2
rx_state2 <- cbind(rx_state2_part1, rx_state2_part2)

# 区制3: r_{t-1} < -1
ry_state3 <- (r[(state3_indices + 1), ]) ** 2
rx_state3_part1 <- matrix(1, nrow = length(state3_indices), ncol = 1)
rx_state3_part2 <- (r[state3_indices, ]) ** 2
rx_state3 <- cbind(rx_state3_part1, rx_state3_part2)

# 验证维度
cat("区制1 (r_{t-1} >= 1) - rx_state1 维度:", dim(rx_state1), "\n")
cat("区制1 (r_{t-1} >= 1) - ry_state1 维度:", dim(ry_state1), "\n")
cat("区制2 (-1 <= r_{t-1} < 1) - rx_state2 维度:", dim(rx_state2), "\n")
cat("区制2 (-1 <= r_{t-1} < 1) - ry_state2 维度:", dim(ry_state2), "\n")
cat("区制3 (r_{t-1} < -1) - rx_state3 维度:", dim(rx_state3), "\n")
cat("区制3 (r_{t-1} < -1) - ry_state3 维度:", dim(ry_state3), "\n")

# OLS估计三个区制的参数
theta_state1 <- solve(t(rx_state1) %*% rx_state1) %*% (t(rx_state1) %*% ry_state1)
theta_state2 <- solve(t(rx_state2) %*% rx_state2) %*% (t(rx_state2) %*% ry_state2)
theta_state3 <- solve(t(rx_state3) %*% rx_state3) %*% (t(rx_state3) %*% ry_state3)

# 输出估计结果
cat("\n区制1 (r_{t-1} >= 1) 参数估计:\n")
cat("c1 估计值:", theta_state1[1], "\t(真实值:", c1, ")\n")
cat("alpha1 估计值:", theta_state1[2], "\t(真实值:", alpha1, ")\n")

cat("\n区制2 (-1 <= r_{t-1} < 1) 参数估计:\n")
cat("c2 估计值:", theta_state2[1], "\t(真实值:", c2, ")\n")
cat("alpha2 估计值:", theta_state2[2], "\t(真实值:", alpha2, ")\n")

cat("\n区制3 (r_{t-1} < -1) 参数估计:\n")
cat("c3 估计值:", theta_state3[1], "\t(真实值:", c3, ")\n")
cat("alpha3 估计值:", theta_state3[2], "\t(真实值:", alpha3, ")\n")