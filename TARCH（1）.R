# 生成TARCH(1)过程数据
n <- 10000
sigma <- matrix(0, nrow = n, ncol = 1)
z <- matrix(rnorm(n, mean = 0, sd = 1), nrow = n, ncol = 1)
r <- matrix(0, nrow = n, ncol = 1)
r[1, ] <- z[1, ]

# TARCH(1)参数 - 两个区制
c1 <- 0.01  # 区制1参数 c (r_{t-1} >= 0)
alpha1 <- 0.25 # 区制1参数 alpha
c2 <- 0.01  # 区制2参数 c (r_{t-1} < 0)
alpha2 <- 0.3  # 区制2参数 alpha
threshold <- 0  # 阈值

for (t in 1:(n - 1)) {
  # 根据 r_{t-1} 的符号选择区制参数
  if (r[t, ] >= threshold) {
    sigma[t + 1, ] <- c1 + alpha1 * (r[t, ] ** 2)
  } else {
    sigma[t + 1, ] <- c2 + alpha2 * (r[t, ] ** 2)
  }
  r[t + 1, ] <- z[t + 1, ] * sqrt(sigma[t + 1, ])
}

# OLS估计两个区制的参数
m <- 5000

# 区分正负冲击的观测
positive_indices <- which(r[m:(n - 2), ] >= threshold) + m
negative_indices <- which(r[m:(n - 2), ] < threshold) + m

# 区制1: r_{t-1} >= 0
ry_pos <- (r[(positive_indices + 1), ]) ** 2
rx_pos_part1 <- matrix(1, nrow = length(positive_indices), ncol = 1)
rx_pos_part2 <- (r[positive_indices, ]) ** 2
rx_pos <- cbind(rx_pos_part1, rx_pos_part2)

# 区制2: r_{t-1} < 0
ry_neg <- (r[(negative_indices + 1), ]) ** 2
rx_neg_part1 <- matrix(1, nrow = length(negative_indices), ncol = 1)
rx_neg_part2 <- (r[negative_indices, ]) ** 2
rx_neg <- cbind(rx_neg_part1, rx_neg_part2)

# 验证维度
cat("区制1 (正冲击) - rx_pos 维度:", dim(rx_pos), "\n")
cat("区制1 (正冲击) - ry_pos 维度:", dim(ry_pos), "\n")
cat("区制2 (负冲击) - rx_neg 维度:", dim(rx_neg), "\n")
cat("区制2 (负冲击) - ry_neg 维度:", dim(ry_neg), "\n")

# OLS估计两个区制的参数
theta_pos <- solve(t(rx_pos) %*% rx_pos) %*% (t(rx_pos) %*% ry_pos)
theta_neg <- solve(t(rx_neg) %*% rx_neg) %*% (t(rx_neg) %*% ry_neg)

# 输出估计结果
cat("\n区制1 (r_{t-1} >= 0) 参数估计:\n")
cat("c1 估计值:", theta_pos[1], "\t(真实值:", c1, ")\n")
cat("alpha1 估计值:", theta_pos[2], "\t(真实值:", alpha1, ")\n")

cat("\n区制2 (r_{t-1} < 0) 参数估计:\n")
cat("c2 估计值:", theta_neg[1], "\t(真实值:", c2, ")\n")
cat("alpha2 估计值:", theta_neg[2], "\t(真实值:", alpha2, ")\n")

# WOLS估计两个区制的参数
omega_pos <- rx_pos %*% theta_pos
omega_pos <- as.vector(omega_pos)
omega_pos <- diag((omega_pos)^(-2))
omega_neg <- rx_neg %*% theta_neg
omega_neg <- as.vector(omega_neg)
omega_neg <- diag((omega_neg)^(-2))

theta_pos <- solve(t(rx_pos) %*% omega_pos %*% rx_pos) %*% (t(rx_pos) %*% omega_pos %*% ry_pos)
theta_neg <- solve(t(rx_neg) %*% omega_neg %*% rx_neg) %*% (t(rx_neg) %*% omega_neg %*% ry_neg)

# 输出估计结果
cat("\n区制1 (r_{t-1} >= 0) wols参数估计:\n")
cat("c1 估计值:", theta_pos[1], "\t(真实值:", c1, ")\n")
cat("alpha1 估计值:", theta_pos[2], "\t(真实值:", alpha1, ")\n")

cat("\n区制2 (r_{t-1} < 0) wols参数估计:\n")
cat("c2 估计值:", theta_neg[1], "\t(真实值:", c2, ")\n")
cat("alpha2 估计值:", theta_neg[2], "\t(真实值:", alpha2, ")\n")