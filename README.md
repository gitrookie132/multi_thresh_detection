# TAR-Lasso 门限自回归模型估计

本项目实现了一套基于 **Group LASSO** 和 **逐步选择** 的门限自回归 (TAR) 和门限 GARCH (TGARCH) 模型的估计方法，主要用于金融时间序列波动率建模。

---

## 项目背景

金融时间序列通常具有**波动率聚类**和**非对称性**（负收益比正收益带来更大波动）。本项目通过门限模型捕捉这种非线性特征，并利用 Lasso 进行变量选择和门限识别。

---

## 文件结构与功能

### 核心估计模块

| 文件 | 功能 |
|------|------|
| `Estimation_TARp_Lasso.r` | **核心函数**：使用 Group LARS 算法进行门限选择和参数估计。支持多门限、AR 滞后阶选择，包含去异常值、数据标准化等预处理步骤 |
| `StepRegGpGen.R` | 分组逐步回归模型选择算法，基于 **MDL (最小描述长度)** 准则进行门限个数和位置的最终确定 |
| `Sim_two_regime_data.r` | 模拟两区制/多区制 GARCH/TARCH 过程，支持多种误差分布（正态、t、偏t、拉普拉斯） |

### 估计方法

| 文件 | 功能 |
|------|------|
| `LADLASSO-中值波动率.R` | LAD-LASSO 方法，用于波动率建模和门限识别 |
| `Laplace QMLE.R` | 拉普拉斯分布的**拟最大似然估计 (QMLE)**，实现 `tgarch_qmle_laplace()` 函数，支持多起点优化 |
| `LAD_GARCH0.R` | LAD-GARCH 模型估计（基于中值的 GARCH） |
| `QMLE_TGARCH.R` | TGARCH 模型的拟最大似然估计 |

### TARCH 模型

| 文件 | 功能 |
|------|------|
| `TARCH（1）.R` | TARCH(1) 模型：区分正负冲击的非对称波动率模型，包含 OLS 和 WOLS 估计 |
| `TARCH（2）.R` | TARCH(2) 模型扩展 |

### 模拟与实证分析

| 文件 | 功能 |
|------|------|
| `simulation.r` | 蒙特卡洛模拟实验：评估不同样本量、门限设置下估计方法的性能 |
| `empirical analysis.R` | 实证分析：真实金融市场数据分析 |
| `stockmarket_empirical.R` | 股票市场实证分析 |
| `sequential test.R` | 序贯检验方法 |
| `future_empirical.R` | 期货市场实证分析 |
| `ARCH.R` | ARCH 模型相关分析 |

### 应用程序

| 文件 | 功能 |
|------|------|
| `Application to stock index market LAD_LASSO.R` | 股指市场应用：使用 LAD-LASSO 方法进行波动率建模和预测 |

---

## 核心算法流程

```
1. 数据预处理
   └─ 去异常值 (IQR 方法)
   └─ 标准化变换

2. 门限变量选择 (第一阶段：LAD-LASSO)
   └─ 使用 MTE::LADlasso 进行稀疏估计
   └─ 识别潜在门限位置

3. 门限个数与位置确定 (第二阶段：MDL 准则)
   └─ 逐步前向选择
   └─ 基于 MDL / BIC 准则确定最优门限数

4. 各区制参数估计
   └─ OLS / WLS 估计各区制系数
```

---

## 依赖包

```r
library(MTE)      # LAD-Lasso 实现
library(nloptr)   # 全局优化
library(tseries)  # 时间序列
library(fGarch)   # GARCH 模型
library(VGAM)     # 拉普拉斯分布
library(moments)  # 统计矩
```

---

## 快速开始

### 1. 模拟数据

```r
source("Sim_two_regime_data.r")

# 模拟两区制 GARCH 过程
sim_result <- simulate_two_regime_data(
  n = 1000,
  rept0 = 1,
  rho = list(seq1 = c(1e-4, 0.96), seq2 = c(1e-5, 0.36)),
  theta = c(0),
  sigma0 = 1,
  lag.d = 1,
  dist = "norm"
)
```

### 2. 估计门限和参数

```r
source("Estimation_TARp_Lasso.r")

result <- est.LARS(
  Reg.Var = sim_result,
  kMax = 10,       # 最大门限数
  M.lag = 1,       # 最大 AR 滞后阶
  lag.d = 1,       # 门限滞后
  int = 1,         # 是否包含截距
  gap0 = 3,        # 门限最小间隔
  lambdaT = 1.5   # MDL 惩罚参数
)

# 结果包含：
# result$A  -- 估计的门限值
# result$B  -- 各区制回归系数
# result$C  -- 各区制波动率参数
```

### 3. 波动率预测

```r
# 使用自动选择的门限进行波动率预测
sigma.est <- volatility_autoselect(
  y.lag.d = res1_fit[i - lag.d],
  threshold = result$A,
  C = result$C
)
```

---

## 主要函数参考

### `simulate_two_regime_data()`

模拟多区制门限 GARCH 过程。

**参数：**
- `n`: 样本量
- `rept0`: 模拟次数
- `rho`: 各区制参数列表 (omega, alpha, beta)
- `theta`: 门限值向量
- `lag.d`: 门限滞后阶
- `dist`: 误差分布 ("norm", "t", "skewt", "laplace")

**返回值：** 包含收益率 `r`、条件方差 `sigma2`、门限 `threshold`、参数 `para`

---

### `est.LARS()`

基于 Group LARS 的 TAR-Lasso 估计。

**参数：**
- `Reg.Var`: 数据对象（包含 r, para, threshold）
- `kMax`: 最大允许门限数
- `M.lag`: 最大 AR 滞后阶
- `lag.d`: 门限滞后阶
- `int`: 是否包含截距 (0/1)
- `gap0`: 门限间隔（加速搜索）
- `lambdaT`: MDL 惩罚参数

---

### `LADLASSO_correct()`

两阶段 LAD-LASSO 门限识别。

**参数：**
- `y`: 收益率序列
- `lag.d`: 门限滞后阶

**返回值：**
- `A`: 估计的门限值
- `B`: 门限个数
- `C`: 各区制波动率参数

---

## 评估指标

代码中实现了多种波动率预测评估指标：

- **MSE** (均方误差)
- **MAE** (平均绝对误差)
- **QLIKE** (对数似然损失)

---

## 参考文献

- Yuan, M., & Lin, Y. (2006). Model selection and estimation in group Lasso. *JRSSB*
- Tong, H. (1990). *Non-linear Time Series: A Dynamical System Approach*
- Joe, H. (2006). Generating random correlation matrices based on partial correlations

---

## 注意事项

1. **数据要求**：建议使用收益率序列（非原始价格）
2. **门限间隔**：`gap0` 参数影响计算速度和结果，过小可能过拟合
3. **分布选择**：拉普拉斯分布更适合金融数据的厚尾特征
4. **滚动预测**：实证分析中通常使用滚动窗口更新估计

---

*本项目用于学术研究，代码基于 R 语言实现。*
