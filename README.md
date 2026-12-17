# 用幂法与反幂法计算矩阵条件数

《数据科学与工程数学基础》第 4 次作业，第 7 题。

[Python 程序](condition_number.py) 分别用幂法和反幂法求出模最大、模最小的特征值，得到矩阵的二范数条件数 **3.4823**。

$$
A=\begin{bmatrix}
5 & -1 & 1 \\
-1 & 2 & 0 \\
1 & 0 & 3
\end{bmatrix}
$$

## 运行

在 `condition_number.py` 所在目录执行以下命令。唯一的第三方依赖是 NumPy。

```bash
python -m pip install numpy
python condition_number.py
```

使用 Python 3.12.14 和 NumPy 2.3.5 实测输出如下。

```text
lambda_1 = 5.651093408937  (power method, 38 iterations)
lambda_3 = 1.622797146027  (inverse power method, 53 iterations)
kappa_2(A) = 3.482316580832
```

## （i）用格尔施戈林圆盘定理证明上界

矩阵 $A$ 实对称，所有特征值均为实数。逐行求出圆盘半径，再取各圆盘与实轴的交集。

| 行 | 圆心 | 半径 | 实轴上的区间 |
| --- | ---: | ---: | --- |
| 1 | 5 | 2 | $[3,7]$ |
| 2 | 2 | 1 | $[1,3]$ |
| 3 | 3 | 1 | $[2,4]$ |

三个区间的并集是 $[1,7]$。按模从大到小排列特征值，有 $1\leq\lambda_3\leq\lambda_2\leq\lambda_1\leq7$。因此

$$
\kappa_2(A)=\frac{|\lambda_1|}{|\lambda_3|}\leq\frac{7}{1}=7.
$$

## （ii）用迭代法计算条件数

两次迭代均取 $u_0=(1,0,0)^{\mathsf T}$，最多迭代 1000 次。

1. **幂法**求模最大的特征值。每步计算 $y_k=Au_{k-1}$。
2. **反幂法**求模最小的特征值。每步用 `np.linalg.solve` 解 $Ay_k=u_{k-1}$。

每步将 $y_k$ 单位化，用原矩阵 $A$ 的瑞利商估计特征值。

$$
u_k=\frac{y_k}{\|y_k\|_2},\qquad
\rho_k=u_k^{\mathsf T}Au_k.
$$

当 $\|Au_k-\rho_k u_k\|_2<10^{-12}$ 时停止。反幂法也使用原矩阵计算瑞利商，所得估计值可直接用于下式。

$$
\kappa_2(A)\approx\frac{5.651093408937}{1.622797146027}
\approx 3.4823<7.
$$
