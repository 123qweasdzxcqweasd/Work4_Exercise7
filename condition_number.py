"""用幂法和反幂法计算第 7 题中实对称矩阵的二范数条件数。"""

import numpy as np


A = np.array(
    [
        [5, -1, 1],
        [-1, 2, 0],
        [1, 0, 3],
    ],
    dtype=float,
)


def power_iteration(
    matrix: np.ndarray,
    *,
    inverse: bool = False,
    tol: float = 1e-12,
    max_iter: int = 1000,
) -> tuple[float, int]:
    """从第一个标准基向量出发，返回原矩阵的特征值估计和迭代次数。"""
    u = np.zeros(matrix.shape[0])
    u[0] = 1.0

    for k in range(1, max_iter + 1):
        if inverse:
            # 反幂法通过求解线性方程组得到下一步的方向。
            y = np.linalg.solve(matrix, u)
        else:
            y = matrix @ u

        norm_y = np.linalg.norm(y)
        if norm_y == 0:
            raise ValueError("迭代产生了零向量，无法归一化。")
        u = y / norm_y

        # 两种方法都用原矩阵的瑞利商，因此反幂法的结果无需再取倒数。
        Au = matrix @ u
        eigenvalue = float(u @ Au)
        residual = np.linalg.norm(Au - eigenvalue * u)
        if residual < tol:
            return eigenvalue, k

    raise RuntimeError(f"迭代 {max_iter} 次后仍未达到残差要求。")


def main() -> None:
    lambda_1, k1 = power_iteration(A)
    lambda_3, k3 = power_iteration(A, inverse=True)
    kappa_2 = abs(lambda_1) / abs(lambda_3)

    print(f"lambda_1 = {lambda_1:.12f}  (power method, {k1} iterations)")
    print(f"lambda_3 = {lambda_3:.12f}  (inverse power method, {k3} iterations)")
    print(f"kappa_2(A) = {kappa_2:.12f}")


if __name__ == "__main__":
    main()
