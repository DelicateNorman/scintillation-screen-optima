import numpy as np
from scipy.optimize import minimize, brentq


def softmax(x):
    z = np.exp(np.r_[x, 0] - max(0, max(x, default=0)))
    return z / z.sum()


def extract(a, n, L):
    p = softmax(a[: n - 1])
    d = L * softmax(a[n - 1 :])
    return np.r_[0, np.cumsum(d)], p, d


def func(a, n, L):
    x, p, d = extract(a, n, L)
    dist = x[:, None] - x
    K = np.exp(-abs(dist))
    B = K * np.sqrt(p[:, None] * p)
    eig = np.linalg.eigvalsh(B)
    t = brentq(lambda y: np.sum(np.log1p((y * eig) ** 2)) - np.log(2), 0, n + 1)
    V = t * t * B @ np.linalg.inv(np.eye(n) + t * t * B @ B)
    da = np.diag(V @ B)
    dx = -2 * np.sum(B * V * np.sign(dist), axis=1)
    dd = np.cumsum(dx[:0:-1])[::-1]
    g = np.r_[da - p * sum(da), dd * d - d * sum(dd * d) / L]
    denom = sum(da)
    return -np.log(t), np.r_[g[: n - 1], g[n:-1]] / denom


def solve(n, L):
    a = np.zeros(2 * n - 3)
    obj = minimize(
        func,
        a,
        args=(n, L),
        jac=True,
        method="BFGS",
        options=dict(gtol=1e-13, maxiter=1000),
    )
    val, g = func(obj.x, n, L)
    x, p, d = extract(obj.x, n, L)
    return [np.exp(-val), max(abs(g)), d, p]


def check(n, L):
    t, err, d, p = solve(n, L)
    x = np.r_[0, np.cumsum(d)]
    K = np.exp(-abs(x[:, None] - x))
    T = K * np.sqrt(p[:, None] * p)
    # Independently reconstruct T via the piecewise constant slopes joining the endpoints.
    s = 1 / (1 + np.exp(L - 2 * x))
    v = p / (s * (1 - s))
    edges = np.r_[0, s, 1.0]
    W = np.diff(edges)
    H = ((edges[1:, None] + edges[:-1, None]) / 2 > s).astype(float) - (1 - s)
    H *= np.sqrt(v)
    B = H.T @ (W[:, None] * H)
    need(abs(B - T).max() < 1e-10)
    need(abs(np.linalg.det(np.eye(n) + t * t * B @ B) - 2) < 1e-10)
    # Evaluate Im G on the screens and the common one-sided slope in each gap.
    R = np.linalg.inv(np.eye(n) + 1j * t * T)
    rootp = np.sqrt(p)

    def point(i, sgn):
        v = K[i] * rootp
        dv = -v * np.sign(x[i] - x)
        dv[i] = -sgn * rootp[i]
        return 1 - 1j * t * v @ R @ v, -1j * t * v @ R @ dv

    vals = [point(i, 1)[0] for i in range(n)]
    right = np.array([point(i, 1)[1].imag for i in range(n - 1)])
    left = np.array([point(i, -1)[1].imag for i in range(1, n)])
    b = -vals[0].imag
    D = right[0]
    need(err < 1e-7 and b > D > 0)
    need(
        max(abs(right + left)) < 1e-6
        and np.ptp(right) < 1e-6
        and np.ptp(np.imag(vals)) < 1e-6
    )
    need(max(abs(p - p[::-1])) < 1e-6 and max(abs(d - d[::-1])) < 1e-5)
    pred = np.full(n, D)
    pred[[0, -1]] = (b + D) / 2
    need(max(abs(t * p * np.real(vals) - pred)) < 1e-6)
    print("n,L,t", n, round(L, 6), round(t, 10), "slope and reversal checks passed")
    return t


def need(b):
    if not b:
        raise ArithmeticError("failed numerical diagnostic")


if __name__ == "__main__":
    for n in [2, 3, 4, 5, 8, 12]:
        for L in [0.3, np.log(4), 3.0]:
            t = check(n, L)
            if n == 4 and L == np.log(4):
                need(abs(t - 1.426042447598686) < 1e-10)
