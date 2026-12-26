"""Independent symbolic determinant and joint Hessian test."""

import sympy as s
from four import P, a, y, t, need

z = s.symbols("z", positive=True)
# z=exp(-first gap). The full length is log(4).
K = s.Matrix(
    [
        [1, z, s.Rational(1, 4) / z, s.Rational(1, 4)],
        [z, 1, 1 / (4 * z * z), 1 / (4 * z)],
        [1 / (4 * z), 1 / (4 * z * z), 1, z],
        [s.Rational(1, 4), 1 / (4 * z), z, 1],
    ]
)
b = s.Rational(1, 2) - a
T = K * s.diag(a, b, b, a)
H = s.eye(4) + s.I * t * T
D = s.cancel(H.det(method="berkowitz"))
need(s.cancel(z**8 * (D * D.subs(t, -t) - 2) - P.as_expr().subs(y, z * z)) == 0)
print("four-screen determinant verified by exact matrix expansion")
Q = s.cancel(D * D.subs(t, -t)).subs(t, s.Rational(713, 500))


# d/dx=-z d/dz. Evaluate entries of Hessian log(Q)/2 at z=sqrt(3)/2.
def value(expr):
    return s.cancel(expr.subs({a: s.Rational(1, 8), z: s.sqrt(3) / 2}))


U = value(Q)
A = value(Q.diff(a))
X = value(-z * Q.diff(z))
AA = value(Q.diff(a, a))
AX = value(-z * Q.diff(z, a))
XX = value(z * z * Q.diff(z, z) + z * Q.diff(z))
det = ((AA * U - A * A) * (XX * U - X * X) - (AX * U - A * X) ** 2) / (4 * U**4)
need(-s.Rational(351, 1000) < det < -s.Rational(350, 1000))
need(all(value(sum(row)) < s.Rational(2, 3) for row in T.tolist()))
print("joint Hessian determinant below -0.350 inside the operator norm bound")
