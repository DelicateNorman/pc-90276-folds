"""The two spinor components, scalar cutoff and independent sign checks."""

from sympy import I, Matrix, symbols, simplify, conjugate, zeros

a, b, w, h, k, l, m, n, ax, ay, q = symbols("a b w h k l m n ax ay q", real=True)
# At a point choose the root a+i b freely; h=w'(d), k=d_xx, l=d_xy, m=d_yy.
u = a + I * b
f = a * a + b * b
dx = (a * a - b * b) / w
dy = 2 * a * b / w
assert simplify(dx * dx + dy * dy - (f / w) ** 2) == 0


def root_derivative(r, s, t):
    # real inverse Jacobian of (a,b) -> (a^2-b^2,2ab)
    fx = h * r * dx + w * s
    fy = h * r * dy + w * t
    return ((a * fx + b * fy) + I * (-b * fx + a * fy)) / (2 * f)


ux = root_derivative(dx, k, l)
uy = root_derivative(dy, l, m)
mass = (k + m) * w / (2 * f) + h * f / (2 * w**2)
sx = Matrix([[0, 1], [1, 0]])
sy = Matrix([[0, -I], [I, 0]])
sz = Matrix([[1, 0], [0, -1]])


def spin(z, phase=I):
    return Matrix([phase * conjugate(z), z])


def H(c, phase=I):
    return (
        -I * sx * spin(ux, phase)
        - I * sy * spin(uy, phase)
        + c * mass * sz * spin(u, phase)
    ).applyfunc(simplify)


assert H(1) == zeros(2, 1)
print("arbitrary real symmetric Hessian: both spinor equations vanish")
for c, phase in [(-1, I), (2, I), (1, -I), (1, 1)]:
    damage = H(c, phase).subs({a: 2, b: 1, w: 3, h: 1, k: 3, l: 2, m: 5})
    assert damage != zeros(2, 1)
print("wrong sign, factor and phases rejected: 4")
error = -I * (ax * sx + ay * sy) * spin(u)
assert simplify((error.adjoint() * error)[0] - 2 * f * (ax**2 + ay**2)) == 0
print("cutoff residual squared = 2 f |grad cutoff|^2")
v = symbols("v", real=True)
A = 3 * v**2 - 2 * v**3
assert simplify(A.subs(v, 1 - v) + A) == 1
assert simplify(A.diff(v) - 6 * v * (1 - v)) == 0
print("cubic cutoff value and slope checks passed")
