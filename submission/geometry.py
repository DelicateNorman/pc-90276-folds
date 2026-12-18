"""Independent profile and recursion diagnostics, not a discretized proof."""

import mpmath as mp
from fractions import Fraction as Q
from math import isqrt

mp.mp.dps = 100
Z = mp.mpf(0)


def clip(x):
    return max(Z, min(1, x))


def step(x):
    z = clip(x)
    return z * z * (3 - 2 * z)


def sample(power):
    R = mp.mpf(2) ** power
    H = mp.sqrt(R)
    W = mp.sqrt(H)
    U = mp.sqrt(W)
    B = R - 10 * H

    # Integrate the square of interpolated sqrt(T') by its exact cubic primitive.
    def T(r, c):
        if r < 0:
            return -T(-r, c)
        if r < B:
            return r / R
        y = B / R
        A = mp.sqrt(c)
        for i, j, x, z in [
            (0, 1, 1 / H, 1 / H),
            (1, 3, 1 / H, A),
            (3, 7, A, A),
            (7, 9, A, 1 / W),
            (9, 10, 1 / W, 1 / W),
        ]:
            u = clip(((r - B) / H - i) / (j - i))
            b = x + (z - x) * u
            y += H * (j - i) * u * (x * x + x * b + b * b) / 3
        return y

    c = mp.findroot(lambda b: T(R, b) - H, (mp.mpf(1) / 16, mp.mpf(1) / 4))
    assert 1 / 16 < c < 1 / 4
    assert abs(T(R, c) / H - 1) < mp.mpf("1e-80")
    ell = mp.log(R)
    a = W + 40 * U
    P = W + 60 * U + ell

    # Local coordinates: x is displacement from one cell center.
    def g(x):
        if x < 0:
            return -g(-x)
        if x <= a:
            return x / U
        r = min(x - a, ell)
        return (a + (R * (-mp.expm1(-r)) - r) / (R - 1)) / U

    def d(x, r, sign):
        t = (abs(r) - B) / H
        xi = 1 - step((abs(x) - W - U) / (30 * U))
        return (
            T(r, c)
            - sign * g(x) * (1 - step((t - 4) / 2))
            - r / R * xi * (1 - step(4 * t - 1))
        )

    # Traces including corners, in both orientations.
    for sign in [-1, 1]:
        for x in [-W, -W / 3, W / 2, W]:
            for r in [-B, -B / 5, B]:
                assert abs(d(x, r, sign) + sign * x / U) < mp.mpf("1e-75")
                assert abs(mp.diff(lambda t: d(x, t, sign), r)) < mp.mpf("1e-75")
                assert abs(mp.diff(lambda t: d(t, r, sign), x) + sign / U) < mp.mpf(
                    "1e-75"
                )
    assert abs(d(W, B, -1) - d(W, B, 1)) > U
    assert abs(d(W, B, 1) + B / R + W / U) > mp.mpf(".5")  # no correction
    print(
        "R=2^%d, b=%s; both orientations match, two trace errors detected"
        % (power, mp.nstr(c, 10))
    )

    # Direct numerical partials in interiors of smooth pieces, including
    # the exponentially small end of the ramp and two simultaneous cutoffs.
    xs = [
        W / 2,
        W + U * 7,
        W + U * 16,
        W + U * 30,
        a + ell / 5,
        a + ell - mp.mpf(".001"),
        P - 1,
    ]
    rs = [B / 2] + [
        B + H * t for t in (0.125, 0.375, 0.75, 1.25, 2.75, 3.5, 4.25, 5.5, 8.5, 9.5)
    ]
    lo = 1
    hi = Z
    samples = 0
    for sign in (-1, 1):
        for x in xs:
            for r in rs:
                dx = mp.diff(lambda t: d(t, r, sign), x)
                dy = mp.diff(lambda t: d(x, t, sign), r)
                lap = mp.diff(lambda t: d(t, r, sign), x, 2) + mp.diff(
                    lambda t: d(x, t, sign), r, 2
                )
                grad = mp.hypot(dx, dy)
                val = d(x, r, sign)
                M = lap / (2 * grad) - val * grad / mp.hypot(1, val)
                lo = min(lo, grad)
                hi = max(hi, abs(M))
                samples += 1
                assert 0 < grad <= 3 and abs(lap) < 8 * grad
                if x > W and r < B:
                    assert abs(val) >= U / 2
                if x == P - 1 and sign < 0:
                    assert abs(val) >= U / 2
    print(
        "  %d curved samples: min grad=%s max |M|=%s"
        % (samples, mp.nstr(lo, 7), mp.nstr(hi, 7))
    )
    # At a plateau, the values must coincide on the high-weight side.
    for sigma in [-1, 1]:
        for side in [-1, 1]:
            qleft = (1 + sigma * side) / 2
            qright = 1 + (1 - sigma * side) / 2
            assert (qleft == qright) == (sigma == side)
        # Locate the d=0 arc on the join. Failing to reverse the next cell
        # would incur a unit jump in units of the increment J here.
        lo, hi = B, B + 4 * H
        for _ in range(140):
            mid = (lo + hi) / 2
            if T(mid, c) < g(P):
                lo = mid
            else:
                hi = mid
        assert abs(d(P, sigma * mid, sigma)) < mp.mpf("1e-12")
        left = (1 + sigma * sigma) / 2
        assert left == 1 + (1 - sigma * sigma) / 2
        assert left != 1 + (1 + sigma * sigma) / 2


def tree():
    # Integer powers keep the full number of cells, even at very deep scales.
    # Round log R *up* for a lower estimate on the occupied fraction.
    for depth in (1, 2, 3, 4):
        R = 2 ** (32 * 4**depth)
        L = R**4
        ratio = Q(1)
        for i in range(depth):
            B = R - 10 * isqrt(R)
            W = isqrt(isqrt(R))
            Pupper = W + 60 * isqrt(W) + R.bit_length()
            n = (L - 4 * R) // (2 * Pupper)
            assert W**4 <= 2 * B <= 2 * W**4
            assert 2 * Pupper * n <= L - 4 * R
            ratio *= Q(n * 4 * W * B, 2 * R * L)
            R, L = W, 2 * B
        assert R == 2**32 and Q(99, 100) < ratio <= 1
        print(
            "depth",
            depth,
            "area fraction lower estimate %.12f" % float(ratio),
            "upper rescaling %.12f" % float(1 / ratio),
        )


if __name__ == "__main__":
    for k in (80, 128, 192):
        sample(k)
    tree()
