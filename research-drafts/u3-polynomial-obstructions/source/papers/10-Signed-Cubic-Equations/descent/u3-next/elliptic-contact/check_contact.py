"""Exact polynomial checks for the two-derivative bound on U3."""

import sympy as s


def check_identity(value):
    assert s.cancel(value) == 0


x, y, z = s.symbols("x y z")
X, q = s.symbols("X q")
F = X**3 - 3 * X + q
L = 2 * z + y
check_identity(
    F.subs({X: 18 * x + 1, q: 974 + 243 * y**3}) - 243 * y * L**2
    - 972 * (6 * x**3 + x**2 + 1 - y * z * (y + z))
)

E, G, C = X**2 - 1, X**2 - 4, q - X**3 + 3 * X
P = -5 * X**4 / 18 + 7 * X**2 / 6 - q * X / 9 - s.Rational(2, 3)
check_identity(P + G * E / 6 + X * F / 9)
check_identity(q**2 - 4 - G * E**2 - C * F)
# The Picard–Fuchs identity after multiplication by Y^5.
check_identity(
    s.diff(P, X) * F - 3 * P * s.diff(F, X) / 2
    - 3 * (q**2 - 4) / 4 + q * F - 5 * F**2 / 36
)

# Use Y, Y', Y'' in place of sqrt(243y) times L, V, W.
Y, V, W, A, B, h, j = s.symbols("Y V W A B h j")
left = Y * (
    Y * (C * (B * h - A * j) + A * h**2 - 3 * E * A**2 * h / 2)
    + 2 * G * E * (h * W - j * V) / 3
    + 2 * X * h * (3 * E * A - h) * V / 9
)
right = (q**2 - 4) * (B * h - A * j) + 2 * q * A * h**2 + (
    h**3 * P - (q**2 - 4) * (3 * E * A**2 * h / 2 + A * h**2)
) / F
jet = {
    q: Y**2 - X**3 + 3 * X,
    h: 2 * Y * V - 3 * E * A,
    j: 2 * (V**2 + Y * W) - 6 * X * A**2 - 3 * E * B,
}
check_identity((left - right).subs(jet))

k, ell, g = s.symbols("k ell g")
m = 3 * ell
for shift in (0, 1):
    # Ordinary derivatives have shift 1 and logarithmic ones shift 0.
    coefficient = (
        k * (k - shift) * m - k * m * (m - shift)
        + 2 * k * m**2 - 5 * m**3 / 18 - 3 * k**2 * m / 2
    )
    check_identity(coefficient + m * (k - ell) * (k - 5 * ell) / 2)
    check_identity(
        3 * m + (ell + 2 * g) - 3 * shift - ell - (ell + 3 * g)
        - (8 * ell - g - 3 * shift)
    )
print("Normalization, Picard–Fuchs identity, jet cancellation and degrees verified.")
