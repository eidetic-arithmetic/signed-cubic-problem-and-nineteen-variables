"""Direct coefficient checks for the Cartier tests over F7."""

from sympy import Poly, symbols

T = symbols("T")
t = Poly(T, T, modulus=7)


def F(x):
    return 6*x**3 + x**2 + 1


def cartier(H):
    return Poly.from_dict({((i-6)//7,): c for (i,), c in H.terms() if i % 7 == 6},
                          T, modulus=7)


assert (F(t)**4).nth(6) == 3
assert (t**4 * (t+1)**4).nth(6) == -1
for x in [t, t**2+2*t+3, t**7+t**3+2]:
    for r in [1, 7]:
        D = F(x)**((r-1)//3)
        B = D**2*x.diff()
        assert B and cartier(F(x**r)**4 * B) == 3*B

for u, v in [(t, t+1), (t**3+t+5, t**7+4), (t**2+2, t**3+1)]:
    P = u*v*(u+v)
    J = v*u.diff() - u*v.diff()
    for s in [1, 7]:
        b = t**2+5
        D = b * P**((s-1)//3)
        y, z = b*u**s, b*v**s
        B = D**2*J
        target = y*z*(y+z)
        assert B and cartier(target**4 * B) == -B
        Y, Z = D*u, D*v
        assert Y*Z*(Y+Z) == target and Z*Y.diff()-Y*Z.diff() == B
        for H in [Y, Z]:
            assert cartier(H*B*target**6) == H*B

# A nonflex polynomial solution. The two extraction identities hold
# independently of the direction at infinity.
x, y = 3*t**3+1, 3*t**3+3*t+3
z = 4*(t**3+6*t+1-y)
assert y*z*(y+z) == F(x)
J = z*y.diff() - y*z.diff()
assert J and cartier(F(x)**4 * J) == -J
print("Cartier eigenvalues and separate Frobenius powers verified.")
