"""Exact identities in the preliminary reductions. Run with Python and SymPy."""
import unittest
from itertools import product
from sympy import Matrix, expand, symbols


class Reductions(unittest.TestCase):
    def test_affine(self):
        t, z, u, w = symbols("t z u w")
        for a, b in [(2, 4), (6, -3), (1, 0)]:
            for i in range(4):
                for j in range(4-i):
                    h = t**i * z**j
                    transformed = expand(a**3 * h.subs(t, (u-b)/a))
                    remainder = transformed.subs(u, 0)
                    k = expand((transformed-remainder)/u)
                    v = -a**3*w-k
                    defect = (u*v-remainder).subs(u, a*t+b)
                    self.assertEqual(expand(defect + a**3*(h+(a*t+b)*w)), 0)

    def test_zero_divisor(self):
        # 2t+4=0 allows every w when H=t^3+z vanishes.
        for z, w in product(range(7, 10), range(-3, 4)):
            v = -8*w-48  # K(0) for (u-4)^3 + 8z
            self.assertEqual(0*v == -64+8*z, (-2)**3+z == 0)
            self.assertEqual(-(v+48)//8, w)

    def test_ternary_cosets(self):
        x, a, b, c = symbols("x a b c")
        y = Matrix([a, b, c])
        ell = Matrix([x+1, 2*x, -3])
        for sign in (-1, 1):
            A = Matrix([[2, 1, 0], [1, 3, 0], [0, 0, 2*sign]])
            d = abs(A.det())
            u = d*A.inv()*ell
            v = d*y+u
            q = lambda r: r.dot(A*r)
            h = x**3-2*x+5
            target = q(u)-d**2*h
            self.assertEqual(expand(q(v)-target-d**2*(q(y)+2*ell.dot(y)+h)), 0)
            self.assertEqual((v-u)/d, y)
        # Dropping the coset can introduce a false witness.
        self.assertEqual(1**2 + 0**2 + 0**2, 1)
        self.assertTrue(all(sum(x*x for x in r) % 4 != 1
                            for r in product((0, 2), repeat=3)))


if __name__ == "__main__":
    unittest.main()
