"""Exact sup-norm minima, with independent integral-basis and box certificates."""
from itertools import product
from sympy import Matrix, eye, floor

DATA = [
    ((16852584801875,20167801990609,-28496089784237),12906),
    ((-783954692511,1797526169071,-838276125548),8821),
    ((-15985616853,84362449981,70438064692),2551),
]

def minimum_plane(point, ceiling):
    original = eye(3).row_join(Matrix(point))
    basis = original.lll()
    change = basis[:, :3]
    assert abs(change.det()) == 1 and basis == change * original
    right_inverse = basis.T * (basis * basis.T).inv()
    assert basis * right_inverse == eye(3)
    bounds = tuple(int(floor(ceiling * sum(abs(v) for v in col)))
                   for col in (right_inverse[:, j] for j in range(3)))
    assert len(bounds) == 3
    planes = []
    for coeff in product(*(range(-b, b + 1) for b in bounds)):
        vector = tuple(Matrix([coeff]) * basis)
        if vector == (0,0,0,0) or next(v for v in vector if v) < 0:
            continue
        height = max(map(abs, vector))
        if height <= ceiling:
            assert sum(x*v for x,v in zip(point,vector)) == vector[3]
            planes.append((height,vector))
    height = min(planes)[0]
    return bounds, [v for h,v in planes if h == height], height

def cofactor_examples():
    f = lambda x: x**3 + x*x - 2*x - 1
    assert f(94) == 673*1247
    assert 673*(63**2 + 1000*(94-96)**2 - 96**2) + f(94) == 0
    g = lambda x: 8*x**3 + 16*x + 1
    assert g(17) % 19 == 0
    for k in range(-100,101):
        u = 17+19*8*k
        l, rem = divmod(g(u),19)
        assert rem == 0 and l % 8 == 3
    # Repeated root: division by a squarefree cofactor need not remove the prime.
    assert (5**2)//5 % 5 == 0

def local_densities():
    for p in (3,5,7,11,13,17,19,23,31):
        for x in range(p):
            if x and (3*x-1) % p:
                continue
            a = 2 if x == 0 else -53
            roots = sum((k*k-a) % p == 0 for k in range(p))
            count = sum(((3*x-1)*y*y+x*z*z-x**3+2) % p == 0
                        for y in range(p) for z in range(p))
            assert count == p*roots


def extreme_rank_test():
    from sympy import zeros
    residual = zeros(25)
    for i in range(12):
        residual[i, i] = 1
    coefficients = eye(25)[12:18, :]
    fixed = Matrix.hstack(*residual.col_join(coefficients).nullspace())
    assert fixed.shape == (25, 7)
    assert fixed.T * eye(25) * fixed == eye(7)


def linear_residual_test():
    for b in range(-128, 129):
        for l in range(1, 36, 2):
            assert l*l*(4*(2*b-1)**2-1)+b > 0
    # Check representative prime powers independently of the four-square proof.
    for modulus in (8,16,27,49,121):
        squares = {v*v % modulus for v in range(modulus)}
        two = {(u+v) % modulus for u in squares for v in squares}
        assert any((-3-u) % modulus in two for u in two)


if __name__ == '__main__':
    for point,ceiling in DATA:
        print(minimum_plane(point,ceiling))
    cofactor_examples()
    local_densities()
    extreme_rank_test()
    linear_residual_test()
