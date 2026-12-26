"""No F_7 polynomial arc at the given flex through degree nine. Requires python-flint."""
from collections import Counter
from itertools import product
from flint import nmod_poly

p = 7


def P(*coefficients):
    return nmod_poly(list(coefficients), p)


def F(x):
    return (6*x + 1)*x*x + 1


def representative(values, scales, shifts):
    return all(values <= tuple(values[(a*i+b)%p] for i in range(p))
               for a in scales for b in shifts)


def levels():
    T = P(0, 1)
    kernel = T**p - T
    basis = [1-(T-i)**(p-1) for i in range(p)]
    allowed = sorted({x for x,y,z in product(range(p), repeat=3)
                      if (F(x)-y*z*(y+z)) % p == 0})
    assert allowed == [0, 1, 4, 5]
    assert all(F(x) % p for x in range(p))
    for values in product(allowed, repeat=p):
        if not representative(values, [1,-1], [0]):
            continue
        X = sum((v*w for v,w in zip(values,basis)), P())
        assert all(X(i) == v for i,v in enumerate(values))
        # Degree eight. Depress the polynomial, normalize its leading
        # coefficient up to squares and allow reflection.
        yield X + T*kernel
        yield X + 3*T*kernel
        # At degree seven reflection may alter the normalized leading
        # coefficient. Generate both signs, modulo translations.
        if representative(values, [1], range(p)):
            yield X + kernel
            yield X - kernel
        # Lower degrees. Use the full affine group on the arguments.
        if X.degree() > 0 and representative(values, range(1,p), range(p)):
            yield X


def square_test(Q):
    degree = Q.degree()
    assert degree >= 0 and degree % 2 == 0
    leading = next((i for i in (1,2,3) if Q[degree] == i*i % p), None)
    if leading is None:
        return False
    coeffs = [leading]
    inv = pow(2*leading, -1, p)
    for j in range(1,degree//2+1):
        tail = sum(coeffs[i]*coeffs[j-i] for i in range(1,j))
        coeffs.append(inv*(int(Q[degree-j])-tail) % p)
    return P(*reversed(coeffs))**2 == Q


def verify():
    counts, divisors, tests = Counter(), Counter(), Counter()
    T = P(0,1)
    X, Y, L = 3*T**3+1, 3*T**3+3*T+3, T**3+6*T+1
    assert Y*(L**2-Y**2) == 4*F(X)
    assert square_test(L**2)
    for n in range(1,10):
        for u in range(1,p):
            assert square_test((u*T**n + T**(n-1))**2)
    for X in levels():
        k = X.degree()
        counts[k] += 1
        A = F(X)
        unit, factors = A.factor()
        slot_degrees = {3*k-2*d for d in (3,6,9) if k < d and 3*k >= 2*d}
        monic = [P(1)]
        for factor, multiplicity in factors:
            assert factor.degree() % 3 == 0
            monic += [D*factor**j for D in monic for j in range(1, multiplicity+1)
                      if D.degree()+j*factor.degree() <= 6]
        for D in monic:
            if D.degree() not in slot_degrees:
                continue
            divisors[k] += 1
            for unit in (1,3):
                Y = unit*D
                Q = Y**2 + 4*(A//Y)
                assert A%Y == P()
                tests[k] += 1
                assert not square_test(Q), (X,Y,Q)
    print("degree, levels, monic divisors, square tests")
    for k in sorted(counts):
        print(k, counts[k], divisors[k], tests[k])
    assert sum(tests.values()) == 41478


if __name__ == "__main__":
    verify()
