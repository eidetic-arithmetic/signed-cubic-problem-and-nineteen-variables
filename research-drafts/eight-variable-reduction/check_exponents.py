"""Audit arithmetic in the three nine-variable research drafts.

Run with Python 3 and assertions enabled. This checks the exponent
calculations given the dimension and moment bounds in the text.
It neither establishes the geometric inputs nor verifies the proofs.
"""
from fractions import Fraction as F
from itertools import product


def first_dim(u, singular, determinant):
    if determinant:
        smooth = [0, 0, 0, 0, 5, 5, 7, 8, 8, 8][u]
        return min(smooth, 4, 9-u) if singular else smooth
    if singular:
        return min(4, 9-u, 2*u, (u+5)//2)
    return min(u+2, 7 if u < 7 else 8)


def mass2(e, u, singular, determinant, tightened=0):
    """Twice the maximum normalized local mass exponent before prime summation.

    A digit profile is nondecreasing. Dynamic programming keeps the largest
    mass at each possible last rank and number of tightened singular lifts.
    """
    a = (e+1)//3
    j = e - 3*a
    weight = {(u, 0): 2*(-6*a + j + first_dim(u, singular, determinant)) - u}
    # A tightened digit also obeys a new value or gradient equation.
    for i in range(1, a):
        new = {}
        for (old, used), value in weight.items():
            for h in range(old, 10):
                for extra in range(min(1, tightened-used)+1):
                    if extra and i == a-1:
                        continue
                    key = (h, used+extra)
                    dim = min(9 if singular and not extra else 8, h+3)
                    new[key] = max(new.get(key, -100000), value+2*dim-h)
        weight = new
    return max(v-j*h for (h, k), v in weight.items() if k == tightened)


def check_powers():
    cases = 0
    for determinant, singular, u in product([False, True], [False, True], range(10)):
        if determinant and singular and u == 0:
            continue
        dim = first_dim(u, singular, determinant)
        assert dim+F(9-u, 2) <= 9
        if singular:
            assert dim-F(u, 2) <= F(5, 2)
        for e in range(3, 37):
            a = (e+1)//3
            j = e-3*a
            extra = 0
            if determinant and singular:
                extra = min(sum(i < k or k < i < a-k for i in range(1, a-1))
                            for k in range(1, a+1))
                assert extra >= F(a-5, 2)
            observed = F(mass2(e, u, singular, determinant, extra), 2)
            if determinant:
                allowed = {4: -3, 5: F(1, 2), 8: 0}.get(e, -F(e, 100)-3*(j == 1))-1
            elif j == -1:
                allowed = -F(3, 2) if singular else -F(1, 2) if e == 5 else -1
            elif j == 0:
                allowed = -F(3, 2)
            else:
                allowed = -4 if u >= 6 else -3
            assert observed <= allowed, (determinant, singular, u, e, observed, allowed)
            cases += 1
    return cases


def check_sieve():
    geom = [0, 1, 2, 3, 5, 6, 8]
    cap = F(13, 2)
    for j in range(1, 7):
        charge = min(F(geom[j]-1), cap)/3
        assert charge-(F(j, 2)-1) >= F(1, 6)
    assert F(4-1, 3)-(F(4, 2)-1) == 0  # special rank-one determinant primes
    for rho in [[0, 3, 5, 6, 8], [0, F(11, 6), 3+F(1, 25), 5, 7]]:
        for j in range(1, 5):
            assert min(F(rho[j]), cap)/3-F(j, 2) >= F(1, 75)
    assert F(1, 9)-F(27, 100)*F(7, 18) > F(1, 1000)
    assert F(1, 2)-2*F(27, 100) == -F(1, 25)
    assert F(4, 3) < (3-F(11, 6))**2  # Vermeulen, degree three
    assert F(1, 5) < (F(1, 2)-F(1, 25))**2  # surface sections, degree five
    theta = F(1, 5000)
    assert -theta/20+(1-theta)*F(1, 10**7) < -F(1, 10**6)
    assert 2*theta-(1-theta)/1000 < -F(1, 10**6)


def check_short_sums():
    for e in range(3, 361):
        j = e-3*((e+1)//3)
        x = 1-F(e, 2)
        middle = x+F(2, 3)*(e//2-e%2)
        right = x+(e >= 5 and e%2 == 1)
        assert right+F(e, 20) < 0
        logD = (e == 5)*F(11, 20) - (j == 1)*F(3, 2)
        values = (x+2*logD, middle+F(4, 3)*logD, right+F(1, 2)*logD)
        assert max(values) <= (0 if e != 5 else -F(1, 10)), (e, values)
        if e == 5:
            assert values == (-F(2, 5), -F(1, 10), -F(9, 40))
    assert F(1, 2)-F(49, 50)*F(11, 20) < 0
    assert -2+F(49, 50)*F(3, 2) < 0


def check_critical_scale():
    assert 1+F(9, 3)+5-9 == 0
    for r in (6, 7, 9):
        # t = Y, with V/B = Y^(1/3)
        block = 1-F(r, 2)+F(r, 3)
        assert block == 1-F(r, 6)
        if r == 9:
            assert block+F(3, 12)+F(1, 100) < -F(1, 20)
        if r == 7:
            assert block+F(18, 1000) < 0
        if r == 6:
            assert block-F(1, 12)+F(1, 100) < -F(1, 20)
    assert 17-F(19, 10)-F(1, 2) == F(73, 5)
    assert F(73, 5)+3-18 == -F(2, 5)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use Python without -O to enable all checks.")
    cases = check_powers()
    check_sieve()
    check_short_sums()
    check_critical_scale()
    print(f"Passed {cases} mass checks through e = 36, short sums through e = 360,")
    print("sieve margins, real-scale exponents and linear-shift collision margins.")
