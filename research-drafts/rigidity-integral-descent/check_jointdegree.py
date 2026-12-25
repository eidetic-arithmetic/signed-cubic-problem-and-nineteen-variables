"""Exact small-box tests for Section 60. All objectives scaled by n+1."""
from itertools import product


def base(t, u):
    D = len(u)+1
    return sum(D*(2*a**3+24*a*a-6*b*a)+a for a, b in zip(u, (t,)+u))


def defect(u):
    return tuple(p+q-v*v-8*v for p, v, q in zip(u, u[1:], u[2:]+(0,)))


def check(t, n, M=10000, K=10**12):
    D = n+1
    a = min(product(range(t+1), repeat=n), key=lambda u: base(t, u))
    X = defect(a)
    signed = lambda y: y[0]**3-5*y[-1]**2+2*y[0]*y[-1]+1
    B = K*t*base(t, a)-D*M*(a[0]+1)*sum(x*x for x in X)
    found = 0
    for i in range(t+1):
        s = i+1
        for tail in product(range(s), repeat=n-1):
            u = (i,)+tail
            E = defect(u)
            cost = K*t*base(t, u)
            for y in product(range(-10*s, 10*s+1), repeat=n-1):
                v = cost+D*M*s*sum(z*(z-2*r) for z, r in zip(y, E))
                gap = v-B
                other = gap+D*(signed(y)-signed(X))
                if (u, y) == (a, X):
                    assert gap == other == 0
                    found += 1
                else:
                    assert min(gap, other) > 0
    assert found == 1


def reverse():
    count = 0
    for x in product(range(-2, 3), repeat=3):
        for L in (8, 9, 10):
            a = [L, 0]
            for z in reversed(x):
                a.insert(0, a[0]**2+8*a[0]-a[1]+z)
            t, u = a[0], tuple(a[1:-1])
            assert defect(u) == x[1:]
            for j in range(3):
                for step in (-1, 1):
                    v = u[:j]+(u[j]+step,)+u[j+1:]
                    assert base(t, v) > base(t, u)
            count += 1
    return count


if __name__ == "__main__":
    for t in range(1, 17):
        check(t, 2)
    for t in range(1, 6):
        check(t, 3)
    print("21 exhaustive boxes with both objectives,", reverse(), "reverse chains")
