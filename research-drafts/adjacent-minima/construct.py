"""Produce and certify visits without scanning slices. Only integer arithmetic."""
from math import isqrt

C = 10**6
ONE = (1, 0, 0, 0)


def mul(u, v):
    """Product in Z[sqrt(2), sqrt(3)], ordered by bitmask."""
    c = [0] * 4
    for i, x in enumerate(u):
        for j, y in enumerate(v):
            c[i ^ j] += (1, 2, 3, 6)[i & j] * x * y
    return tuple(c)


def sign_pair(a, b, d):
    """Sign of a+b*sqrt(d) for nonsquare d."""
    if a*b >= 0:
        return (a+b > 0) - (a+b < 0)
    return (1 if a > 0 else -1)*(1 if a*a > d*b*b else -1)


def unit(S):
    # Select the last power below S^(k/12) in the positive embedding.
    f = g = ONE
    for i, d, a, b, k in ((1, 2, 1, 1, 5), (2, 3, 2, 1, 5), (3, 6, 5, 2, 1)):
        n = a*a-d*b*b
        assert abs(n) == 1
        x, y = 1, 0
        target = S**k
        while True:
            # Compare the twelfth power to target, using pairs.
            X, Y = x*a+d*y*b, x*b+y*a
            u, v = X, Y
            for _ in range(11):
                u, v = u*X+d*v*Y, u*Y+v*X
            if sign_pair(u-target, v, d) > 0:
                break
            x, y = X, Y
        m = x*x-d*y*y
        assert abs(m) == 1
        f = mul(f, tuple(x if j == 0 else y if j == i else 0 for j in range(4)))
        g = mul(g, tuple(x*m if j == 0 else -y*m if j == i else 0 for j in range(4)))
    assert mul(f, g) == ONE
    return f, g


def head(S, x, terminal):
    """Return an actual parent slice and its three free integer coordinates."""
    assert 10**96 <= S and 0 <= x and x**12 <= S
    scale = 10**30*S**4
    a, b, c = (isqrt(d*scale**2) for d in (2, 3, 6))
    slope = C*scale if terminal else C*scale-2*(2*a+3*b+6*c)
    T = 3*slope*S*S+S*scale//2
    f, g = unit(S)
    # Target coefficients in the power basis, times 36*scale.
    target = (36*T, 18*a*T//scale-9*c*x, 12*b*T//scale-4*c*x,
              6*c*T//scale+c*x)
    t, u, v, w = mul(f, tuple((r+18*scale)//(36*scale) for r in mul(target,g)))
    z = 2*u, 3*v, 6*w
    # Independent interval guard. Every radical approximation is low by <1/scale.
    assert abs(t*scale-T) + 100*S**2 <= S*scale//2
    assert S <= t <= 4*C*S**2 and all(0 <= q <= 4*t for q in z)
    # E = 6*scale*e with coordinate errors at most 6*t+3*x.
    E = tuple(6*(scale*q-root*t)+k*c*x
              for q, root, k in zip(z, (a,b,c), (3,2,-1)))
    err = 6*t+3*x
    assert (max(map(abs,E))+err)*1000 <= 6*scale
    normal = b*E[0]+a*E[1]-scale*E[2]
    bound = abs(normal)+abs(E[0])+abs(E[1])+5*scale*err
    assert bound**3*S**2 <= (6*scale**2)**3
    return t, z


def visit(outputs, gap=1):
    """Build the blocks in reverse. The returned order starts at the outer slice."""
    S = max(10**96, gap, *(x**12 for x in outputs))
    blocks = []
    for x in reversed(outputs):
        t,z = head(S, x, not blocks)
        blocks.append((t, z, x, S))
        S = t
    return blocks[::-1]


if __name__ == "__main__":
    for xs in [[0], [1], [2, 3], [0, 7, 1], [10**10, 9, 0, 8]]:
        trace = visit(xs)
        assert [v[2] for v in trace] == xs
        assert all(v[3] == w[0] for v,w in zip(trace,trace[1:]))
        print(xs, "outer parameter bits", trace[0][0].bit_length())
