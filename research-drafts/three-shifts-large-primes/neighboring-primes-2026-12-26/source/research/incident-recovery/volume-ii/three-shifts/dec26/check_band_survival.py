"""Exact finite checks for band-survival.md, independent of asymptotic inputs."""
from fractions import Fraction as F
from math import comb, isqrt, prod


def verify_interpolation():
    count = 0
    for k in range(2, 13):
        delta = F(1, 100 * k**2)
        a, b = (1 - delta / 2) / k, (1 - delta / 4) / k
        assert delta < a < b < F(1, k)
        assert (k + 1) * a > 1 and 0 < 1 - k * b < 1 - k * a < delta
        assert (k - 1) * b + delta + F(1, 3*k) < 1
        nodes = [1-F(i+1, 100*k) for i in range(2*k+1)]
        weights = [1 / ((z-1)**k * prod(z-u for u in nodes if u != z))
                   for z in nodes]
        for j in range(3*k+1):
            assert sum(w * (z**j - sum(comb(j, r)*(z-1)**r for r in range(k)))
                       for w, z in zip(weights, nodes)) == (j == 3*k)
            count += 1
    return count


def prime(p):
    return p >= 2 and all(p % d for d in range(2, isqrt(p) + 1))


def verify_rows():
    inert = [p for p in range(7, 180) if prime(p) and p % 3 == 1
             and pow(2, (p-1)//3, p) != 1]
    band = [q for q in range(180, 300) if prime(q) and q % 3 == 2]
    for p in inert + band:
        for i in range(3):
            hits = [j for j in range(p) if ((108*j+3-i)//(3-i)) % p == 0]
            assert len(hits) == 1 and (108*hits[0]+3) % p == i
        assert sum(prod(108*j+3-i for i in range(3)) % p == 0
                   for j in range(p)) == 3
    # Telescoping at each named prime on actual rows, independent of cutoff sizes.
    rows = []
    one_site = [[] for _ in range(3)]
    for t in range(108*1000+3, 108*6000, 108):
        n = t*(t-1)*(t-2)//6
        rows.append((n, sum(n % p == 0 for p in band)))
        for i in range(3):
            m = (t-i)//(3-i)
            one_site[i].append((m, sum(m % p == 0 for p in band)))
    size = len(rows)
    z = F(99, 100)
    V = v = F(1)
    for p in inert:
        prev = sum(z**r for _, r in rows) / (size*V)
        diff = sum(z**r * (F(p, 3)*(n % p == 0) - 1)
                   for n, r in rows) / (size*V)
        old_one = [sum(z**r for _, r in part) / (size*v)
                   for part in one_site]
        before = prev - prod(old_one)
        one_site = [[(n, r) for n, r in part if n % p] for part in one_site]
        v *= 1 - F(1, p)
        new_one = [sum(z**r for _, r in part) / (size*v)
                   for part in one_site]
        rows = [(n, r) for n, r in rows if n % p]
        V *= 1 - F(3, p)
        after = sum(z**r for _, r in rows) / (size*V)
        assert prev - after == F(3, p-3)*diff
        corrected = diff - F(p-3, 3)*(prod(old_one)-prod(new_one))
        assert before - (after - prod(new_one)) == F(3, p-3)*corrected
    return len(inert) + len(band), size, len(inert)


if __name__ == '__main__':
    passed = verify_interpolation()
    primes, rows, steps = verify_rows()
    print(f'{passed} polynomial basis tests, {primes} local primes, '
          f'{rows} initial rows and {steps} sieve updates passed.')
