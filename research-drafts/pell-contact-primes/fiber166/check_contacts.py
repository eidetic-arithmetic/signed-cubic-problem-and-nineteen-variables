"""Exact certificate for the empty level in CONTACTS.md. Run with assertions enabled."""
from math import isqrt
from sympy import factorint, primerange, sqrt_mod

x, y = 1286914, 222766
M, rem = divmod(y*y - 2, x)
assert rem == 0
k, u = x - 3*M, 3*x - 1
q, d = 3*k + 1, k*k - 24
H = x*x - 3*y*y + M
r, w = x + 3*M, 2*y
R, S = x**3 - 2, 2*x**3 + 6*x*M + 4 - M**3
assert x % 48 == 34 and q % 72 == 22
assert r*r - 3*w*w == d and 6*w*w <= d
assert u*q == 9*H + 53 and u*y*y + x*H == R
assert R*S == 2*(3*y*y + H)**3 - y**6
assert H > 0 and isqrt(H)**2 != H
assert pow(H, 9, 19) == 18

def local_square(n, p):
    while n % (p*p) == 0:
        n //= p*p
    return n % 8 == 1 if p == 2 else pow(n, (p-1)//2, p) == 1

primes = {2, 3, 53}
for n in (x, M, u, q, y, R, S, k, d):
    assert 0 < n < 2**64
    primes.update(factorint(n))
assert all(local_square(H, p) for p in primes)
assert all(local_square(-x*u, p) for p in factorint(R) if p not in (2, 53))
# The conic bound puts every possible ordinate strictly between -x and x.
assert u*x*x > R
assert sqrt_mod(2, x, all_roots=True) == [y, x-y]
assert u*(x-y)**2 > R
print("Empty level", x, "passes at", len(primes), "primes:", sorted(primes))

def check_field(p):
    roots = [a for a in range(p) if a**3 % p == 2]
    for x in range(p):
        for M in range(p):
            Y = (x*M + 2) % p
            if pow(Y, (p-1)//2, p) == p-1:
                continue
            k = x - 3*M
            u, q = 3*x - 1, 3*k + 1
            H = (x*x - 3*Y + M) % p
            R, S = x**3 - 2, 2*x**3 + 6*x*M + 4 - M**3
            assert (u*Y + x*H - R) % p == (9*H + 53 - u*q) % p == 0
            # Conjugate lines can meet at a rational point with Y = 0.
            if S % p == 0 and not any((M-a*(x+a)) % p == 0 for a in roots):
                assert Y == H == 0 and R % p == 0
            for a in roots:
                if (M-a*(x+a)) % p == 0:
                    assert S % p == 0
                if x == a or (M-a*(x+a)) % p == 0:
                    assert (a*H - (1-3*a)*Y) % p == 0
            if (k*k-24) % p == 0:
                assert (12*Y - (2*x-k)**2) % p == 0
                assert (3*H - (3*k+1)*x + k + 18) % p == 0

for prime in primerange(5, 200):
    check_field(prime)
print("Contact identities checked over all prime fields from 5 through 199.")
