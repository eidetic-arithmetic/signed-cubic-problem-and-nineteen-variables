"""Sparse large-base search. Standard Python, arbitrary-precision integer arithmetic."""
from collections import Counter
from math import isqrt


def third(t):
    return 6*t**3 + t*t + 1


def roots(poly, modulus):
    return [t for t in range(modulus) if poly(t) % modulus == 0]


def join(modulus, residues, q, qroots):
    inverse = pow(modulus, -1, q)
    return [r + modulus*((s-r)*inverse % q) for r in residues for s in qroots]


def candidate(poly, t, a):
    n = abs(poly(t))
    assert n % a == 0
    if 2*a**3 > n:
        return None
    delta = a*a + 4*(n//a)
    h = isqrt(delta)
    if h*h != delta or (h-a) % 2:
        return False
    b = (h-a)//2
    assert a <= b and a*b*(a+b) == n
    return b


def published_control():
    poly = lambda x: x**3 + x*x + 3*x - 1
    mod, residues = 1, [0]
    for q in [4, 11, 541, 6551, 53407]:
        residues = join(mod, residues, q, roots(poly,q))
        mod *= q
    hits = {(t,mod,b) for r in residues for j in range(-8,9)
            for t in [r+j*mod] if (b := candidate(poly,t,mod))}
    assert (16852584801875,8328287793628,20167801990609) in hits
    print('Benchmark 1 positive control recovered',flush=True)


def run():
    primes = []
    for p in range(401,1000):
        if any(p % k == 0 for k in range(2,isqrt(p)+1)):
            continue
        rp = roots(third,p)
        if rp:
            primes.append((p,rp))
            if len(primes) == 22:
                break
    assert len(primes)==22
    # Each list is the complete set of possible offsets j in [-63,62],
    # one full period, conditional on a,r modulo 126.
    allowed = {5,7,25,43,61,77,95,113}
    offsets = {(a,r):[j for j in range(-63,63) if (r+j*a)%126 in allowed]
               for a in range(126) if a%2 and a%3 and a%7 for r in range(126)}
    counts, divisors, maxima = Counter(), Counter(), {}
    hits = []
    def walk(first, depth, mod, residues):
        if depth >= 4:
            divisors[depth] += 1
            for r in residues:
                for j in offsets[mod%126,r%126]:
                    t = r + j*mod
                    if not 10**10 <= abs(t) <= 10**20:
                        continue
                    b = candidate(third,t,mod)
                    if b is None:
                        continue
                    key = (depth,1 if t>0 else -1)
                    counts[key] += 1
                    maxima[key] = max(maxima.get(key,0),abs(t))
                    if b:
                        hits.append((t,mod,b))
        if depth==7:
            return
        for i in range(first,len(primes)):
            p,rp = primes[i]
            walk(i+1,depth+1,mod*p,join(mod,residues,p,rp))
    walk(0,0,1,[0])
    print('primes',[p for p,_ in primes])
    print('distinct divisors by factor count',sorted(divisors.items()))
    print('tested pairs by factor count and sign',sorted(counts.items()))
    print('largest absolute bases',sorted(maxima.items()))
    print('total',sum(counts.values()),'hits',hits)


if __name__ == '__main__':
    published_control()
    run()
