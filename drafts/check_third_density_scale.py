"""Archimedean coefficient and normalized adelic product for Benchmark 3.

The two degree-two Artin functions use their weight-one functional equations.
This computes local masses, with separate analytic truncation errors.  It does
not assume that integral points occupy the full adelic space.
"""
from math import exp, log, pi, sqrt
import numpy as np
from scipy.special import beta, exp1
from check_third_local_weights import primes_through


def local_coefficients(limit):
    a = np.ones(limit+1, dtype=np.int64)
    b = a.copy()
    log_ell = 0.0
    log_correction = 0.0
    for p in primes_through(limit):
        if p in (2,61):
            data = ((1,0),(0,0))
        elif p == 3:
            data = ((0,-1),(0,0))
        else:
            x = np.arange(p, dtype=np.int64)
            t = x*x % p
            i = np.count_nonzero((((6*x+1)*t+1) % p)==0)
            j = np.count_nonzero(((t*x-122) % p)==0)
            sign1, sign2 = (-1 if i==1 else 1), (-1 if j==1 else 1)
            data = ((i-1,sign1), (sign1*(j-1),sign2))
            squares = np.zeros(p, dtype=np.int8)
            squares[t[1:(p+1)//2]] = 1
            rhs = (t*x+576) % p
            ap = int(np.count_nonzero(rhs) - 2*int(squares[rhs].sum()))
            ell_inv = 1-ap/p**2+1/p**3
            sigma = 1+(2*(i-1)+sign1*(j-1))/p+ap/p**2
            artin_inv = (1-(i-1)/p+sign1/p**2)**2 * (1-sign1*(j-1)/p+sign2/p**2)
            log_ell -= log(ell_inv)
            log_correction += log(sigma*artin_inv*ell_inv)
        for coeff,(tr,det) in zip((a,b),data):
            prev, cur, power = 1, tr, p
            while power <= limit:
                # Multiply a local coefficient exactly once at its true valuation.
                inds = np.arange(power,limit+1,power)
                coeff[inds[(inds//power)%p != 0]] *= cur
                prev, cur, power = cur, tr*cur-det*prev, power*p
    return a,b,log_ell,log_correction


def artin_at_one(coeff, conductor):
    c = 2*pi/sqrt(conductor)
    ns = np.arange(1, len(coeff), dtype=float)
    val = np.sum(coeff[1:]*(np.exp(-c*ns)/ns+c*exp1(c*ns)))
    return val, 2*exp(-c*len(coeff))/(1-exp(-c))


def main():
    limit = 10000
    a,b,ell,rem = local_coefficients(limit)
    l1,err1 = artin_at_one(a,244)
    l2,err2 = artin_at_one(b,2**4*3**3*61**2)
    # Independent class-number check on K1, using its fundamental unit.
    from scipy.optimize import brentq
    # K1's real polynomial and unit, see the order computation in the text.
    root = brentq(lambda x:x**3-2*x*x-3*x-2,3,4)
    k1_unit = 1+2*root+2*root*root
    assert abs(l1-2*pi*log(k1_unit)/sqrt(244)) < 1e-11
    incomplete = (l1*(1-1/2)*(1-1/9)*(1-1/61))**2*l2
    local_bad = 3/4 * 2/9 * 3856/3721
    arch = 2*beta(1/3,1/3)/6**(1/3)
    scale = arch * local_bad * incomplete * exp(ell+rem)
    # Hasse bounds the log tail of L(2,E); the manuscript gives 54/B for R.
    log_error = 4/((1-limit**(-1.5))*sqrt(limit)) + 54/limit
    print("Artin L(1)", l1,l2, "series tail bounds",err1,err2)
    print("incomplete Artin product", incomplete, "archimedean",arch)
    print("elliptic and corrected partial products",exp(ell),exp(rem))
    print("adelic log coefficient",scale,"analytic truncation interval",
          scale*exp(-log_error),scale*exp(log_error))
    print("adelic mass through 10^20 on logarithmic scale",scale*log(10**20))


if __name__ == "__main__":
    main()
