"""Integer interval certificate for the linear-sieve integral. No float arithmetic."""
# h=s*f/(2 exp(gamma)), H=s*F/(2 exp(gamma)).
# At mesh points i/M bound h,H in multiples of 1/Q, using monotonicity.
M, Q = 10000, 10**12
def ceildiv(a,b):
    return (a+b-1)//b
def integrate(upper):
    h,H=[0],[Q]
    div=ceildiv if upper else int.__floordiv__
    for i in range(1,8*M+1):
        j=i-M # integrand needs h or H at [(j-1)/M,j/M]
        dh=div(H[j if upper else j-1],j-1 if upper else j) if i>2*M else 0
        dH=div(h[j if upper else j-1],j-1 if upper else j) if i>3*M else 0
        h.append(h[-1]+dh)
        H.append(H[-1]+dH)
    return h,H
lo,_=integrate(False)
_,hi=integrate(True)
# Divide both integrals by 2 exp(gamma), substitute s=8(1-u).
# A = 1/4 int_2^8 h(s)/s ds, B=1/8 int_0^7 H(s)/(8-s) ds.
A=sum(lo[i]//(4*(i+1)) for i in range(2*M,8*M))
B=sum(ceildiv(hi[i+1],8*(8*M-i-1)) for i in range(7*M))
print("common denominator",Q,"A lower",A,"B upper",B,"gap lower",A-B)
if 125*(A-B)<=Q: raise ArithmeticError("gap not certified")
