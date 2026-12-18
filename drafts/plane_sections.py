"""Enumerate an entire rational plane section using only integer arithmetic."""
from itertools import combinations, product
from math import gcd, isqrt
from functools import reduce


def square_roots(value):
    if value < 0:
        return ()
    root = isqrt(value)
    return set((root, -root)) if root * root == value else ()


def integer_roots(a, b, c):
    if a == 0:
        assert b or c
        return [-c // b] if b and c % b == 0 else []
    return [(-b + r) // (2*a) for r in square_roots(b*b - 4*a*c)
            if (-b + r) % (2*a) == 0]


def plane_points(A, B, C, H, *, a=3, b=1, c=1, e=2):
    """Solve x*(a*y*y+b*z*z-c*x*x)=y*y-e and A*x+B*y+C*z=H."""
    if not (any((A,B,C)) and a >= 2 and min(b,c,e) >= 1
            and isqrt(e)**2 != e and e*a**3 > c):
        raise ValueError("outside the plane theorem")
    points = set()

    def record(x, y, z):
        if (A*x+B*y+C*z == H and x*(a*y*y+b*z*z-c*x*x) == y*y-e):
            points.add((x,y,z))

    y_bound = isqrt((c+e)//(a-1)) + 1
    if C == 0:
        if B == 0:
            bases = [H//A] if H and H % A == 0 else []
        else:
            n = abs(H*H-e*B*B)
            bases = {s*m for j in range(1,isqrt(n)+1) if n % j == 0
                     for m in (j,n//j) for s in (1,-1)}
        for x in bases:
            if B:
                ys = [(H-A*x)//B] if (H-A*x) % B == 0 else []
            else:
                ys = range(-y_bound*abs(x), y_bound*abs(x)+1)
            for y in ys:
                value = c*x**3-e-(a*x-1)*y*y
                if value % (b*x) == 0:
                    for z in square_roots(value//(b*x)):
                        record(x,y,z)
        return points

    T = a*C*C+b*B*B
    bound = C*C*(y_bound**2+e)+2*b*abs(B*H)*y_bound+e*T+b*H*H
    for R in range(-bound,bound+1):
        p = (b*A*A-c*C*C, 2*b*A*B, T)
        q = (-R, 2*b*B*H, C*C)
        P, Q = R+2*b*A*H, e*T+b*H*H
        for i,j in combinations(range(3),2):
            det = p[i]*q[j]-p[j]*q[i]
            if det:
                break
        else:
            continue  # The theorem proves dependent rows are inconsistent.
        h = 3-i-j
        U, V = [0]*3, [0]*3
        V[h] = det
        U[i], U[j] = P*q[j]-p[j]*Q, p[i]*Q-P*q[i]
        V[i], V[j] = p[j]*q[h]-p[h]*q[j], p[h]*q[i]-p[i]*q[h]
        coeff = (V[1]**2-V[0]*V[2], 2*U[1]*V[1]-U[0]*V[2]-V[0]*U[2],
                 U[1]**2-U[0]*U[2]-e*det**2)
        for t in integer_roots(*coeff):
            nums = [u+v*t for u,v in zip(U,V)]
            if any(n % det for n in nums):
                continue
            x,y,k = [n//det for n in nums]
            if (H-A*x-B*y) % C == 0:
                record(x,y,(H-A*x-B*y)//C)
    return points


if __name__ == "__main__":
    # Exhaust all primitive affine plane coefficients of height <= 3, up to sign.
    count = 0
    seen = set()
    for plane in product(range(-3,4), repeat=4):
        if not any(plane[:3]) or next(x for x in plane if x) < 0:
            continue
        if reduce(gcd, plane) != 1:
            continue
        count += 1
        seen.update(plane_points(*plane))
    assert not seen
    print(f"{count} entire benchmark planes, no integral points")
    # Positive controls. Check all small known points on each of 124 planes
    # through (-1,1,1) belonging to a different member of the proved family.
    small = {(x,y,z) for x,y,z in product(range(-6,7), repeat=3)
             if x*(2*y*y+z*z-x*x) == y*y-3}
    for A,B,C in product(range(-2,3), repeat=3):
        if any((A,B,C)):
            H = -A+B+C
            got = plane_points(A,B,C,H,a=2,e=3)
            assert (-1,1,1) in got
            assert {p for p in small if A*p[0]+B*p[1]+C*p[2]==H} <= got
    print("124 positive-control planes verified")
