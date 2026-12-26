"""Arithmetic checks for full-two-transpositions.md."""
from fractions import Fraction as F
from itertools import product
from math import prod

a, b = F(".512"), F(".025")
lo, hi, h = F(".4999"), F(".5125"), F(".0001")
assert hi == (1+b)/2
assert F("1.95")*hi+F("1.1")*F(".000005")+1-2*lo+h < F(".9997")
assert F("1.875")*hi+F(".000005")+1-2*lo+h < F(".962")
assert 2*lo < 1-h
assert 1-h+F(".000004") < 1
assert 1-2*a+2*a*b-b*b == F(".000975")

cases = 0
for n in range(1, 10):
    for signs in product((1, -1), repeat=n):
        if prod(signs) != -1:
            continue
        bad = [k for k, s in enumerate(signs) if s < 0]
        for k in bad:
            assert prod(s for i, s in enumerate(signs) if i != k) == 1
            assert prod(1+s for i, s in enumerate(signs) if i != k) == (
                2**(n-1) if len(bad) == 1 else 0
            )
            cases += 1
for j, k in product(range(3), repeat=2):
    # 0, 1, 2 mean large, short and very short respectively.
    assert int(j > 0 and k > 0) >= (j == 2)*(k > 0)+(k == 2)*(j > 0)-(j == k == 2)
print(f"Passed {cases} complementary signs, intersection, level and margin checks.")
