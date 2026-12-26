"""Check the reduced sieve levels and the four-test inequality exactly."""

from fractions import Fraction as F
from itertools import product


def verify_sieve_constants():
    delta = F(1, 500)
    w = 3 - 8 * delta
    # Positive partial sum for log(w) = 2 atanh((w-1)/(w+1)).
    q = (w - 1) / (w + 1)
    log_lower = 2 * sum(q ** j / j for j in range(1, 18, 2))
    lower = F("3.56") * log_lower / (4 - 8 * delta)
    assert lower > F(".976")
    assert F(".43609") ** 3 < (1 - delta) * F(".4364") ** 3
    mean = 4 * delta + F(1, 24)
    second = 16 * delta ** 2 + delta / 3 + F(5, 1152)
    denominator = F(".92384") * (1 - mean / 3 - 2 * second / 3)
    assert denominator > F(".9054")
    assert F(".976") - 2 * F(".4364") / F(".9054") > F(".012")


def verify_four_tests():
    edges = [(2, 4, 6), (4, 8, 12), (6, 12, 18), (6, 7, 8)]
    vertices = sorted({v for e in edges for v in e})
    for mask in product((0, 1), repeat=len(vertices)):
        bad = dict(zip(vertices, mask, strict=True))
        cost = sum(mask) + bad[6]
        if cost < 3:
            assert any(all(bad[v] == 0 for v in e) for e in edges)
            assert mask.count(0) >= 5
    assert F(3, 8) / 3 + F(5, 8) * (F(4, 5) + 2 * F(1, 5)) / 3 == F(3, 8)
    assert F(5, 8) * (1 - (F(4, 5) + 2 * F(1, 5)) / 3) == F(3, 8)


if __name__ == "__main__":
    verify_sieve_constants()
    verify_four_tests()
    print("Sieve margin and 128 four-test configurations passed.")
