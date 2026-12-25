"""Finite intersection calculations in chains.tex. Standard Python 3."""
from itertools import combinations_with_replacement as choices


def noether(d, k):
    # k < d.  Each entry is a base multiplicity divided by d.
    for m in range(2, (d+k)//(d-k)+1):
        for v in choices(range(1, m), k):
            if sum(v) == m-1 and d*sum(a*a for a in v) == m*m-1:
                yield (m, v[::-1])


def full_chain(d, order):
    # a entries larger by n. The vertical divisor argument bounds n.
    n = order
    for a in range(1, d):
        twice = a*(d-a)*n*n
        t, rem = divmod(twice-2*a*n, 2*d)
        if rem or t <= 0:
            continue
        v = (t+n,)*a + (t,)*(d-a)
        m = sum(v)+1
        assert d*sum(b*b for b in v) == m*m-1
        yield (m, v)


def check():
    expected = {(3, 1): [(2, (1,))], (3, 2): [(4, (2, 1)), (5, (2, 2))],
                (4, 1): [], (4, 2): [(3, (1, 1))],
                (4, 3): [(5, (2, 1, 1)), (7, (2, 2, 2))]}
    for (d, k), rows in expected.items():
        assert list(noether(d, k)) == rows
        for m, v in rows:
            assert v[-1] in (1, 2)
            assert d*v[0] > m
            if d == 4:
                assert d*sum(v[:2]) > 2*m
        print(d, k, rows)
    assert not list(full_chain(3, 1)) and not list(full_chain(4, 1))
    assert list(full_chain(4, 3)) == [(19, (6, 6, 3, 3))]
    r = [v[::-1] for v in choices(range(12), 4)
         if sum(v)==11 and sum(b*b for b in v)==37]
    assert sorted(r) == [(4, 4, 2, 1), (5, 2, 2, 2)]
    assert [v for v in r if v[0]-v[1] <= 1] == [(4, 4, 2, 1)]
    print("Full chain", list(full_chain(4, 3)), "last multiplicities", r)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use Python without -O")
    check()
