"""Streaming unsigned decoder for Section 55. No number theory dependencies."""


def recover(rows, modulus):
    """Return v compatible with (shift, positive divisor or zero) rows.

    Supply distinct indices. For the uniqueness guarantee use all rows
    of Corollary 55.5. Shorter lists work if the two largest are complete
    or a zero is present. This routine does not verify the promises.
    """
    if modulus < 1:
        raise ValueError("expected a positive modulus")
    first = second = None
    for j, b in rows:
        if b < 0:
            raise ValueError("negative table entry")
        if b == 0:
            return -j
        if first is None or b > first[0]:
            second, first = first, (b, j)
        elif second is None or b > second[0]:
            second = b, j
    if second is None:
        raise ValueError("need two distinct shifted values")
    (a, i), (b, j) = first, second
    if i == j:
        raise ValueError("repeated index")
    v, rem = divmod(a*a - b*b - i*i + j*j, 2*(i-j))
    if rem or abs(v+i) != a or abs(v+j) != b:
        raise ValueError("largest entries inconsistent")
    return v


def compatible(v, rows, modulus):
    """Check every row in a second pass, including the discarded residue."""
    if modulus < 1:
        raise ValueError("expected a positive modulus")
    for j, b in rows:
        t = abs(v+j)
        if b <= 0:
            if b or t:
                return False
        elif not t or t % b or (t//b - 1) % modulus:
            return False
    return True
