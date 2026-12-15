"""Section 10. Compute the size-ten term by deleting columns and splitting rows."""
from functools import cache

I = range(10)


def transpose(p):
    return tuple(frozenset(j for j in I if i in p[j]) for i in I)


def remove_row(p, i, d):
    return tuple(p[j] - {i} if j in d else p[j] for j in I)


def candidates(p):
    for flipped in (False, True):
        if flipped:
            p = transpose(p)
        successors = transpose(p)
        for t in reversed(I):
            if not p[t] or successors[t] or any(not p[j] <= p[t] for j in p[t]):
                continue
            q = tuple(rows if i != t else frozenset() for i, rows in enumerate(p))
            yield flipped, t, q, p[t]


@cache
def delete(p):
    if not any(p):
        return ()
    for flipped, t, child, d in candidates(p):
        if pivot(child, d, d) is not None:
            return flipped, t, child, d
    return None


@cache
def pivot(p, d, c):
    successors = transpose(p)
    active = [i for i in I if i in c and successors[i] & d]
    if not active:
        return () if delete(p) is not None else None
    for r in sorted(active, key=lambda i: -len(successors[i] & d)):
        f = frozenset(j for j in c - {r} if p[r] <= p[j] and successors[j] <= successors[r])
        if any(successors[r] & successors[j] & d for j in c - {r} - f):
            continue
        if pivot(remove_row(p, r, d), d, c - f - {r}) is None:
            continue
        if pivot(p, d, c - {r}) is None:
            continue
        return r, f
    return None


def exact(n, d):
    a, b = divmod(n, d)
    assert b == 0
    return a


def normalized(q):
    """Evaluate A and B of Section 10 using one common choice of pivots."""
    @cache
    def A(p):
        if not any(p):
            return 1
        flipped, t, child, d = delete(p)
        return exact(q ** (2 * len(d)) * B(child,d,d), q**10)

    @cache
    def B(p,d,c):
        choice = pivot(p,d,c)
        if choice == ():
            return q**10 * A(p)
        r,f = choice
        inactive = B(p,d,c-{r})
        nonzero = B(remove_row(p,r,d),d,c-f-{r})
        return exact(inactive + (q-1)*nonzero, q)

    pairs = A(tuple(frozenset(range(j)) for j in I))
    print(f'q={q}   M_10={pairs}   k_10={exact(pairs,q**45)}')
    return exact(pairs-1, q*q-1)
