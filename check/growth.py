"""Check the two five-variable quadratic identities in the growth proof."""
from itertools import combinations_with_replacement


def check(m):
    a, b, c, d, e = m
    n = sum((i + 1) * x for i, x in enumerate(m))
    cols = [sum(m[i:]) for i in range(5)]
    # Multiply the gap n^2/12 - G by 12. Compare both polynomial pieces
    # everywhere, including outside the region where each one is used.
    gap = n*n - 12*sum(x*y for x, y in zip(cols, cols[2:]))
    gap += 6*sum(x*x for x in cols[2:]) + 6*a*a
    small = (2*a + b - d - 2*e)**2 + 3*(b-d)**2 + 3*(c-a-e)**2
    large = (a + 2*b - 2*d - e)**2 + 3*((c-e)**2 + e*e) + 6*(a-c)*c
    if gap != small or gap - 6*(a-c)**2 != large:
        raise ArithmeticError(m)


if __name__ == '__main__':
    # Values on 2e_i and e_i + e_j determine every homogeneous quadratic.
    for pair in combinations_with_replacement(range(5), 2):
        check([pair.count(i) for i in range(5)])
    print('Both five-variable quadratic identities hold coefficient by coefficient.')
    degree = 40**2 // 12 + 40
    print(f'd_40 = {degree}. Interpolation would require {2*degree+1} polynomial sizes.')
