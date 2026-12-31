"""Rigorous finite examples. Standard Python 3.10+, no input files.

Each entry is an integer in units of 1/S. All divisions round down.
The forward vector is a coordinatewise lower bound on the law of M.
At most n units are lost from its mass per individual exposure. The
backward cost vector has entrywise error below one unit initially and
loses at most one more unit per exposure, by contraction in sup norm.
Thus the reported interval for G covers both errors. The decimal
columns are for display only. Only (n, K, b) are inputs to the solver.
"""
import math
from fractions import Fraction as F

S = 10**24


def solve(n, k, b):
    if not (k >= 2 and b >= 1 and k*b <= n):
        raise ValueError("infeasible search budget")
    costs = []
    fixed = []
    prob = [0]*n + [S]
    for i in range(b+1):
        s, r = n-i, b-i
        # Unreachable entries m < k*r can be filled with zero.
        f = [0]*(k*r) + [S*(m-r)**k // m**(k-1) if m else 0
                         for m in range(k*r, s+1)]
        if len(prob) != s+1 or any(prob[:n-k*i]) or sum(prob)>S:
            raise ArithmeticError("unreachable state or excess mass")
        costs.append(f)
        fixed.append(sum(p*y for p, y in zip(prob, f)) // S)
        if i < b:
            for _ in range(k):
                prob = [(prob[m]*(s-m)+prob[m+1]*(m+1)) // s
                        for m in range(s)] + [0]
            prob.pop()
    value = costs[-1]
    for i in reversed(range(b)):
        s = n-i
        value.append(0)
        for _ in range(k):
            value = [value[0]] + [((s-m)*value[m]+m*value[m-1]) // s
                                  for m in range(1, s+1)]
        value = list(map(min, value, costs[i]))
    fixed_error = n*n*k*b+2  # terminal cost rounding, dot product and mass loss
    best = min(fixed)
    dates = [i for i, v in enumerate(fixed) if v <= best+fixed_error]
    center = best-value[n]
    return dates, F(center-k*b-1, S), F(center+fixed_error, S)


def offsets(n):
    # Root bracket certified independently in roots.py.
    lo = F(11858122809, 10**11)
    hi = F(11858122810, 10**11)
    root = math.isqrt(n * 10**20)
    for j in range(-2, 3):
        ends = [n*a + F(j*r, 10**11) + F(1, 2)
                for a in (lo, hi) for r in (root, root+1)]
        k = math.floor(min(ends))
        if k != math.floor(max(ends)):
            raise ArithmeticError("rounding ambiguous")
        yield j, k


def main():
    print('n,z,K,dates,lo_numerator,hi_numerator,denominator,G,G_over_sqrt_n')
    for n in (200, 400, 800, 1600):
        for j, k in offsets(n):
            if 8*k > n:
                print(f'{n},{j/10:.1f},{k},infeasible,,,,,')
                continue
            dates, low, high = solve(n, k, 8)
            if low < 0 or high-low >= F(1, 10**13):
                raise ArithmeticError("interval needs more precision")
            gain = float((low+high)/2)
            print(n, f'{j/10:.1f}', k, '|'.join(map(str, dates)),
                  int(low*S), int(high*S), S, f'{gain:.12f}',
                  f'{gain/math.sqrt(n):.12f}', sep=',', flush=True)


if __name__ == '__main__':
    main()
