#!/usr/bin/env python3
"""Independent exact-rational self-test for verify.cpp (Python stdlib only)."""
from fractions import Fraction
import subprocess
import sys


def kernels(n, K, t):
    """Exact transition kernel of M_t for one complete round, by K-person DP."""
    s = n - t
    out = {}
    for m in range(s + 1):
        dp = [Fraction(1)]
        for _ in range(K):
            nxt = [Fraction(0)] * (min(len(dp) + 1, m + 1))
            for j, p in enumerate(dp):
                if not p:
                    continue
                if j < m:
                    nxt[j + 1] += p * Fraction(m - j, s)
                nxt[j] += p * Fraction(s - m + j, s)
            dp = nxt
        out[m] = [(m - j, p) for j, p in enumerate(dp) if p]
    return out


def exact_G(n, K, b):
    lo = [n - K * t for t in range(b + 1)]
    hi = [n - t for t in range(b + 1)]
    def F(t, m):
        if m == 0:
            return Fraction(0)
        return m * Fraction(m - (b - t), m) ** K

    ker = [kernels(n, K, t) for t in range(b)]
    dist = {n: Fraction(1)}
    E = []
    for t in range(b + 1):
        E.append(sum(p * F(t, m) for m, p in dist.items()))
        if t == b:
            break
        nd = {}
        for m, p in dist.items():
            for m2, q in ker[t][m]:
                if lo[t + 1] <= m2 <= hi[t + 1]:
                    nd[m2] = nd.get(m2, Fraction(0)) + p * q
        dist = nd
    fixed = min(E)
    V = {m: Fraction(m) for m in range(lo[b], hi[b] + 1)}
    for t in range(b - 1, -1, -1):
        nV = {}
        for m in range(lo[t], hi[t] + 1):
            cont = sum(q * V[m2] for m2, q in ker[t][m] if m2 in V)
            nV[m] = min(F(t, m), cont)
        V = nV
    return fixed - V[n]


def main():
    binary = sys.argv[1] if len(sys.argv) > 1 else "./verify"
    cases = []
    for n in range(3, 15):
        for K in range(3, n + 1):
            for b in range(1, n // K + 1):
                cases.append((n, K, b))
    cases += [(6, 3, 2), (9, 3, 3), (12, 3, 4), (18, 3, 6),
              (24, 4, 6), (30, 10, 3)]
    seen = set()
    cases = [c for c in cases if not (c in seen or seen.add(c))]
    inp = "".join("%d %d %d\n" % c for c in cases)
    cp = subprocess.run([binary], input=inp.encode(), stdout=subprocess.PIPE,
                        check=True)
    lines = cp.stdout.decode().strip().splitlines()
    if len(lines) != len(cases):
        print("FAIL: line count", len(lines), "!=", len(cases))
        return 1
    tested = 0
    for (n, K, b), line in zip(cases, lines):
        a = list(map(int, line.split()))
        if len(a) != 6 or a[:3] != [n, K, b]:
            print("FAIL format", n, K, b, line)
            return 1
        L, U, S = a[3:]
        if not (0 <= L <= U and S > 0):
            print("FAIL bounds", n, K, b, L, U, S)
            return 1
        G = exact_G(n, K, b)
        if not (Fraction(L, S) <= G <= Fraction(U, S)):
            print("FAIL enclosure", n, K, b, L, U, S, G)
            return 1
        tested += 1
    G18 = exact_G(18, 3, 6)
    assert G18 > 0 and G18 * G18 * 1000000 ** 2 > 7494 ** 2 * 18
    print("PASS: %d/%d exact-rational enclosures" % (tested, len(cases)))
    print("PASS: (18,3,6) G=%.15f, G/sqrt(18)=%.15f > 7494/1000000" %
          (float(G18), float(G18) / 18 ** 0.5))
    return 0


if __name__ == "__main__":
    sys.exit(main())
