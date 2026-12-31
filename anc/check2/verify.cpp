#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <vector>

using u64 = std::uint64_t;
using u128 = unsigned __int128;

// Fixed-point scale Q. All interval endpoints are scaled by Q.
static constexpr u64 Q = 12000000000000ULL;

struct Iv { u64 lo, hi; }; // [lo/Q, hi/Q]

// F_t(m) = m (1 - r/m)^K for m > 0, and 0 if m = r = 0.
// Returns the rigorous fixed-point interval for F_t(m), scaled by Q.
static Iv compute_F(int m, int r, int K) {
    if (m == 0) return {0, 0};
    if (r == 0) return {u64(m) * Q, u64(m) * Q};
    // Base q = (m-r)/m in [0,1], scaled by Q.
    u64 num = u64(m - r) * Q;
    Iv base{num / u64(m), (num + u64(m) - 1) / u64(m)};
    Iv res{Q, Q};
    int e = K;
    auto mul = [](Iv a, Iv b) -> Iv {
        // Nonnegative scaled multiplication with directed rounding.
        u128 pl = u128(a.lo) * b.lo;
        u128 ph = u128(a.hi) * b.hi;
        return {u64(pl / Q), u64((ph + Q - 1) / Q)};
    };
    while (e > 0) {
        if (e & 1) res = mul(res, base);
        e >>= 1;
        if (e) base = mul(base, base);
    }
    // Multiply by integer m: exact in scaled representation.
    return {res.lo * u64(m), res.hi * u64(m)};
}

struct Result { u64 L, U; };

static Result solve_case(int n, int K, int b) {
    std::vector<int> lo(b + 1), hi(b + 1);
    std::vector<std::vector<Iv>> F(b + 1);
    for (int t = 0; t <= b; ++t) {
        lo[t] = n - K * t;
        hi[t] = n - t;
        F[t].resize(hi[t] - lo[t] + 1);
        int r = b - t;
        for (int m = lo[t]; m <= hi[t]; ++m)
            F[t][m - lo[t]] = compute_F(m, r, K);
    }

    // Working arrays indexed by absolute m in [0,n]. Only active range is read.
    std::vector<u64> pLo(n + 2, 0), pHi(n + 2, 0);
    std::vector<u64> qLo(n + 2, 0), qHi(n + 2, 0);
    pLo[n] = pHi[n] = Q; // P_0(M_0 = n) = 1

    // Forward pass: E_t = E[F_t(M_t)], and fixed = min_t E_t.
    u64 fixedLo = ~u64(0), fixedHi = ~u64(0);
    for (int t = 0; t <= b; ++t) {
        u64 eLo = 0, eHi = 0;
        for (int m = lo[t]; m <= hi[t]; ++m) {
            const Iv &f = F[t][m - lo[t]];
            u128 pl = u128(pLo[m]) * f.lo;
            u128 ph = u128(pHi[m]) * f.hi;
            eLo += u64(pl / Q);
            eHi += u64((ph + Q - 1) / Q);
        }
        if (t == 0) { fixedLo = eLo; fixedHi = eHi; }
        else {
            fixedLo = std::min(fixedLo, eLo);
            fixedHi = std::min(fixedHi, eHi);
        }
        if (t == b) break;
        int s = n - t;
        for (int i = 0; i < K; ++i) {
            int a = lo[t] - i;      // old active lower endpoint
            int bnd = hi[t];        // fixed upper endpoint (= s)
            // One person forward transition from [a,bnd] to [a-1,bnd].
            for (int m = a - 1; m <= bnd; ++m) {
                u64 nl = 0, nu = 0;
                if (m >= a) {
                    u64 c = u64(s - m);
                    nl += pLo[m] * c;
                    nu += pHi[m] * c;
                }
                if (m + 1 <= bnd) {
                    u64 c = u64(m + 1);
                    nl += pLo[m + 1] * c;
                    nu += pHi[m + 1] * c;
                }
                qLo[m] = nl / u64(s);
                qHi[m] = (nu + u64(s) - 1) / u64(s);
            }
            pLo.swap(qLo);
            pHi.swap(qHi);
            // Active range of p is now [a-1,bnd].
        }
    }

    // Backward pass: V_b(m)=F_b(m), V_t(m)=min(F_t(m), (B_s^K V_{t+1})(m)).
    std::vector<Iv> VNext(hi[b] - lo[b] + 1);
    for (int m = lo[b]; m <= hi[b]; ++m)
        VNext[m - lo[b]] = F[b][m - lo[b]];
    std::vector<u64> hLo(n + 2, 0), hHi(n + 2, 0);
    std::vector<u64> gLo(n + 2, 0), gHi(n + 2, 0);
    for (int t = b - 1; t >= 0; --t) {
        int s = n - t;
        int a0 = lo[t + 1];
        // h_0 = V_{t+1} on [lo[t+1], s-1], dummy at s (coefficient zero).
        for (int m = lo[t + 1]; m <= hi[t + 1]; ++m) {
            hLo[m] = VNext[m - lo[t + 1]].lo;
            hHi[m] = VNext[m - lo[t + 1]].hi;
        }
        hLo[s] = hHi[s] = 0;
        for (int i = 0; i < K; ++i) {
            int a = a0 + i; // old lower endpoint; new range [a+1,s]
            for (int m = a + 1; m <= s; ++m) {
                u64 nl = hLo[m - 1] * u64(m) + hLo[m] * u64(s - m);
                u64 nu = hHi[m - 1] * u64(m) + hHi[m] * u64(s - m);
                gLo[m] = nl / u64(s);
                gHi[m] = (nu + u64(s) - 1) / u64(s);
            }
            hLo.swap(gLo);
            hHi.swap(gHi);
        }
        // h now holds C_t on [lo[t], s]. Combine with F_t.
        VNext.resize(hi[t] - lo[t] + 1);
        for (int m = lo[t]; m <= hi[t]; ++m) {
            const Iv &f = F[t][m - lo[t]];
            VNext[m - lo[t]] = {std::min(f.lo, hLo[m]), std::min(f.hi, hHi[m])};
        }
    }
    Iv dyn = VNext[n - lo[0]]; // V_0(n)

    // G = fixed - dynamic, outward rounded.
    // fixed in [fixedLo/Q, fixedHi/Q], dyn in [dyn.lo/Q, dyn.hi/Q].
    u64 outLo = fixedLo >= dyn.hi ? fixedLo - dyn.hi : 0; // true G >= 0
    u64 outHi = fixedHi >= dyn.lo ? fixedHi - dyn.lo : 0;
    return {outLo, outHi};
}

int main() {
    int n, K, b;
    while (std::scanf("%d %d %d", &n, &K, &b) == 3) {
        Result r = solve_case(n, K, b);
        std::printf("%d %d %d %llu %llu %llu\n", n, K, b,
                    (unsigned long long)r.L, (unsigned long long)r.U,
                    (unsigned long long)Q);
    }
    return 0;
}
