// Independent auditable numerical certificate filter.
// All mathematical decisions use strict outward-rounded decimal integer intervals.
// No floating-point arithmetic is used for any certificate test.

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

using i128 = __int128;
using u128 = unsigned __int128;

static const i128 SCALE = (i128)1000000000000000LL; // 10^15
static const i128 S2 = SCALE * SCALE;                  // 10^30
static const i128 ONE = SCALE;
static const i128 LIM = (i128(1) << 126);              // signed safety bound
static const u128 LIMU = (u128(1) << 126);
static const i128 THETA = (i128)7494 * 1000000000LL;   // theta * SCALE, exact
static const long long MARGIN_SCALE = 1000000000000LL; // 10^12

static const int MIN_N = 81;
static const int MAX_N = 1200;
static const int MAX_B = 400;

struct Iv {
    i128 lo, hi;
};

// -----------------------------------------------------------------------------
// Checked integer arithmetic and directed rounding helpers.
// -----------------------------------------------------------------------------

static inline bool s_add(i128 a, i128 b, i128 &r) {
    if (b > 0) {
        if (a > LIM - b) return false;
    } else if (b < 0) {
        if (a < -LIM - b) return false;
    }
    r = a + b;
    return true;
}

static inline bool s_sub(i128 a, i128 b, i128 &r) {
    return s_add(a, -b, r);
}

static inline bool s_mul(i128 a, i128 b, i128 &r) {
    if (a == 0 || b == 0) {
        r = 0;
        return true;
    }
    u128 ua = (a < 0) ? (u128)(-a) : (u128)a;
    u128 ub = (b < 0) ? (u128)(-b) : (u128)b;
    // Fast path: both magnitudes at most 9e18 => product < 2^126.
    const u128 FAST = (u128)9000000000000000000ULL;
    if (ua > FAST || ub > FAST) {
        if (ua > LIMU / ub) return false;
    }
    r = a * b;
    return true;
}

static inline i128 abs_i128(i128 x) {
    return x < 0 ? -x : x;
}

static inline i128 floor_div_pos(i128 a, i128 b) {
    // a >= 0, b > 0
    return a / b;
}

static inline i128 ceil_div_pos(i128 a, i128 b) {
    // a >= 0, b > 0
    i128 q = a / b;
    if (a % b != 0) ++q;
    return q;
}

static inline i128 floor_div_signed(i128 a, i128 b) {
    // b > 0
    i128 q = a / b;
    i128 r = a % b;
    if (r != 0 && a < 0) --q;
    return q;
}

// Scaled operations: inputs are nonnegative scaled integers.
// Return the scaled representation of the indicated floor/ceil.
static inline bool scaled_mul_floor(i128 a, i128 b, i128 &r) {
    i128 p;
    if (!s_mul(a, b, p)) return false;
    r = p / SCALE; // p >= 0
    return true;
}

static inline bool scaled_mul_ceil(i128 a, i128 b, i128 &r) {
    i128 p;
    if (!s_mul(a, b, p)) return false;
    r = ceil_div_pos(p, SCALE);
    return true;
}

static inline bool scaled_div_floor(i128 a, i128 b, i128 &r) {
    // (a / b) scaled, with a >= 0 and b > 0 (both scaled integers)
    if (b <= 0) return false;
    i128 p;
    if (!s_mul(a, SCALE, p)) return false;
    r = floor_div_pos(p, b);
    return true;
}

static inline bool scaled_div_ceil(i128 a, i128 b, i128 &r) {
    if (b <= 0) return false;
    i128 p;
    if (!s_mul(a, SCALE, p)) return false;
    r = ceil_div_pos(p, b);
    return true;
}

// -----------------------------------------------------------------------------
// Interval operations. Every result encloses the exact real result.
// -----------------------------------------------------------------------------

static inline bool iv_add(const Iv &a, const Iv &b, Iv &o) {
    i128 l, h;
    if (!s_add(a.lo, b.lo, l) || !s_add(a.hi, b.hi, h)) return false;
    o = {l, h};
    return true;
}

static inline bool iv_sub(const Iv &a, const Iv &b, Iv &o) {
    i128 l, h;
    if (!s_sub(a.lo, b.hi, l) || !s_sub(a.hi, b.lo, h)) return false;
    o = {l, h};
    return true;
}

static inline bool iv_mul_pos(const Iv &a, const Iv &b, Iv &o) {
    // Requires a.lo >= 0 and b.lo >= 0.
    if (a.lo < 0 || b.lo < 0) return false;
    i128 lo, hi;
    if (!scaled_mul_floor(a.lo, b.lo, lo)) return false;
    if (!scaled_mul_ceil(a.hi, b.hi, hi)) return false;
    o = {lo, hi};
    return true;
}

static inline bool iv_mul_int(const Iv &a, long long k, Iv &o) {
    // Exact multiplication by an integer scalar (no scale division).
    i128 l, h;
    if (k >= 0) {
        if (!s_mul(a.lo, (i128)k, l) || !s_mul(a.hi, (i128)k, h)) return false;
    } else {
        if (!s_mul(a.hi, (i128)k, l) || !s_mul(a.lo, (i128)k, h)) return false;
    }
    o = {l, h};
    return true;
}

static inline bool iv_div_int_pos(const Iv &a, long long k, Iv &o) {
    // Exact denominator scalar k > 0, outward rounded.
    if (k <= 0 || a.lo < 0) return false;
    o.lo = floor_div_pos(a.lo, (i128)k);
    o.hi = ceil_div_pos(a.hi, (i128)k);
    return true;
}

static inline bool iv_div_pos(const Iv &a, const Iv &b, Iv &o) {
    // Requires a.lo >= 0 and b.lo > 0.
    if (a.lo < 0 || b.lo <= 0) return false;
    i128 lo, hi;
    if (!scaled_div_floor(a.lo, b.hi, lo)) return false;
    if (!scaled_div_ceil(a.hi, b.lo, hi)) return false;
    o = {lo, hi};
    return true;
}

static inline bool iv_recip_pos(const Iv &a, Iv &o) {
    // Requires a.lo > 0.
    if (a.lo <= 0 || a.hi <= 0) return false;
    i128 lo, hi;
    if (!scaled_div_floor(ONE, a.hi, lo)) return false;
    if (!scaled_div_ceil(ONE, a.lo, hi)) return false;
    o = {lo, hi};
    return true;
}

static inline bool iv_from_frac(long long num, long long den, Iv &o) {
    // num >= 0, den > 0.
    if (num < 0 || den <= 0) return false;
    i128 p;
    if (!s_mul((i128)num, SCALE, p)) return false;
    o.lo = floor_div_pos(p, (i128)den);
    o.hi = ceil_div_pos(p, (i128)den);
    return true;
}

static inline Iv iv_from_int(long long k) {
    return {(i128)k * SCALE, (i128)k * SCALE};
}

static inline bool iv_pow_pos(Iv base, int exp, Iv &out) {
    // base.lo >= 0; exact exponentiation by squaring with outward rounding.
    if (base.lo < 0) return false;
    Iv r = {ONE, ONE};
    while (exp > 0) {
        if (exp & 1) {
            if (!iv_mul_pos(r, base, r)) return false;
        }
        exp >>= 1;
        if (exp) {
            if (!iv_mul_pos(base, base, base)) return false;
        }
    }
    out = r;
    return true;
}

// -----------------------------------------------------------------------------
// Integer square root of an unsigned 128-bit integer (floor).
// Domain ensures x < 10^34, so the root is below 10^17.
// -----------------------------------------------------------------------------

static uint64_t isqrt_u128(u128 x) {
    uint64_t lo = 0;
    uint64_t hi = 100000000000000000ULL; // 10^17, hi^2 > 10^34
    while (lo + 1 < hi) {
        uint64_t mid = lo + (hi - lo) / 2;
        u128 sq = (u128)mid * (u128)mid;
        if (sq <= x) lo = mid;
        else hi = mid;
    }
    return lo;
}

static bool sqrt_scaled_upper(i128 c_upper, i128 &res) {
    // c_upper is an upper bound for c*SCALE, c >= 0.
    // Return an upper bound for sqrt(c)*SCALE.
    if (c_upper < 0) return false;
    i128 prod;
    if (!s_mul(c_upper, SCALE, prod)) return false;
    u128 x = (u128)prod;
    const u128 ROOT_LIMIT = (u128)100000000000000000ULL;
    if (x >= ROOT_LIMIT * ROOT_LIMIT) return false;
    uint64_t r = isqrt_u128(x);
    res = (i128)r + 1; // floor+1 is a safe strict upper bound
    return true;
}

static uint64_t sqrt_lo[MAX_N + 1];
static uint64_t sqrt_hi[MAX_N + 1];

static void init_sqrt_table() {
    for (int n = MIN_N; n <= MAX_N; ++n) {
        i128 x = (i128)n * S2; // n * SCALE^2 <= 1.2e33
        u128 ux = (u128)x;
        uint64_t r = isqrt_u128(ux);
        u128 sq = (u128)r * (u128)r;
        uint64_t up = r + (sq < ux ? 1 : 0);
        sqrt_lo[n] = r;
        sqrt_hi[n] = up;
    }
}

// -----------------------------------------------------------------------------
// Certificate evaluation for one key.
// -----------------------------------------------------------------------------

static Iv P[MAX_B + 1];
static Iv F[MAX_B + 1];
static Iv G[MAX_B + 1];
static Iv V[MAX_B + 1];
static i128 lamU[MAX_B + 1];
static i128 Lbar[MAX_B + 2];

struct KeyResult {
    int pass;
    int l;
    int t;
    long long margin;
};

// Value bounds for one date i. Returns false only on a guarded arithmetic
// overflow or an out-of-proof-domain binomial condition (then unresolved).
static bool compute_date(int n, int K, int b, int i) {
    Iv one = {ONE, ONE};
    Iv pbase;
    if (!iv_from_frac((long long)(n - i), n, pbase)) return false;
    Iv p;
    if (!iv_pow_pos(pbase, K, p)) return false;
    P[i] = p;

    // a = (b-i)/(n*p), d = 1-a
    Iv np, bi_num, a;
    if (!iv_mul_int(p, n, np)) return false;
    bi_num = iv_from_int(b - i);
    if (!iv_div_pos(bi_num, np, a)) return false;
    Iv d;
    if (!iv_sub(one, a, d)) return false;

    Iv dKm1;
    if (!iv_pow_pos(d, K - 1, dKm1)) return false;
    Iv pd, f;
    if (!iv_mul_pos(p, dKm1, pd)) return false;
    if (!iv_mul_pos(pd, d, f)) return false;
    F[i] = f;

    Iv km1a, factor, g;
    if (!iv_mul_int(a, K - 1, km1a)) return false;
    if (!iv_add(one, km1a, factor)) return false;
    if (!iv_mul_pos(pd, factor, g)) return false;
    G[i] = g;

    if (i == 0) {
        V[i] = {0, 0};
        return true;
    }

    // v_i = 1/p_i - 1 + (n-1)*((1-x)^K - 1), x=i/((n-1)(n-i)).
    Iv recip, v1;
    if (!iv_recip_pos(p, recip)) return false;
    if (!iv_sub(recip, one, v1)) return false;

    long long den_x = (long long)(n - 1) * (long long)(n - i);
    if ((long long)K * (long long)i >= den_x) {
        // The consecutive-binomial proof requires K*x < 1.
        return false;
    }
    Iv x;
    if (!iv_from_frac(i, den_x, x)) return false;

    // Binomial terms T_j = C(K,j) x^j via the exact recurrence
    // T_j = T_(j-1) * (x*(K-j+1)/j).  Forming the factor before multiplying
    // keeps underflow quantization at one raw unit per term (no comb blow-up).
    Iv zpow;
    int m = (K <= 6) ? K : 6;
    {
        Iv sum = one;
        Iv tj = one;
        for (int j = 1; j <= m; ++j) {
            Iv bin_factor, bj, term;
            if (!iv_mul_int(x, (long long)(K - j + 1), bin_factor)) return false;
            if (!iv_div_int_pos(bin_factor, j, bj)) return false;
            if (!iv_mul_pos(tj, bj, term)) return false;
            tj = term;
            if (j & 1) {
                if (!iv_sub(sum, term, sum)) return false;
            } else {
                if (!iv_add(sum, term, sum)) return false;
            }
        }
        if (K <= 6) {
            zpow = sum;
        } else {
            // Seventh term T_7, whose tail bound applies for even m=6.
            Iv bin_factor, bj, t7;
            if (!iv_mul_int(x, (long long)(K - 6), bin_factor)) return false;
            if (!iv_div_int_pos(bin_factor, 7, bj)) return false;
            if (!iv_mul_pos(tj, bj, t7)) return false;
            // m=6 is even: exact tail is between -T7 and 0.
            i128 zlo;
            if (!s_sub(sum.lo, t7.hi, zlo)) return false;
            zpow = {zlo, sum.hi};
        }
    }

    Iv zminus, term2, v;
    if (!iv_sub(zpow, one, zminus)) return false;
    if (!iv_mul_int(zminus, n - 1, term2)) return false;
    if (!iv_add(v1, term2, v)) return false;
    if (v.hi < 0 || v.lo > v.hi) return false;
    if (v.lo < 0) v.lo = 0; // v_i >= 0 is a theorem of the domain.
    V[i] = v;
    return true;
}

static bool certify_minimizer(int b, int l) {
    for (int i = 0; i <= b; ++i) {
        if (i == l) continue;
        if (!(F[i].lo > F[l].hi)) return false;
    }
    return true;
}

static bool compute_j_upper(int n, int K, int b, int l, i128 &J) {
    int R = n - K * l;
    if (R <= 0 || l >= b) return false;
    i128 pU = P[l].hi;
    i128 pL = P[l].lo;
    i128 vU = V[l].hi;
    if (pU <= 0 || pL <= 0 || vU < 0) return false;

    i128 pvU, p2U, p2vU;
    if (!scaled_mul_ceil(pU, vU, pvU)) return false;
    if (!scaled_mul_ceil(pU, pU, p2U)) return false;
    if (!scaled_mul_ceil(p2U, vU, p2vU)) return false;

    // J1 = 4 p v / 9
    i128 tmp, J1;
    if (!s_mul(pvU, (i128)4, tmp)) return false;
    J1 = ceil_div_pos(tmp, 9);

    // J2 = K(K-1)(b-l)^2 n p^2 v / (2 R^3)
    i128 C2 = (i128)K * (K - 1) * (b - l) * (b - l) * n;
    i128 num2, J2;
    if (!s_mul(p2vU, C2, num2)) return false;
    i128 den2 = (i128)2 * R * R * R;
    J2 = ceil_div_pos(num2, den2);

    // J3 = 2 n p^2 v / (9 R)
    i128 num3, J3;
    if (!s_mul(p2vU, (i128)2 * n, num3)) return false;
    J3 = ceil_div_pos(num3, (i128)9 * R);

    // J4 = 4 n p^2 v / (9 (n p + R))
    // numerator is a scaled upper bound; denominator uses a lower p.
    i128 num4, npL, npR_L, den4L, J4;
    if (!s_mul(p2vU, (i128)4 * n, num4)) return false;
    if (!s_mul(pL, (i128)n, npL)) return false;
    if (!s_add(npL, (i128)R * SCALE, npR_L)) return false;
    if (npR_L <= 0) return false;
    if (!s_mul(npR_L, (i128)9, den4L)) return false;
    if (!scaled_div_ceil(num4, den4L, J4)) return false;

    J = std::min(std::min(J1, J2), std::min(J3, J4));
    return true;
}

// Test one neighbouring pair. On success returns an upper bound for J+Y,
// a lower bound for Delta, an upper bound for |g_t-g_(t+1)|, upper v_t,
// and the final margin lower bound (if the strict tests pass).
static bool certify_pair(int n, int K, int b, int l, int q, int &t_out,
                         long long &margin_out) {
    int t = std::min(l, q);
    if (t < 0 || t + 1 > b) return false;

    // Even at date zero where the noise vanishes, verify the sign
    // explicitly. This is redundant by convexity and equal endpoint values.
    if (t>0 && F[0].lo <= F[t].hi) return false;
    // Outer-date positivity and lambda upper bounds.
    for (int i = 0; i <= b; ++i) lamU[i] = 0;
    for (int i = 1; i <= b; ++i) {
        if (i == t || i == t + 1) continue;
        int e = (i <= t) ? t : t + 1;
        if (!(F[i].lo > F[e].hi)) return false; // strict f_i - f_e > 0
        i128 diffL;
        if (!s_sub(F[i].lo, F[e].hi, diffL)) return false;
        if (diffL <= 0) return false;

        i128 glo, ghi;
        if (!s_sub(G[i].lo, G[e].hi, glo)) return false;
        if (!s_sub(G[i].hi, G[e].lo, ghi)) return false;
        i128 dgU = std::max(abs_i128(glo), abs_i128(ghi));
        i128 sqU;
        if (!scaled_mul_ceil(dgU, dgU, sqU)) return false;

        i128 denL;
        if (!s_mul(diffL, (i128)4, denL)) return false;
        if (denL <= 0) return false;

        i128 lambdaU;
        if (!scaled_div_ceil(sqU, denL, lambdaU)) return false;
        lamU[i] = lambdaU;
    }

    Lbar[b + 1] = 0;
    for (int i = b; i >= 0; --i) {
        Lbar[i] = std::max(lamU[i], Lbar[i + 1]);
    }

    // Y = sum_{i=1}^b L_i (v_i-v_(i-1)) (since v_0=0, L_(b+1)=0).
    // Here L_i <= Lbar[i] and v_i-v_(i-1) <= V[i].hi-V[i-1].lo; both
    // factors are nonnegative by the exact monotonicity of v.
    i128 YU = 0;
    for (int i = 1; i <= b; ++i) {
        i128 dU;
        if (!s_sub(V[i].hi, V[i - 1].lo, dU)) return false;
        if (dU < 0) return false;
        i128 term;
        if (!scaled_mul_ceil(Lbar[i], dU, term)) return false;
        if (!s_add(YU, term, YU)) return false;
    }

    i128 JU;
    if (!compute_j_upper(n, K, b, l, JU)) return false;

    // Delta = |f_t - f_(t+1)|: lower bound.
    i128 dlo, dhi;
    if (!s_sub(F[t].lo, F[t + 1].hi, dlo)) return false;
    if (!s_sub(F[t].hi, F[t + 1].lo, dhi)) return false;
    i128 DeltaL;
    if (dlo > 0) DeltaL = dlo;
    else if (dhi < 0) DeltaL = -dhi;
    else DeltaL = 0;
    if (DeltaL < 0) return false;

    // D = |g_t - g_(t+1)|: upper bound.
    i128 gl, gh;
    if (!s_sub(G[t].lo, G[t + 1].hi, gl)) return false;
    if (!s_sub(G[t].hi, G[t + 1].lo, gh)) return false;
    i128 DU = std::max(abs_i128(gl), abs_i128(gh));

    i128 vU = V[t].hi;
    if (vU < 0) return false;

    // Sum J+Y upper bound.
    i128 sumJY;
    if (!s_add(JU, YU, sumJY)) return false;

    // L upper bound: (J+Y)/sqrt(n) + (sqrt(n*Delta^2+D^2*v_t)-sqrt(n)*Delta)/2.
    // Use DeltaL (the function is nonincreasing in Delta >= 0).
    i128 Delta2U, D2U, D2vU;
    if (!scaled_mul_ceil(DeltaL, DeltaL, Delta2U)) return false;
    if (!scaled_mul_ceil(DU, DU, D2U)) return false;
    if (!scaled_mul_ceil(D2U, vU, D2vU)) return false;
    i128 nDelta2U;
    if (!s_mul(Delta2U, (i128)n, nDelta2U)) return false;
    i128 cU;
    if (!s_add(nDelta2U, D2vU, cU)) return false;
    i128 Ahi;
    if (!sqrt_scaled_upper(cU, Ahi)) return false;

    i128 Blo;
    if (!scaled_mul_floor((i128)sqrt_lo[n], DeltaL, Blo)) return false;
    i128 diffAB;
    if (!s_sub(Ahi, Blo, diffAB)) return false;
    if (diffAB < 0) return false;
    i128 term2U = ceil_div_pos(diffAB, 2);

    i128 term1U;
    if (!scaled_div_ceil(sumJY, (i128)sqrt_lo[n], term1U)) return false;
    i128 LU;
    if (!s_add(term1U, term2U, LU)) return false;

    if (!(LU < THETA)) return false;
    i128 gapS = THETA - LU; // strict positive scaled gap
    i128 scaledGap;
    if (!s_mul(gapS, (i128)MARGIN_SCALE, scaledGap)) return false;
    long long margin = (long long)(scaledGap / SCALE); // floor, >= 0
    if (margin <= 0) return false;

    // Equivalent residual tests, with matching outward bounds:
    // R0 = theta*sqrt(n)-J-Y > 0 and n*D^2*v_t < 4*R0*(R0+n*Delta).
    i128 thetaSqrtL;
    if (!scaled_mul_floor(THETA, (i128)sqrt_lo[n], thetaSqrtL)) return false;
    i128 R0L;
    if (!s_sub(thetaSqrtL, sumJY, R0L)) return false;
    if (R0L <= 0) return false;

    i128 nDeltaL;
    if (!s_mul(DeltaL, (i128)n, nDeltaL)) return false;
    i128 sumR;
    if (!s_add(R0L, nDeltaL, sumR)) return false;
    i128 prodL;
    if (!scaled_mul_floor(R0L, sumR, prodL)) return false;
    i128 rhsL;
    if (!s_mul(prodL, (i128)4, rhsL)) return false;
    i128 lhsU;
    if (!s_mul(D2vU, (i128)n, lhsU)) return false;
    if (!(lhsU < rhsL)) return false;

    t_out = t;
    margin_out = margin;
    return true;
}

static KeyResult evaluate_key(int n, int K, int b) {
    KeyResult res{0, -1, -1, 0};

    // Compute all date intervals.
    for (int i = 0; i <= b; ++i) {
        if (!compute_date(n, K, b, i)) return res;
    }

    // Choose a minimizer candidate and certify it by strict interval separation.
    int l = -1;
    i128 bestMid = 0;
    bool have = false;
    for (int i = 1; i < b; ++i) {
        i128 mid;
        if (!s_add(F[i].lo, F[i].hi, mid)) return res;
        if (!have || mid < bestMid) {
            have = true;
            bestMid = mid;
            l = i;
        }
    }
    if (!have) return res;

    if (!certify_minimizer(b, l)) {
        // Rare fallback: try any other interior index that can be a minimum.
        int found = -1;
        for (int cand = 1; cand < b; ++cand) {
            if (cand == l) continue;
            if (F[cand].lo > F[l].hi) continue; // cannot improve on current l
            if (certify_minimizer(b, cand)) {
                found = cand;
                break;
            }
        }
        if (found < 0) return res;
        l = found;
    }

    // Try the two neighbours; stop at the first strict passing certificate.
    int qs[2] = {l - 1, l + 1};
    for (int z = 0; z < 2; ++z) {
        int q = qs[z];
        if (q < 0 || q > b) continue;
        int t;
        long long margin;
        if (certify_pair(n, K, b, l, q, t, margin)) {
            res.pass = 1;
            res.l = l;
            res.t = t;
            res.margin = margin;
            return res;
        }
    }
    return res;
}

// -----------------------------------------------------------------------------
// Self-tests: directed rounding, negative sign, strict boundaries, and the
// specified R0=-10 counterexample.
// -----------------------------------------------------------------------------

static int test_count = 0;
static int test_fail = 0;

static void check(bool cond, const char *name) {
    ++test_count;
    if (!cond) {
        ++test_fail;
        std::fprintf(stderr, "SELF-TEST FAIL: %s\n", name);
    }
}

static bool residual_accept(i128 R0L, i128 DeltaL, i128 lhsU, int n) {
    // All arguments are scaled integers. This is the exact guarded form of
    // R0>0 && n*D^2*v_t < 4*R0*(R0+n*Delta).
    if (R0L <= 0) return false;
    i128 nDelta, sum, prod, rhs;
    if (!s_mul(DeltaL, (i128)n, nDelta)) return false;
    if (!s_add(R0L, nDelta, sum)) return false;
    if (!scaled_mul_floor(R0L, sum, prod)) return false;
    if (!s_mul(prod, (i128)4, rhs)) return false;
    return lhsU < rhs;
}

static int run_self_tests() {
    // Directed rounding: truncation toward zero is not acceptable.
    check(floor_div_signed(-1, 3) == -1, "floor_div_signed(-1,3)");
    check(floor_div_signed(1, 3) == 0, "floor_div_signed(1,3)");
    check(floor_div_signed(-4, 3) == -2, "floor_div_signed(-4,3)");
    check(ceil_div_pos(1, 3) == 1, "ceil_div_pos(1,3)");
    check(ceil_div_pos(3, 3) == 1, "ceil_div_pos(3,3)");
    check(floor_div_pos(2, 3) == 0, "floor_div_pos(2,3)");

    // Fraction enclosure and sign-sensitive subtraction.
    Iv f13, f23;
    check(iv_from_frac(1, 3, f13), "from_frac(1/3)");
    check(iv_from_frac(2, 3, f23), "from_frac(2/3)");
    check(f13.lo * 3 <= SCALE && f13.hi * 3 >= SCALE, "enclose 1/3");
    Iv diff;
    check(iv_sub(f13, f23, diff), "sub(1/3,2/3)");
    check(diff.lo <= -(ONE / 3) && diff.hi >= -(ONE / 3), "negative difference enclosure");

    // Positive interval multiplication encloses and rounds outward.
    Iv two = iv_from_int(2), three = iv_from_int(3), prod;
    check(iv_mul_pos(f13, three, prod), "mul 1/3 * 3");
    check(prod.lo <= ONE && prod.hi >= ONE, "enclose 1");
    check(iv_div_pos(Iv{ONE, ONE}, two, prod), "div 1/2");
    check(prod.lo * 2 <= SCALE && prod.hi * 2 >= SCALE, "enclose 1/2");

    // Square-root bounds enclose exact roots; tables are checked at boundaries.
    {
        i128 c = (i128)2 * SCALE; // c_upper = 2*SCALE
        i128 sr;
        check(sqrt_scaled_upper(c, sr), "sqrt_scaled_upper(2)");
        u128 ssq = (u128)sr * (u128)sr;
        u128 target = (u128)2 * (u128)SCALE * (u128)SCALE;
        check(ssq >= target, "sqrt upper encloses sqrt(2)");
        for (int nn : {81, 1200}) {
            u128 x = (u128)nn * (u128)SCALE * (u128)SCALE;
            u128 l2 = (u128)sqrt_lo[nn] * (u128)sqrt_lo[nn];
            u128 h2 = (u128)sqrt_hi[nn] * (u128)sqrt_hi[nn];
            check(l2 <= x && h2 >= x, "sqrt table enclosure");
        }
    }
    check(!iv_mul_pos(Iv{-ONE, -ONE}, Iv{ONE, ONE}, prod),
          "mul_pos rejects negative operands");
    check(!iv_div_pos(Iv{ONE, ONE}, Iv{0, 0}, prod),
          "div_pos rejects zero denominator");

    // Overflow guard returns false instead of wrapping.
    i128 big = LIM;
    i128 tmp = 0;
    check(!s_mul(big, 2, tmp), "overflow guard rejects LIM*2");
    check(!s_mul(-big, 2, tmp), "overflow guard rejects -LIM*2");
    check(s_mul(big, 1, tmp) && tmp == LIM, "safe product at LIM");

    // Exact specified counterexample: R0=-10, Delta=0, n*D^2*v_t=1.
    // A naive squared test would see 1 < 4*(-10)*(-10)=400 and accept.
    i128 neg10 = -(i128)10 * SCALE;
    i128 zero = 0;
    i128 oneScaled = SCALE;
    check(!residual_accept(neg10, zero, oneScaled, 81),
          "reject R0=-10 counterexample");
    check(!residual_accept(0, zero, oneScaled, 81), "reject R0=0 boundary");
    check(!residual_accept(-1, zero, 0, 81), "reject R0=-1/SCALE boundary");

    // Strict second inequality boundaries.
    i128 R0p = (i128)5 * SCALE; // R0=5, Delta=0 => rhs=4*25=100
    check(!residual_accept(R0p, zero, (i128)100 * SCALE, 81),
          "reject equality nD2v == 4 R0^2");
    check(!residual_accept(R0p, zero, (i128)100 * SCALE + 1, 81),
          "reject nD2v > 4 R0^2");
    check(residual_accept(R0p, zero, (i128)100 * SCALE - 1, 81),
          "accept nD2v < 4 R0^2");
    // Nonzero Delta boundary: R0=2, Delta=3, n=5 => rhs=4*2*(2+15)=136.
    i128 R0_2 = (i128)2 * SCALE;
    i128 Delta_3 = (i128)3 * SCALE;
    check(!residual_accept(R0_2, Delta_3, (i128)136 * SCALE, 5),
          "reject nonzero-Delta equality boundary");
    check(residual_accept(R0_2, Delta_3, (i128)136 * SCALE - 1, 5),
          "accept just below nonzero-Delta boundary");

    // Positive actual key and a conservatively unresolved actual key.
    KeyResult r = evaluate_key(81, 3, 3);
    check(r.pass == 1 && r.l > 0 && r.l < 3 && r.margin > 0,
          "known feasible key 81,3,3");
    KeyResult u = evaluate_key(81, 3, 27);
    check(u.pass == 0 && u.l == -1 && u.t == -1 && u.margin == 0,
          "known unresolved key 81,3,27");

    // Determinism check for one key.
    KeyResult r2 = evaluate_key(81, 3, 3);
    check(r2.pass == r.pass && r2.l == r.l && r2.t == r.t &&
          r2.margin == r.margin, "deterministic repeat");

    std::fprintf(stderr, "self-test: %d checks, %d failed\n", test_count,
                 test_fail);
    return test_fail == 0 ? 0 : 1;
}

// -----------------------------------------------------------------------------
// Domain generation and CLI.
// -----------------------------------------------------------------------------

static void usage() {
    std::fprintf(stderr,
        "usage: ./second [--min-n A] [--max-n B] [--self-test]\n"
        "  default domain: 81 <= n <= 1200, K >= 3, b >= 3, K*b <= n\n"
        "  enumeration order: b outer, K next, n inner\n"
        "  stdout lines: n K b pass l t margin\n");
}

int main(int argc, char **argv) {
    int min_n = MIN_N;
    int max_n = MAX_N;
    bool self_test = false;

    for (int i = 1; i < argc; ++i) {
        if (std::strcmp(argv[i], "--self-test") == 0) {
            self_test = true;
        } else if (std::strcmp(argv[i], "--min-n") == 0) {
            if (i + 1 >= argc) { usage(); return 2; }
            min_n = std::atoi(argv[++i]);
        } else if (std::strcmp(argv[i], "--max-n") == 0) {
            if (i + 1 >= argc) { usage(); return 2; }
            max_n = std::atoi(argv[++i]);
        } else if (std::strcmp(argv[i], "--help") == 0) {
            usage();
            return 0;
        } else {
            usage();
            return 2;
        }
    }

    init_sqrt_table();

    if (self_test) {
        return run_self_tests();
    }

    if (min_n < MIN_N || max_n > MAX_N || min_n > max_n) {
        std::fprintf(stderr, "invalid n range: require 81 <= min-n <= max-n <= 1200\n");
        return 2;
    }

    std::setvbuf(stdout, nullptr, _IOFBF, 1 << 20);
    auto t0 = std::chrono::steady_clock::now();

    long long total = 0, passed = 0, unresolved = 0;

    for (int b = 3; b <= max_n / 3; ++b) {
        int Kmax = max_n / b;
        for (int K = 3; K <= Kmax; ++K) {
            int nlo = std::max(min_n, K * b);
            if (nlo > max_n) continue;
            for (int n = nlo; n <= max_n; ++n) {
                KeyResult r = evaluate_key(n, K, b);
                std::printf("%d %d %d %d %d %d %lld\n",
                            n, K, b, r.pass, r.l, r.t, r.margin);
                ++total;
                if (r.pass) ++passed;
                else ++unresolved;
            }
        }
    }

    if (std::fflush(stdout) != 0 || std::ferror(stdout)) return 3;
    auto t1 = std::chrono::steady_clock::now();
    long long ms = std::chrono::duration_cast<std::chrono::milliseconds>(t1 - t0).count();
    std::fprintf(stderr, "total=%lld pass=%lld unresolved=%lld elapsed_ms=%lld\n",
                 total, passed, unresolved, ms);
    return 0;
}
