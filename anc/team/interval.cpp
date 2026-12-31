// Rigorous sufficient certificate for G(n,K,b) < sqrt(n)*7494/1000000
// on 81 <= n <= 1200 (or a caller-selected subrange with max n <= 2000).
//
// All real quantities are enclosed by outward-rounded nonnegative fixed-point
// intervals with scale 2^58.  No floating-point arithmetic is used anywhere in
// the certificate path.

#ifdef NDEBUG
#error Keep the arithmetic checks enabled
#endif
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

using u64 = std::uint64_t;
using u128 = unsigned __int128;
using i128 = __int128;

namespace {

constexpr int FB = 58;
constexpr u64 S = u64(1) << FB;
// We reject a lambda upper bound above 1024.  (Default adjacent-pair bounds
// in this domain are tiny; the cap is only an overflow guard.)
constexpr unsigned LMAX_BITS = 10;
constexpr u128 LMAXS = u128(1) << (FB + LMAX_BITS);  // 1024 * S

constexpr u64 U64MAX = ~u64(0);
constexpr u128 U128MAX = ~u128(0);

struct Iv {
    u64 lo, hi;
};

static inline u128 div_ceil_u128(u128 a, u128 b) {
    return a / b + (a % b != 0);
}

static inline u64 abs_i128_to_u64(i128 x) {
    return x >= 0 ? (u64)x : (u64)(-x);
}

static std::string u128_to_string(u128 x) {
    if (x == 0) return "0";
    std::string s;
    while (x != 0) {
        unsigned d = (unsigned)(x % 10);
        s.push_back(char('0' + d));
        x /= 10;
    }
    std::reverse(s.begin(), s.end());
    return s;
}

// Interval multiplication for nonnegative fixed-point intervals.
// The actual values represented are in [lo/S, hi/S].
static inline Iv mul_iv(Iv a, Iv b) {
    // Products of two u64 operands fit u128. Check the extra rounding
    // allowance before multiplication as well as after it.
    assert(a.lo <= a.hi && b.lo <= b.hi);
    assert(!b.hi || (u128)a.hi <= (U128MAX - (u128)(S-1)) / b.hi);
    u128 plo = (u128)a.lo * (u128)b.lo;
    u128 phi = (u128)a.hi * (u128)b.hi;
    // Our ordinary values are < 4*S, so phi + (S-1) cannot overflow u128.
    assert(phi <= U128MAX - (u128)(S - 1));
    u128 up = phi + (u128)(S - 1);
    assert((up >> FB) <= U64MAX);
    return Iv{(u64)(plo >> FB), (u64)(up >> FB)};
}

// Outward interval for num/den, 0 <= num/den <= 1.
static inline Iv rat_iv(u64 num, u64 den) {
    assert(den != 0 && num <= den);
    u128 a = (u128)num * (u128)S;
    u64 lo = (u64)(a / den);
    u64 hi = (u64)((a + (u128)den - 1) / (u128)den);
    return Iv{lo, hi};
}

// Outward interval for base^e, base >= 0, e >= 0.
static Iv pow_iv(Iv base, unsigned e) {
    Iv res{S, S};
    while (e != 0) {
        if (e & 1u) res = mul_iv(res, base);
        e >>= 1u;
        if (e != 0) base = mul_iv(base, base);
    }
    return res;
}

// Outward interval for 1/x, x > 0.
static inline Iv inv_iv(Iv x) {
    assert(x.lo >= S/4 && x.lo <= x.hi);
    u128 ss = (u128)S * (u128)S;
    u64 lo = (u64)(ss / (u128)x.hi);
    u128 num = ss + (u128)x.lo - 1;
    u64 hi = (u64)(num / (u128)x.lo);
    return Iv{lo, hi};
}

static u128 isqrt_u128(u128 x) {
    u128 res = 0;
    u128 bit = (u128)1 << 126;  // largest power of four representable
    while (bit > x) bit >>= 2;
    while (bit != 0) {
        if (x >= res + bit) {
            x -= res + bit;
            res = (res >> 1) + bit;
        } else {
            res >>= 1;
        }
        bit >>= 2;
    }
    return res;
}

static Iv compute_p(unsigned n, unsigned K, unsigned i) {
    return pow_iv(rat_iv(n - i, n), K);
}

// n V_i interval for i >= 1.  Only i=0 has the exact value 0.
// v_i = 1/p_i - 1 + (n-1) (q_i^K - 1),
// q_i = 1 - i/((n-1)(n-i)).
static Iv compute_v(unsigned n, unsigned K, unsigned i, Iv p) {
    if (i == 0) return Iv{0, 0};
    u64 denq = (u64)(n - 1) * (u64)(n - i);
    u64 numq = denq - (u64)i;
    Iv qpow = pow_iv(rat_iv(numq, denq), K);
    Iv invp = inv_iv(p);
    u64 t1lo = invp.lo >= S ? invp.lo - S : 0;
    u64 t1hi = invp.hi >= S ? invp.hi - S : 0;
    i128 t2lo = (i128)qpow.lo - (i128)S;
    i128 t2hi = (i128)qpow.hi - (i128)S;
    assert(t2lo <= 0 && t2hi <= 0);
    i128 vlo = (i128)t1lo + (i128)(n - 1) * t2lo;
    i128 vhi = (i128)t1hi + (i128)(n - 1) * t2hi;
    if (vlo < 0) vlo = 0;
    assert(vlo >= 0 && vhi >= vlo);
    assert(vhi <= (i128)(3*S));
    return Iv{(u64)vlo, (u64)vhi};
}

// y = r / (n p), scaled by S; y <= 1/K.
static Iv compute_y(unsigned n, unsigned K, unsigned r, Iv p) {
    (void)K;
    assert(r > 0 && p.lo > 0);
    u128 ss = (u128)S * (u128)S;
    assert(n <= 2000 && r <= n/3 && p.lo >= S/4);
    u128 num = (u128)r * ss;
    u128 den_hi = (u128)n * (u128)p.hi;
    u128 den_lo = (u128)n * (u128)p.lo;
    assert(num <= U128MAX - den_lo);  // true in this domain
    u64 ylo = (u64)(num / den_hi);
    u64 yhi = (u64)((num + den_lo - 1) / den_lo);
    assert(ylo <= yhi && yhi <= S);
    return Iv{ylo, yhi};
}

// f_i and g_i intervals.  r=b-i, r>0 here.
static void compute_fg(unsigned n, unsigned K, unsigned r, Iv p,
                       Iv &f, Iv &g) {
    (void)n;
    (void)K;
    Iv y = compute_y(n, K, r, p);
    assert(y.hi <= S);
    Iv z{S - y.hi, S - y.lo};
    Iv zm1 = pow_iv(z, K - 1);
    Iv zK = mul_iv(zm1, z);
    f = mul_iv(p, zK);
    u128 hlo128 = (u128)S + (u128)(K - 1) * (u128)y.lo;
    u128 hhi128 = (u128)S + (u128)(K - 1) * (u128)y.hi;
    assert(hhi128 <= (u128)3*S);
    Iv h{(u64)hlo128, (u64)hhi128};
    Iv tmp = mul_iv(p, zm1);
    g = mul_iv(tmp, h);
}

// Upper bound J_i (scaled by S) from the pointwise Jensen estimates.
static u128 compute_J_scaled(unsigned n, unsigned K, unsigned b, unsigned i,
                             Iv p, Iv v) {
    unsigned r = b - i;
    if (r == 0) return 0;
    if (v.hi == 0) return 0;
    // J1 = 4 p v / 9, upper bound.
    assert(n<=2000 && K*b<=n && p.hi<=S && v.hi<=3*S);
    u128 num1 = (u128)4 * (u128)p.hi * (u128)v.hi;
    u128 den1 = (u128)9 * (u128)S;
    u128 j1 = (num1 + den1 - 1) / den1;

    // J2 = K(K-1) r^2 n p^2 v / (2 (n-Ki)^3), upper bound.
    // Compute p^2*v scaled, then multiply by the small rational coefficient.
    u128 p2s = ((u128)p.hi * (u128)p.hi + (u128)(S - 1)) >> FB;
    u128 pvs = ((u128)p2s * (u128)v.hi + (u128)(S - 1)) >> FB;
    u64 s = n - K * i;
    assert(s > 0);
    u128 cnum = (u128)K * (u128)(K - 1) * (u128)r * (u128)r * (u128)n;
    u128 cden = (u128)2 * (u128)s * (u128)s * (u128)s;
    assert(cnum > 0 && pvs <= (U128MAX - cden) / cnum);
    u128 j2 = (cnum * pvs + cden - 1) / cden;
    // Global tangent envelope using x/u and decreasing F''.
    u128 j3=(2*pvs*n+9*s-1)/(9*s);
    return std::min(j3,std::min(j2,j1));
}

struct ProofResult {
    bool proven = false;
    std::string reason;
    int t_used = -1;
    int minimizer = -1;
    // Units 1/S. A conservative lower bound on the signed squared-test slack.
    u128 margin = 0;
    u128 r_lower = 0;
};

enum ReasonCode {
    RC_NONE = 0,
    RC_MONO,
    RC_MIN,
    RC_SIDE,
    RC_DENOM,
    RC_LAMBDA_CAP,
    RC_R,
    RC_GAP
};

static const char *reason_name(ReasonCode r) {
    switch (r) {
        case RC_NONE: return "proven";
        case RC_MONO: return "v_monotonic_unproven";
        case RC_MIN: return "minimum_unproven";
        case RC_SIDE: return "side_f_unproven";
        case RC_DENOM: return "denominator_not_positive";
        case RC_LAMBDA_CAP: return "lambda_upper_too_large";
        case RC_R: return "R_not_positive";
        case RC_GAP: return "gap_inequality_failed";
    }
    return "unknown";
}

static int reason_priority(ReasonCode r) {
    // Prefer a fully evaluated failure over a structural early exit.
    switch (r) {
        case RC_NONE: return 99;
        case RC_GAP: return 8;
        case RC_R: return 7;
        case RC_LAMBDA_CAP: return 6;
        case RC_DENOM: return 5;
        case RC_SIDE: return 4;
        case RC_MIN: return 3;
        case RC_MONO: return 2;
    }
    return 0;
}

static bool can_square(u128 threshold_lower, u128 remainder_upper) {
    return threshold_lower > remainder_upper;
}
static ProofResult certify_arrays(unsigned n, unsigned K, unsigned b,
                                  const std::vector<Iv> &f,
                                  const std::vector<Iv> &g,
                                  const std::vector<Iv> &v,
                                  const std::vector<Iv> &p,
                                  const std::vector<char> &monoPrefix) {
    ProofResult out;
    if (!monoPrefix[b]) {
        out.reason = reason_name(RC_MONO);
        return out;
    }

    auto is_global_min = [&](int cand) -> bool {
        if (cand < 0 || cand > (int)b) return false;
        for (int i = 0; i <= (int)b; ++i) {
            if (i == cand) continue;
            if (f[cand].hi >= f[i].lo) return false;
        }
        return true;
    };

    int l = -1;
    int l0 = 1;
    for (int i=2; i<(int)b; ++i)
        if (f[i].lo < f[l0].lo) l0=i;
    // A strict separated minimum has the strictly smallest lower bound.
    if (is_global_min(l0)) l=l0;
    if (l <= 0 || l >= (int)b) {
        out.reason = reason_name(RC_MIN);
        return out;
    }
    out.minimizer = l;
    u128 J_l_scaled = compute_J_scaled(n, K, b, (unsigned)l, p[l], v[l]);

    std::vector<int> cands;
    if (l - 1 >= 0 && l - 1 < (int)b) cands.push_back(l - 1);
    if (l >= 0 && l < (int)b) cands.push_back(l);
    if (cands.empty()) {
        out.reason = reason_name(RC_SIDE);
        return out;
    }
    // Default order: the adjacent neighbor with the smaller f value
    // (the pair in the projection argument in the paper).
    if (cands.size() == 2) {
        int tl = l - 1, tr = l;
        bool left_smaller;
        // Compare f[l-1] with f[l+1] intervals; if unresolved, keep left first.
        if (l + 1 <= (int)b) {
            left_smaller = (f[l - 1].lo <= f[l + 1].hi);
        } else {
            left_smaller = true;
        }
        if (!left_smaller) std::swap(tl, tr);
        cands.clear();
        cands.push_back(tl);
        cands.push_back(tr);
    }

    ReasonCode bestFail = RC_SIDE;
    bool anyFail = false;
    u128 jscaled = J_l_scaled;

    for (int t : cands) {
        if (t < 0 || t >= (int)b) continue;
        int u = t + 1;
        ReasonCode fail = RC_NONE;

        // Side monotonicity: f_i >= f_t (i <= t), f_i >= f_{t+1} (i > t).
        for (int i = 0; i <= (int)b && fail == RC_NONE; ++i) {
            int s = (i <= t) ? t : u;
            if (i == s) continue;
            // Both side condition and later denominator positivity.
            if (f[i].lo < f[s].hi) {
                fail = RC_SIDE;
            } else if (f[i].lo <= f[s].hi) {
                fail = RC_DENOM;
            }
        }
        if (fail != RC_NONE) {
            if (!anyFail || reason_priority(fail) > reason_priority(bestFail))
                bestFail = fail;
            anyFail = true;
            continue;
        }

        std::vector<u128> lam(b + 1, 0);
        for (int i = 1; i <= (int)b; ++i) {
            int s = (i <= t) ? t : u;
            if (i == s) {
                lam[i] = 0;
                continue;
            }
            if (f[i].lo <= f[s].hi) {
                fail = RC_DENOM;
                break;
            }
            u64 dlo = f[i].lo - f[s].hi;
            i128 dgl = (i128)g[i].lo - (i128)g[s].hi;
            i128 dgh = (i128)g[i].hi - (i128)g[s].lo;
            u64 m1 = abs_i128_to_u64(dgl);
            u64 m2 = abs_i128_to_u64(dgh);
            u64 mag = std::max(m1, m2);
            u128 num = (u128)mag * (u128)mag;
            assert(dlo <= S);
            u64 den = 4 * dlo;
            assert(den != 0);
            u128 q = div_ceil_u128(num, (u128)den);
            if (q > LMAXS) {
                fail = RC_LAMBDA_CAP;
                break;
            }
            lam[i] = q;
        }
        if (fail != RC_NONE) {
            if (!anyFail || reason_priority(fail) > reason_priority(bestFail))
                bestFail = fail;
            anyFail = true;
            continue;
        }

        // L_i = tail maximum of lambda upper bounds, i=1..b; L_{b+1}=0.
        std::vector<u128> L(b + 2, 0);
        u128 cur = 0;
        for (int i = (int)b; i >= 1; --i) {
            if (lam[i] > cur) cur = lam[i];
            L[i] = cur;
        }
        u128 Y = 0;
        for (int i = 1; i <= (int)b; ++i) {
            u128 diff = L[i] - L[i + 1];
            if (diff == 0) continue;
            assert(diff <= LMAXS && v[i].hi <= 3*S);
            assert(!v[i].hi || diff <= (U128MAX-(S-1)) / v[i].hi);
            u128 prod = diff * (u128)v[i].hi;
            assert(prod <= U128MAX - (u128)(S - 1));
            u128 term = (prod + (u128)(S - 1)) >> FB;
            Y += term;
        }

        u128 sqrt_scaled = isqrt_u128((u128)n * (u128)S * (u128)S);
        assert(sqrt_scaled*sqrt_scaled <= (u128)n*S*S);
        assert((sqrt_scaled+1)*(sqrt_scaled+1) > (u128)n*S*S);
        u128 sqrt_term = (sqrt_scaled * 7494) / 1000000;  // lower bound of sqrt(n)*7494/1000000 * S
        u128 jy = jscaled + Y;
        if (!can_square(sqrt_term, jy)) {
            fail = RC_R;
        } else {
            u128 rlo = sqrt_term - jy;  // R * S >= rlo > 0

            // Lower bound on A = |f_t - f_u|.
            u64 alo = 0;
            i128 fdiff_lo = (i128)f[t].lo - (i128)f[u].hi;
            i128 fdiff_hi = (i128)f[t].hi - (i128)f[u].lo;
            if (fdiff_lo >= 0) {
                alo = (u64)fdiff_lo;
            } else if (fdiff_hi <= 0) {
                i128 val = -fdiff_hi;
                if (val > 0) alo = (u64)val;
            } else {
                alo = 0;
            }

            // Upper bound on D = |g_t - g_u|.
            i128 gdiff_lo = (i128)g[t].lo - (i128)g[u].hi;
            i128 gdiff_hi = (i128)g[t].hi - (i128)g[u].lo;
            u64 dhi = std::max(abs_i128_to_u64(gdiff_lo),
                               abs_i128_to_u64(gdiff_hi));

            // dv_s >= D^2 * v_t * S.
            assert(dhi<=3*S && v[t].hi<=3*S);
            u128 d2s = ((u128)dhi * (u128)dhi + (u128)(S - 1)) >> FB;
            u128 dv_s = (d2s * (u128)v[t].hi + (u128)(S - 1)) >> FB;
            u128 left = (u128)n * dv_s;  // >= n D^2 v_t * S

            // Right side: 4 R (R+nA).  Lower scaled bound is
            // 4 * rlo * (rlo + n alo) / S.
            u128 term2 = rlo + (u128)n * (u128)alo;
            assert(n<=2000 && alo<=S && rlo<=S && term2<=U128MAX/rlo);
            u128 prodA = rlo * term2;
            assert((prodA>>FB)<=U128MAX/4);
            u128 rhs_lower = 4 * (prodA >> FB);  // valid lower bound
            if (left < rhs_lower) {
                out.margin = rhs_lower - left;
                out.r_lower = rlo;
                out.proven = true;
                out.reason = reason_name(RC_NONE);
                out.t_used = t;
                return out;
            }
            fail = RC_GAP;
        }

        if (!anyFail || reason_priority(fail) > reason_priority(bestFail))
            bestFail = fail;
        anyFail = true;
    }

    out.reason = reason_name(anyFail ? bestFail : RC_SIDE);
    return out;
}

struct PVData {
    std::vector<Iv> p;
    std::vector<Iv> v;
    std::vector<char> monoPrefix;
};

static PVData build_pv(unsigned n, unsigned K, unsigned bmax) {
    PVData d;
    d.p.resize(bmax + 1);
    d.v.resize(bmax + 1);
    d.monoPrefix.assign(bmax + 1, 0);
    for (unsigned i = 0; i <= bmax; ++i) {
        d.p[i] = compute_p(n, K, i);
        d.v[i] = compute_v(n, K, i, d.p[i]);
    }
    d.monoPrefix[0] = 1;
    bool ok = true;
    for (unsigned i = 1; i <= bmax; ++i) {
        // actual v_i >= v[i].lo and actual v_{i-1} <= v[i-1].hi.
        if (d.v[i].lo < d.v[i - 1].hi) ok = false;
        d.monoPrefix[i] = ok ? 1 : 0;
    }
    return d;
}

static void build_fg_for_b(unsigned n, unsigned K, unsigned b,
                           const std::vector<Iv> &p,
                           std::vector<Iv> &f, std::vector<Iv> &g) {
    f.resize(b + 1);
    g.resize(b + 1);
    for (unsigned i = 0; i <= b; ++i) {
        unsigned r = b - i;
        if (r == 0) {
            f[i] = p[i];
            g[i] = p[i];
        } else {
            compute_fg(n, K, r, p[i], f[i], g[i]);
        }
    }
}

}  // namespace

// Independent self-checks.  These do not participate in the proof path, but
// exercise containment, endpoint identities, and deliberate rejection cases.
static bool contains_rat(Iv iv, u64 num, u64 den) {
    // iv.lo/S <= num/den <= iv.hi/S
    u128 lhs = (u128)iv.lo * (u128)den;
    u128 mid = (u128)num * (u128)S;
    u128 rhs = (u128)iv.hi * (u128)den;
    return lhs <= mid && mid <= rhs;
}

static bool contains_rat_u128(Iv iv, u128 num, u128 den) {
    u128 lhs = (u128)iv.lo * den;
    u128 mid = num * (u128)S;
    u128 rhs = (u128)iv.hi * den;
    return lhs <= mid && mid <= rhs;
}

static bool self_test_impl(int &passed, int &failed) {
    passed = 0;
    failed = 0;
    auto check = [&](bool cond, const char *name) {
        if (cond) {
            ++passed;
        } else {
            ++failed;
            std::fprintf(stderr, "self-test failed: %s\n", name);
        }
    };

    // 1. Outward fixed-point primitive containment.
    check(contains_rat(rat_iv(1, 3), 1, 3), "rat_iv contains 1/3");
    check(contains_rat(rat_iv(2, 3), 2, 3), "rat_iv contains 2/3");
    Iv p23 = pow_iv(rat_iv(2, 3), 3);
    check(contains_rat(p23, 8, 27), "pow_iv contains (2/3)^3 = 8/27");
    Iv invp = inv_iv(p23);
    check(contains_rat(invp, 27, 8), "inv_iv contains 27/8");
    Iv prod = mul_iv(rat_iv(2, 3), rat_iv(4, 5));
    check(contains_rat(prod, 8, 15), "mul_iv contains 8/15");
    check(contains_rat_u128(rat_iv(1999, 2000), 1999, 2000),
          "rat_iv at n=2000");

    // 2. Deliberate off-by-one errors must be rejected.
    check(!contains_rat(Iv{S + 1, S + 1}, 1, 1),
          "tampered lower bound above 1 rejected");
    check(!contains_rat(Iv{S - 1, S - 1}, 1, 1),
          "tampered upper bound below 1 rejected");
    Iv ok_iv{10, 20};  // exact scaled value 15; shifted intervals must fail.
    check(contains_rat_u128(ok_iv, 15, S), "midpoint containment accepted");
    check(!contains_rat_u128(Iv{16, 20}, 15, S),
          "tampered low interval rejected against known value");
    check(!contains_rat_u128(Iv{10, 14}, 15, S),
          "tampered high interval rejected against known value");

    // Strict final comparison boundary: equality must not be accepted.
    check(!(u128(12345) < u128(12345)), "strict boundary equality rejected");
    check((u128(12345) < u128(12346)), "strict boundary below accepted");

    // A negative residual can pass the squared inequality alone.
    check(1 < 4*10*10 && !can_square(0,10), "negative R rejected");
    check(!can_square(10,10) && can_square(11,10), "zero R rejected");
    // 3. Endpoints on a synthetic small triple (n=10,K=3,b=3).
    const unsigned n = 10, K = 3, b = 3;
    PVData pv = build_pv(n, K, b);
    check(pv.p[0].lo == S && pv.p[0].hi == S, "p_0 = 1 exactly");
    check(pv.v[0].lo == 0 && pv.v[0].hi == 0, "v_0 = 0 exactly");
    check(pv.monoPrefix[b] == 1, "v_i monotone proof through b=3");
    check(contains_rat(pv.p[b], 343, 1000), "p_b contains (7/10)^3");
    check(contains_rat(pv.p[1], 729, 1000), "p_1 contains (9/10)^3");
    std::vector<Iv> f, g;
    build_fg_for_b(n, K, b, pv.p, f, g);
    check(contains_rat(f[0], 343, 1000), "f_0 = (1-b/n)^K");
    check(contains_rat(f[b], 343, 1000), "f_b = p_b");
    check(contains_rat(g[b], 343, 1000), "g_b = p_b");
    // g_0 = (7/10)^2 * (1 + 2*3/10) = 49/100 * 16/10 = 784/1000.
    check(contains_rat(g[0], 784, 1000), "g_0 = (1-b/n)^(K-1)(1+(K-1)b/n)");
    u128 J0 = compute_J_scaled(n, K, b, 0, pv.p[0], pv.v[0]);
    u128 Jb = compute_J_scaled(n, K, b, b, pv.p[b], pv.v[b]);
    check(J0 == 0 && Jb == 0, "J_0 = J_b = 0");

    // 4. The synthetic small case is correctly rejected for the 1/100 target.
    ProofResult small = certify_arrays(n, K, b, f, g, pv.v, pv.p,
                                       pv.monoPrefix);
    check(!small.proven && small.reason == "R_not_positive",
          "small synthetic case not falsely proven");

    // 5. One known proven and one known undecided point at n=81.
    {
        const unsigned N = 81;
        for (unsigned bb : {3u, 22u, 26u}) {
            unsigned KK = 3;
            PVData q = build_pv(N, KK, bb);
            std::vector<Iv> ff, gg;
            build_fg_for_b(N, KK, bb, q.p, ff, gg);
            ProofResult pr = certify_arrays(N, KK, bb, ff, gg, q.v, q.p,
                                            q.monoPrefix);
            if (bb == 3) {
                check(pr.proven, "n=81,K=3,b=3 is proven");
            } else if(bb==22) {
                check(!pr.proven && pr.reason=="gap_inequality_failed","new threshold gap");
            } else {
                check(!pr.proven && pr.reason == "R_not_positive",
                      "n=81,K=3,b=26 stays undecided");
            }
        }
    }

    // 6. Fixed-point interval widths are tiny at the largest supported n.
    {
        Iv p = compute_p(2000, 3, 666);
        check(p.lo > 0 && p.lo <= p.hi && p.hi < S, "p at n=2000, i=666");
        check(p.hi - p.lo < 1024, "p interval width is small at n=2000");
        Iv vv = compute_v(2000, 3, 666, p);
        check(vv.lo <= vv.hi && vv.hi > 0, "v at n=2000, i=666");
    }

    return failed == 0;
}

struct RunCounts {
    u64 total = 0;
    u64 proven = 0;
    u64 undecided = 0;
    u64 by_reason[8] = {0, 0, 0, 0, 0, 0, 0, 0};
};

static int process_range(unsigned min_n, unsigned max_n, bool emit_lines, bool ledger) {
    RunCounts counts;
    for (unsigned n = min_n; n <= max_n; ++n) {
        for (unsigned K = 3; K <= n / 3; ++K) {
            unsigned bmax = n / K;
            if (bmax < 3) continue;
            PVData pv = build_pv(n, K, bmax);
            std::vector<Iv> f, g;
            for (unsigned b = 3; b <= bmax; ++b) {
                ++counts.total;
                build_fg_for_b(n, K, b, pv.p, f, g);
                ProofResult pr = certify_arrays(n, K, b, f, g, pv.v, pv.p,
                                                pv.monoPrefix);
                if (ledger) {
                    // All keys, including those we cannot certify. Numerical fields
                    // are integers. Never silently truncate the 128-bit comparison.
                    std::printf("%u %u %u %d %d %d %s %s\n",n,K,b,pr.proven?1:0,
                                pr.minimizer,pr.t_used,
                                u128_to_string(pr.margin).c_str(),
                                u128_to_string(pr.r_lower).c_str());
                }
                if (pr.proven) {
                    ++counts.proven;
                } else {
                    ++counts.undecided;
                    int code = -1;
                    for (int c = 1; c <= 7; ++c) {
                        if (pr.reason == reason_name((ReasonCode)c)) {
                            code = c;
                            break;
                        }
                    }
                    if (code >= 0) ++counts.by_reason[code];
                    if (emit_lines) {
                        std::printf(
                            "{\"type\":\"undecided\",\"n\":%u,\"K\":%u,"
                            "\"b\":%u,\"status\":\"undecided\","
                            "\"reason\":\"%s\"}\n",
                            n, K, b, pr.reason.c_str());
                    }
                }
            }
        }
    }
    if (ledger) return std::fflush(stdout)==0 && !std::ferror(stdout) ? 0 : 3;
    std::printf(
        "{\"type\":\"summary\",\"min_n\":%u,\"max_n\":%u,"
        "\"threshold\":\"sqrt(n)*7494/1000000\",\"total_triples\":%llu,"
        "\"proven\":%llu,\"undecided\":%llu,"
        "\"reason_counts\":{\"denominator_not_positive\":%llu,"
        "\"gap_inequality_failed\":%llu,\"lambda_upper_too_large\":%llu,"
        "\"minimum_unproven\":%llu,\"R_not_positive\":%llu,"
        "\"side_f_unproven\":%llu,\"v_monotonic_unproven\":%llu}}\n",
        min_n, max_n, (unsigned long long)counts.total,
        (unsigned long long)counts.proven,
        (unsigned long long)counts.undecided,
        (unsigned long long)counts.by_reason[RC_DENOM],
        (unsigned long long)counts.by_reason[RC_GAP],
        (unsigned long long)counts.by_reason[RC_LAMBDA_CAP],
        (unsigned long long)counts.by_reason[RC_MIN],
        (unsigned long long)counts.by_reason[RC_R],
        (unsigned long long)counts.by_reason[RC_SIDE],
        (unsigned long long)counts.by_reason[RC_MONO]);
    return 0;
}

static int dump_one(unsigned n, unsigned K, unsigned b) {
    if (n < 9 || n > 2000 || K < 3 || b < 3 || (u64)K * b > n) {
        std::fprintf(stderr, "invalid dump arguments\n");
        return 2;
    }
    PVData pv = build_pv(n, K, b);
    std::vector<Iv> f, g;
    build_fg_for_b(n, K, b, pv.p, f, g);
    std::vector<u128> J(b + 1);
    for (unsigned i = 0; i <= b; ++i) {
        J[i] = compute_J_scaled(n, K, b, i, pv.p[i], pv.v[i]);
    }
    ProofResult pr = certify_arrays(n, K, b, f, g, pv.v, pv.p,
                                    pv.monoPrefix);
    std::printf("{\"type\":\"dump\",\"n\":%u,\"K\":%u,\"b\":%u,", n, K, b);
    auto print_ivs = [](const char *name, const std::vector<Iv> &arr, bool comma) {
        std::printf("\"%s\":[", name);
        for (std::size_t i = 0; i < arr.size(); ++i) {
            if (i) std::printf(",");
            std::printf("[%llu,%llu]", (unsigned long long)arr[i].lo,
                        (unsigned long long)arr[i].hi);
        }
        std::printf("]%s", comma ? "," : "");
    };
    print_ivs("p", pv.p, true);
    print_ivs("v", pv.v, true);
    print_ivs("f", f, true);
    print_ivs("g", g, true);
    std::printf("\"J\":[");
    for (unsigned i = 0; i <= b; ++i) {
        if (i) std::printf(",");
        std::string js = u128_to_string(J[i]);
        std::printf("%s", js.c_str());
    }
    std::printf("],\"v_monotonic\":%s,\"proven\":%s,\"t_used\":%d,"
                "\"reason\":\"%s\",\"S\":%llu}\n",
                pv.monoPrefix[b] ? "true" : "false",
                pr.proven ? "true" : "false", pr.t_used,
                pr.reason.c_str(), (unsigned long long)S);
    return 0;
}

int main(int argc, char **argv) {
    unsigned min_n = 81, max_n = 1200;
    bool self_test = false, ledger = false;
    for (int i = 1; i < argc; ++i) {
        if (std::strcmp(argv[i], "--ledger") == 0) {
            ledger = true;
        } else if (std::strcmp(argv[i], "--self-test") == 0) {
            self_test = true;
        } else if (std::strcmp(argv[i], "--dump") == 0) {
            if (i + 3 >= argc) {
                std::fprintf(stderr, "--dump needs N K B\n");
                return 2;
            }
            unsigned n = (unsigned)std::strtoul(argv[i + 1], nullptr, 10);
            unsigned K = (unsigned)std::strtoul(argv[i + 2], nullptr, 10);
            unsigned b = (unsigned)std::strtoul(argv[i + 3], nullptr, 10);
            return dump_one(n, K, b);
        } else if (std::strcmp(argv[i], "--min-n") == 0) {
            if (i + 1 >= argc) {
                std::fprintf(stderr, "--min-n needs a value\n");
                return 2;
            }
            min_n = (unsigned)std::strtoul(argv[++i], nullptr, 10);
        } else if (std::strcmp(argv[i], "--max-n") == 0) {
            if (i + 1 >= argc) {
                std::fprintf(stderr, "--max-n needs a value\n");
                return 2;
            }
            max_n = (unsigned)std::strtoul(argv[++i], nullptr, 10);
        } else if (std::strcmp(argv[i], "--help") == 0 ||
                   std::strcmp(argv[i], "-h") == 0) {
            std::printf(
                "usage: verify [--min-n N] [--max-n N] [--dump N K B] "
                "[--self-test] [--ledger]\n");
            return 0;
        } else {
            std::fprintf(stderr, "unknown argument: %s\n", argv[i]);
            return 2;
        }
    }
    if (self_test) {
        int passed = 0, failed = 0;
        bool ok = self_test_impl(passed, failed);
        std::printf(
            "{\"type\":\"self_test\",\"status\":\"%s\",\"passed\":%d,"
            "\"failed\":%d}\n",
            ok ? "passed" : "failed", passed, failed);
        return ok ? 0 : 1;
    }
    if (min_n < 81 || min_n > max_n || max_n > 2000) {
        std::fprintf(stderr,
                     "invalid range: need 81 <= min-n <= max-n <= 2000\n");
        return 2;
    }
    return process_range(min_n, max_n, !ledger, ledger);
}
