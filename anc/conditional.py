"""Absolute costs by conditional expectation with directed rounding.

At a fixed observation date minimize over conditional costs before
averaging. This operation is different from backward optional stopping.
"""

B = 8

def ratio_interval(num, den, scale):
    """Outward integer interval for num/den multiplied by scale; den > 0."""
    x = num * scale
    if x >= 0:
        return x // den, (x + den - 1) // den
    a = -x
    return -((a + den - 1) // den), -(a // den)


def day_decision(intervals):
    """Return (unique_certified_day_or_None, possible_minimizer_candidates)."""
    m = len(intervals)
    min_hi = min(hi for _, hi in intervals)
    candidates = [j for j, (lo, _) in enumerate(intervals) if lo <= min_hi]
    strict = []
    for j, (_, hi) in enumerate(intervals):
        if all(hi < intervals[k][0] for k in range(m) if k != j):
            strict.append(j)
    if len(strict) == 1:
        return strict[0], candidates
    return None, candidates


def solve_case(n, K, precision):
    """Compute all requested intervals at precision decimal fixed-point digits."""
    scale = 10 ** precision
    lo_sup = [n - K * i for i in range(B + 1)]
    hi_sup = [n - i for i in range(B + 1)]

    # Terminal exact rational values F_i(m), outward rounded to the fixed grid.
    terms = []
    for i in range(B + 1):
        r = B - i
        lo = []
        hi = []
        for m in range(lo_sup[i], hi_sup[i] + 1):
            if r == 0:
                v = m * scale
                lo.append(v)
                hi.append(v)
            elif m <= 0:
                lo.append(0)
                hi.append(0)
            else:
                num = pow(m - r, K) * m
                den = pow(m, K)
                a, b = ratio_interval(num, den, scale)
                lo.append(a)
                hi.append(b)
        terms.append((lo, hi))

    def back_round(t, g_lo, g_hi):
        """T_t applied to g, evaluated on the support of M_t."""
        S = n - t
        base = lo_sup[t + 1]
        old_lo = g_lo + [0]
        old_hi = g_hi + [0]
        length = len(old_lo)
        for _ in range(K):
            new_len = length - 1
            new_base = base + 1
            nl = [0] * new_len
            nh = [0] * new_len
            for j in range(new_len):
                m = new_base + j
                # old index j is m-1; old index j+1 is m.
                lo_num = m * old_lo[j] + (S - m) * old_lo[j + 1]
                hi_num = m * old_hi[j] + (S - m) * old_hi[j + 1]
                nl[j] = lo_num // S
                nh[j] = (hi_num + S - 1) // S
            old_lo = nl
            old_hi = nh
            base = new_base
            length = new_len
        return old_lo, old_hi

    def forward_round(t, p_lo, p_hi):
        """Adjoint transition: distribution on support M_t to support M_{t+1}."""
        S = n - t
        cur_base = lo_sup[t]
        cur_len = len(p_lo)
        cur_lo = p_lo
        cur_hi = p_hi
        for _ in range(K):
            new_base = cur_base - 1
            new_len = cur_len + 1
            nl = [0] * new_len
            nh = [0] * new_len
            for j in range(new_len):
                m = new_base + j
                lo_num = 0
                hi_num = 0
                stay_idx = j - 1
                if stay_idx >= 0:
                    w = S - m
                    lo_num += cur_lo[stay_idx] * w
                    hi_num += cur_hi[stay_idx] * w
                if j < cur_len:
                    w = m + 1
                    lo_num += cur_lo[j] * w
                    hi_num += cur_hi[j] * w
                nl[j] = lo_num // S
                nh[j] = (hi_num + S - 1) // S
            cur_lo = nl
            cur_hi = nh
            cur_base = new_base
            cur_len = new_len
        # The highest state S has zero mass and is not in support M_{t+1}.
        return cur_lo[:-1], cur_hi[:-1]

    # Forward state distributions p_0, ..., p_8.
    distributions = [([scale], [scale])]
    for t in range(B):
        pl, ph = forward_round(t, distributions[-1][0], distributions[-1][1])
        distributions.append((pl, ph))

    # All conditional expectations G[j][i](m), i >= j, are fully built first.
    G = [[None] * (B + 1) for _ in range(B + 1)]
    for i in range(B + 1):
        gl, gh = terms[i]
        G[i][i] = (gl, gh)
        for t in range(i - 1, -1, -1):
            gl, gh = back_round(t, gl, gh)
            G[t][i] = (gl, gh)

    # Fixed-day values V0_i = G[0][i](n), and V0 = min_i V0_i.
    fixed_intervals = [
        (G[0][i][0][0], G[0][i][1][0]) for i in range(B + 1)
    ]
    V0 = (
        min(x[0] for x in fixed_intervals),
        min(x[1] for x in fixed_intervals),
    )

    # V1: for each j take pointwise min over all precomputed G[j][i].
    obs_intervals = []
    for j in range(B + 1):
        h_lo = None
        h_hi = None
        for i in range(j, B + 1):
            gl, gh = G[j][i]
            if h_lo is None:
                h_lo = list(gl)
                h_hi = list(gh)
            else:
                for k in range(len(h_lo)):
                    if gl[k] < h_lo[k]:
                        h_lo[k] = gl[k]
                    if gh[k] < h_hi[k]:
                        h_hi[k] = gh[k]
        pl, ph = distributions[j]
        total_lo = 0
        total_hi = 0
        for k in range(len(pl)):
            total_lo += (pl[k] * h_lo[k]) // scale
            num = ph[k] * h_hi[k]
            total_hi += (num + scale - 1) // scale
        obs_intervals.append((total_lo, total_hi))
    V1 = (
        min(x[0] for x in obs_intervals),
        min(x[1] for x in obs_intervals),
    )

    # V*: backward optimal-stopping dynamic program.
    w_lo, w_hi = terms[B]
    for t in range(B - 1, -1, -1):
        c_lo, c_hi = back_round(t, w_lo, w_hi)
        f_lo, f_hi = terms[t]
        nw_lo = [0] * len(f_lo)
        nw_hi = [0] * len(f_hi)
        for k in range(len(f_lo)):
            nw_lo[k] = f_lo[k] if f_lo[k] < c_lo[k] else c_lo[k]
            nw_hi[k] = f_hi[k] if f_hi[k] < c_hi[k] else c_hi[k]
        w_lo, w_hi = nw_lo, nw_hi
    Vstar = (w_lo[0], w_hi[0])

    difference = (V1[0] - Vstar[1], V1[1] - Vstar[0])
    return {
        "n": n,
        "K": K,
        "precision": precision,
        "V0": V0,
        "V1": V1,
        "Vstar": Vstar,
        "diff": difference,
        "fixed": fixed_intervals,
        "obs": obs_intervals,
    }
