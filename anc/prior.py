"""Exact finite-horizon search examples using fully labelled sets.

The program enumerates labelled searcher states, actual candidate lists and
Cartesian products of draws.  All probabilities and prior masses are exact
Fractions.  It reads no files and writes no files.
"""

from fractions import Fraction
from itertools import combinations, product
from math import comb


INSTANCES = ((4, 2, 2), (6, 2, 3), (6, 3, 2), (8, 2, 4))


def make_priors(n):
    """Return point-mass, positive nonuniform, and uniform priors."""
    total = n * (n + 1) // 2
    return [
        ("point@1", tuple(Fraction(1 if i == 0 else 0) for i in range(n))),
        ("triangular", tuple(Fraction(n - i, total) for i in range(n))),
        ("uniform", tuple(Fraction(1, n) for i in range(n))),
    ]


def build_model(n, K, b):
    """Build every labelled state and actual next-state Cartesian products."""
    by_size = []
    for t in range(b + 1):
        masks = []
        for subset in combinations(range(n), t):
            mask = 0
            for label in subset:
                mask |= 1 << label
            masks.append(mask)
        by_size.append(masks)

    levels = [list(product(by_size[t], repeat=K)) for t in range(b + 1)]
    index = [{state: i for i, state in enumerate(level)} for level in levels]
    transitions = []
    for t in range(b):
        next_index = index[t + 1]
        row = []
        for state in levels[t]:
            candidates = []
            for k in range(K):
                candidates.append(
                    [1 << label for label in range(n)
                     if not (state[k] >> label) & 1]
                )
            next_ids = []
            for picks in product(*candidates):
                nxt = tuple(state[k] | picks[k] for k in range(K))
                next_ids.append(next_index[nxt])
            row.append(next_ids)
        transitions.append(row)
    return levels, transitions


def build_distribution(levels, transitions):
    """Propagate the labelled-state distribution before any broadcast."""
    dists = [[Fraction(1)]]
    for t, row in enumerate(transitions):
        nxt = [Fraction(0)] * len(levels[t + 1])
        for state_id, prob in enumerate(dists[t]):
            if not prob:
                continue
            next_ids = row[state_id]
            share = prob / len(next_ids)
            for next_id in next_ids:
                nxt[next_id] += share
        assert sum(nxt) == 1
        dists.append(nxt)
    return dists


def build_mask_mass(prior):
    """Mass of every subset of labels, indexed by its bit mask."""
    masses = [Fraction(0)] * (1 << len(prior))
    for mask in range(1, 1 << len(prior)):
        low = mask & -mask
        bit = low.bit_length() - 1
        masses[mask] = masses[mask ^ low] + prior[bit]
    return masses


def broadcast_miss(n, K, b, t, union, mask_mass):
    """Exact uncovered prior mass after broadcasting at time t.

    The candidate list is the labelled complement of the union.  Every
    searcher independently draws a uniform (b-t)-subset, and the Cartesian
    product of those actual subsets is enumerated.
    """
    full = (1 << n) - 1
    pool = [label for label in range(n) if not (union >> label) & 1]
    r = b - t
    assert 0 <= r <= len(pool)
    subsets = []
    for chosen in combinations(pool, r):
        mask = 0
        for label in chosen:
            mask |= 1 << label
        subsets.append(mask)
    total = Fraction(0)
    for draws in product(subsets, repeat=K):
        covered = union
        for mask in draws:
            covered |= mask
        total += mask_mass[full ^ covered]
    return total / (len(subsets) ** K)


def build_stops(n, K, b, levels, prior):
    """stop[t][state] for every labelled state at time t."""
    mask_mass = build_mask_mass(prior)
    stops = []
    for t in range(b + 1):
        cache = {}
        values = []
        for state in levels[t]:
            union = 0
            for seen in state:
                union |= seen
            if union not in cache:
                cache[union] = broadcast_miss(n, K, b, t, union, mask_mass)
            values.append(cache[union])
        stops.append(values)
    return stops


def backward_average(next_values, transitions_t):
    """Average next_values over the actual Cartesian product of next draws."""
    current = []
    for next_ids in transitions_t:
        total = Fraction(0)
        for next_id in next_ids:
            total += next_values[next_id]
        current.append(total / len(next_ids))
    return current


def labelled_regimes(stops, dists, transitions):
    """Values for (1) fixed date, (2) delayed commit, (3) causal stopping."""
    b = len(stops) - 1

    fixed = []
    for t in range(b + 1):
        total = Fraction(0)
        for state_id, prob in enumerate(dists[t]):
            total += prob * stops[t][state_id]
        fixed.append(total)

    best = [None] * (b + 1)
    for target in range(b + 1):
        arr = stops[target]
        best[target] = list(arr)
        for t in range(target - 1, -1, -1):
            arr = backward_average(arr, transitions[t])
            if best[t] is None:
                best[t] = list(arr)
            else:
                best[t] = [a if a < v else v for a, v in zip(best[t], arr)]

    delayed = []
    for t in range(b + 1):
        total = Fraction(0)
        for state_id, prob in enumerate(dists[t]):
            total += prob * best[t][state_id]
        delayed.append(total)

    value = list(stops[b])
    for t in range(b - 1, -1, -1):
        cont = backward_average(value, transitions[t])
        value = [s if s < c else c for s, c in zip(stops[t], cont)]
    causal = value[0]
    return fixed, delayed, causal


def count_transition(n, K, t, m):
    """Count-only transition for m team-unseen labels at time t."""
    old_choices = (n - m) - t
    assert old_choices >= 0
    denom = (n - t) ** K
    row = []
    for d in range(min(K, m) + 1):
        ways = 0
        for q in range(d + 1):
            term = comb(d, q) * (old_choices + d - q) ** K
            ways += -term if q & 1 else term
        if ways:
            assert ways > 0
            row.append((m - d, Fraction(comb(m, d) * ways, denom)))
    assert sum(prob for _, prob in row) == 1
    return row


def count_benchmark(n, K, b):
    """Count-only optimum for expected final number of unseen labels."""
    dists = [{n: Fraction(1)}]
    transitions = []
    for t in range(b):
        row = {}
        nxt = {}
        for m, prob in dists[t].items():
            choices = count_transition(n, K, t, m)
            row[m] = choices
            for m2, q in choices:
                nxt[m2] = nxt.get(m2, Fraction(0)) + prob * q
        assert sum(nxt.values()) == 1
        transitions.append(row)
        dists.append(nxt)

    stops = []
    for t in range(b + 1):
        row = {}
        r = b - t
        for m in dists[t]:
            if r == 0:
                value = Fraction(m)
            elif m == 0:
                value = Fraction(0)
            else:
                assert m >= r
                value = Fraction(m) * Fraction(m - r, m) ** K
            row[m] = value
        stops.append(row)

    fixed = []
    for t in range(b + 1):
        total = Fraction(0)
        for m, prob in dists[t].items():
            total += prob * stops[t][m]
        fixed.append(total)

    def back(values, row):
        out = {}
        for m, choices in row.items():
            total = Fraction(0)
            for m2, q in choices:
                total += q * values[m2]
            out[m] = total
        return out

    best = [None] * (b + 1)
    for target in range(b + 1):
        arr = dict(stops[target])
        best[target] = dict(arr)
        for t in range(target - 1, -1, -1):
            arr = back(arr, transitions[t])
            if best[t] is None:
                best[t] = dict(arr)
            else:
                best[t] = {
                    m: best[t][m] if best[t][m] < arr[m] else arr[m]
                    for m in arr
                }

    delayed = []
    for t in range(b + 1):
        total = Fraction(0)
        for m, prob in dists[t].items():
            total += prob * best[t][m]
        delayed.append(total)

    value = dict(stops[b])
    for t in range(b - 1, -1, -1):
        cont = back(value, transitions[t])
        value = {
            m: stops[t][m] if stops[t][m] < cont[m] else cont[m]
            for m in dists[t]
        }
    causal = value[n]
    return min(fixed), min(delayed), causal


def special_rule_4_2_2():
    """Direct enumeration of the identity-dependent broadcast rule."""
    n = 4
    miss = Fraction(0)
    unseen = Fraction(0)
    first_weight = Fraction(1, n * n)
    for first_a in range(n):
        for first_b in range(n):
            union = (1 << first_a) | (1 << first_b)
            if not union & 1:
                pool = [label for label in range(n)
                        if not (union >> label) & 1]
                branch_denom = len(pool) * len(pool)
                for second_a in pool:
                    for second_b in pool:
                        covered = union | (1 << second_a) | (1 << second_b)
                        weight = first_weight / branch_denom
                        if not covered & 1:
                            miss += weight
                        unseen += weight * (n - bin(covered).count("1"))
            else:
                cand_a = [label for label in range(n) if label != first_a]
                cand_b = [label for label in range(n) if label != first_b]
                branch_denom = len(cand_a) * len(cand_b)
                for second_a in cand_a:
                    for second_b in cand_b:
                        covered = union | (1 << second_a) | (1 << second_b)
                        weight = first_weight / branch_denom
                        if not covered & 1:
                            miss += weight
                        unseen += weight * (n - bin(covered).count("1"))
    return miss, unseen


def main():
    if not __debug__:
        raise RuntimeError("Assertions are required")
    special_miss, special_unseen = special_rule_4_2_2()
    assert special_miss == Fraction(17, 96)
    assert special_unseen == Fraction(41, 48)

    print("=== Identity-dependent rule at (4,2,2), point mass at label 1 ===")
    print("rule P(miss) =", special_miss, " rule E[unseen] =", special_unseen)

    all_results = {}
    for n, K, b in INSTANCES:
        assert K * b <= n
        levels, transitions = build_model(n, K, b)
        dists = build_distribution(levels, transitions)
        count_fixed, count_delayed, count_causal = count_benchmark(n, K, b)
        count_baselines = tuple(x / n for x in
                                (count_fixed, count_delayed, count_causal))

        results = {}
        for name, prior in make_priors(n):
            assert len(prior) == n and sum(prior) == 1
            assert all(p >= 0 for p in prior)
            stops = build_stops(n, K, b, levels, prior)
            fixed, delayed, causal = labelled_regimes(
                stops, dists, transitions
            )
            best_fixed = min(fixed)
            best_delayed = min(delayed)
            assert causal <= best_delayed <= best_fixed
            results[name] = (fixed, delayed, causal)
            assert (best_fixed, best_delayed, causal) == count_baselines
            if name != "point@1":
                assert (fixed, delayed, causal) == results["point@1"]
        if (n, K, b) == (8, 2, 4):
            assert count_baselines == (Fraction(589, 3360), Fraction(13901, 80640),
                                       Fraction(13901, 80640))
        all_results[(n, K, b)] = (results, count_baselines,
                                  (count_fixed, count_delayed, count_causal))

        print()
        print(f"=== (n, K, b) = ({n}, {K}, {b}) ===")
        print("prior        fixed-date P(miss) [best i]   "
              "delayed-commit P(miss) [best j]   causal-stop P(miss)")
        for name in ("point@1", "triangular", "uniform"):
            fixed, delayed, causal = results[name]
            best_fixed = min(fixed)
            best_delayed = min(delayed)
            best_i = [i for i, v in enumerate(fixed) if v == best_fixed]
            best_j = [j for j, v in enumerate(delayed) if v == best_delayed]
            print(f"{name:12s} {str(best_fixed):>8s} {str(best_i):>9s}   "
                  f"{str(best_delayed):>8s} {str(best_j):>9s}   "
                  f"{str(causal):>8s}")
        print("count-only E[unseen] optimum: fixed=",
              count_fixed, "delayed=", count_delayed, "causal=", count_causal)
        print("count-only optimum divided by n:",
              count_baselines[0], count_baselines[1], count_baselines[2])

    (results_422, count_base_422, count_vals_422) = all_results[(4, 2, 2)]
    point_fixed, _, point_causal = results_422["point@1"]
    assert point_fixed[1] == special_miss
    assert point_causal == special_miss
    assert count_vals_422 == (Fraction(17, 24), Fraction(17, 24),
                              Fraction(17, 24))
    assert special_unseen > count_vals_422[2]
    print()
    print("=== Exact comparison at (4,2,2), point mass at label 1 ===")
    print("rule P(miss) =", special_miss, "; causal optimum P(miss) =",
          point_causal)
    print("rule E[unseen] =", special_unseen,
          "; optimum count-only E[unseen] =", count_vals_422[2],
          "; divided by n =", count_base_422[2])
    print("All assertions passed.")


if __name__ == "__main__":
    main()
