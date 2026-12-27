"""Exact minimum set cover, tuned for speed.

Reads one batch from /input/<id>.in and writes one answer per line to
/output/<id>.out (the make.fun grader layout).  If there is no such
input file, falls back to standard input / standard output so the
brief's sample can be run locally.

Method, per instance (universe U <= 40, subsets M <= 64, both held as
Python-int bit masks):

* drop empty / duplicate / dominated subsets (a subset of another
  subset can never help); answer -1 if some element is in no subset;
* renumber elements by increasing degree, so the lowest set bit of an
  uncovered mask is a least-covered uncovered element -- branching on
  it gives the smallest branching factor for free;
* upper bound from the greedy cover;
* lower bounds from the largest subset sizes, from a packing of
  pairwise incompatible elements (no two share a subset, so each
  needs its own subset), and from fractional-packing dual weights:
  element weights w_e >= 0 with sum_{e in S} w_e <= 1 for every
  subset S, built by "water-filling" (raise all still-active weights
  at rate 1/degree until some subset is tight, freeze its elements,
  repeat).  Any cover needs at least ceil(sum w_e) subsets.  This
  bound is usually the optimum or one below it, so few values of k
  need searching;
* iterative deepening between the bounds: a depth-first decision
  search "can the uncovered elements be covered by r more subsets?",
  branching over the subsets containing that least-covered element
  (ordered by dual weight), pruned by the size bound, the packing
  bound, and a memo of uncovered masks already shown uncoverable
  with r subsets.
"""

import math
import os
import sys


def solve_instance(u, masks):
    full = (1 << u) - 1
    union = 0
    for m in masks:
        union |= m
    if union != full:
        return -1
    if full in masks:
        return 1

    # Unique non-empty subsets, largest first; keep only maximal ones.
    masks = sorted(set(masks) - {0}, key=int.bit_count, reverse=True)
    kept = []
    for m in masks:
        for k in kept:
            if m | k == k:  # m is a subset of an already kept subset
                break
        else:
            kept.append(m)
    masks = kept

    # Element degrees, then renumber elements by increasing degree.
    degree = [0] * u
    for m in masks:
        while m:
            b = m & -m
            degree[b.bit_length() - 1] += 1
            m ^= b
    rank = [0] * u
    for new, old in enumerate(sorted(range(u), key=degree.__getitem__)):
        rank[old] = new
    remapped = []
    for m in masks:
        nm = 0
        while m:
            b = m & -m
            nm |= 1 << rank[b.bit_length() - 1]
            m ^= b
        remapped.append(nm)
    masks = remapped  # still largest first (sizes unchanged)

    # Subsets containing each element, the union of those subsets
    # (elements outside it share no subset with the element), the
    # element list of each subset, and each element's degree.
    containing = [[] for _ in range(u)]
    compat = [0] * u
    set_elems = []
    cont_idx = [[] for _ in range(u)]
    degree = [0] * u
    for idx, m in enumerate(masks):
        elems = []
        mm = m
        while mm:
            b = mm & -mm
            e = b.bit_length() - 1
            elems.append(e)
            containing[e].append(m)
            compat[e] |= m
            cont_idx[e].append(idx)
            degree[e] += 1
            mm ^= b
        set_elems.append(elems)

    # pref[r] = total size of the r largest subsets: r subsets can
    # cover at most pref[r] new elements.
    pref = [0]
    for m in masks:
        pref.append(pref[-1] + m.bit_count())

    # Greedy upper bound.
    uncovered = full
    upper = 0
    while uncovered:
        best_gain = 0
        best = 0
        for m in masks:
            gain = (m & uncovered).bit_count()
            if gain > best_gain:
                best_gain = gain
                best = m
        uncovered &= ~best
        upper += 1

    # Lower bound: fewest of the largest subsets whose sizes reach u,
    # and a packing of pairwise incompatible elements.
    total = 0
    lower = 0
    for m in masks:
        total += m.bit_count()
        lower += 1
        if total >= u:
            break
    cand = full
    packing = 0
    while cand:
        packing += 1
        cand &= ~compat[(cand & -cand).bit_length() - 1]
    if packing > lower:
        lower = packing
    if lower >= upper:
        return upper

    # Fractional-packing dual weights by water-filling (skipped for
    # small universes, where the search below is already trivial).
    if u >= 20:
        rate = [1.0 / d for d in degree]
        weight = [0.0] * u
        active = [True] * u
        n_active = u
        set_sum = [0.0] * len(masks)  # sum of weights in each subset
        set_rate = [sum(rate[e] for e in elems) for elems in set_elems]
        rng_m = range(len(masks))
        rng_u = range(u)
        while n_active:
            # Raise active weights until the next subset becomes tight.
            delta = 1e100
            for i in rng_m:
                sr = set_rate[i]
                if sr > 1e-15:
                    d = (1.0 - set_sum[i]) / sr
                    if d < delta:
                        delta = d
            for e in rng_u:
                if active[e]:
                    weight[e] += delta * rate[e]
            tight = []
            for i in rng_m:
                sr = set_rate[i]
                if sr > 1e-15:
                    s = set_sum[i] + delta * sr
                    set_sum[i] = s
                    if s >= 1.0 - 1e-12:
                        tight.append(i)
            # Freeze every element of a tight subset: raising it any
            # further would break that subset's weight budget.
            for i in tight:
                for e in set_elems[i]:
                    if active[e]:
                        active[e] = False
                        n_active -= 1
                        re = rate[e]
                        for j in cont_idx[e]:
                            set_rate[j] -= re
        dual_lower = math.ceil(sum(weight) - 1e-7)
        if dual_lower > lower:
            lower = dual_lower
            if lower >= upper:
                return upper
        # Branch first on subsets carrying the most dual weight:
        # rebuild the containing lists in that order (set_sum[i] is
        # exactly the total weight of subset i).
        containing = [[] for _ in range(u)]
        for i in sorted(rng_m, key=lambda i: -set_sum[i]):
            m = masks[i]
            for e in set_elems[i]:
                containing[e].append(m)

    failed = {}  # uncovered mask -> largest r shown not to cover it
    by_bit = {1 << e: tuple(containing[e]) for e in range(u)}
    compat_bit = {1 << e: compat[e] for e in range(u)}

    def can(uncovered, r, pop):
        if not uncovered:
            return True
        if r == 1:
            for m in by_bit[uncovered & -uncovered]:
                if m & uncovered == uncovered:
                    return True
            return False
        if pop > pref[r]:
            return False
        seen = failed.get(uncovered)
        if seen is not None and seen >= r:
            return False
        # Packing bound: pairwise incompatible uncovered elements
        # each need a distinct subset.
        cand = uncovered
        packing = 0
        while cand:
            packing += 1
            if packing > r:
                failed[uncovered] = r
                return False
            cand &= ~compat_bit[cand & -cand]
        limit = pref[r - 1]
        r -= 1
        for m in by_bit[uncovered & -uncovered]:
            child = uncovered & ~m
            child_pop = child.bit_count()
            if child_pop <= limit and can(child, r, child_pop):
                return True
        failed[uncovered] = r + 1
        return False

    for k in range(lower, upper):
        if can(full, k, u):
            return k
    return upper


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    t = nums[0]
    pos = 1
    out = []
    for _ in range(t):
        u = nums[pos]
        m = nums[pos + 1]
        pos += 2
        masks = []
        for _ in range(m):
            k = nums[pos]
            pos += 1
            mask = 0
            for _ in range(k):
                mask |= 1 << nums[pos]
                pos += 1
            masks.append(mask)
        out.append(str(solve_instance(u, masks)))
    return "\n".join(out) + "\n"


def main():
    try:
        names = [n for n in os.listdir("/input") if n.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = names[0]
        with open("/input/" + name, "rb") as f:
            data = f.read()
        answer = solve(data)
        try:
            out = open("/output/" + name[:-3] + ".out", "w")
        except OSError:
            os.makedirs("/output", exist_ok=True)
            out = open("/output/" + name[:-3] + ".out", "w")
        with out:
            out.write(answer)
    else:
        sys.stdout.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
