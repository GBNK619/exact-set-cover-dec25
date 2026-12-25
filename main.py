"""Exact minimum set cover for a batch of instances.

Reads the single input file from MAKEFUN_INPUT_DIR (fallback /input) and
writes answers to the matching file in MAKEFUN_OUTPUT_DIR (fallback
/output), one answer per line: the fewest subsets covering the universe,
or -1 when some element is in no subset.

Method (v2): subsets as bitmask ints; duplicates and dominated subsets
removed.  An upper bound comes from greedy covers with every subset
forced first in turn.  Branch and bound then branches on the uncovered
element with the fewest still-available covering subsets, partitioning
the candidates (branch i takes candidate i and excludes the earlier
ones, so sibling subtrees never repeat a cover), drops candidates whose
new coverage is contained in another candidate's, and prunes with a
largest-subsets lower bound, a dynamic packing lower bound (uncovered
elements pairwise sharing no available subset each need their own
subset) and memoisation on (uncovered, excluded) states.
"""

import os

bc = int.bit_count


def solve_instance(universe_size, masks):
    full = (1 << universe_size) - 1
    covered_by_any = 0
    for mask in masks:
        covered_by_any |= mask
    if covered_by_any != full:
        return -1

    # Drop empty subsets and duplicates, then dominated subsets: a subset
    # contained in another is never needed in a minimum cover.
    unique = sorted({m for m in masks if m}, key=lambda m: -bc(m))
    sets = []
    for mask in unique:
        for kept in sets:
            if mask | kept == kept:
                break
        else:
            sets.append(mask)
    if sets[0] == full:
        return 1

    # Element -> indices of subsets covering it (list and bitmask forms).
    elem_sets = [[] for _ in range(universe_size)]
    elem_fam = [0] * universe_size
    for i, s in enumerate(sets):
        m = s
        while m:
            bit = m & -m
            e = bit.bit_length() - 1
            elem_sets[e].append(i)
            elem_fam[e] |= 1 << i
            m ^= bit

    # Conflict mask per element: elements sharing a subset with it; the
    # packing order tries elements with the smallest conflicts first.
    conflict = [0] * universe_size
    for e in range(universe_size):
        c = 0
        for i in elem_sets[e]:
            c |= sets[i]
        conflict[e] = c
    pack_order = sorted(range(universe_size), key=lambda e: bc(conflict[e]))

    # lb_by_count[r]: fewest subsets whose sizes can add up to r, from the
    # largest subset sizes.  A valid lower bound for r uncovered elements.
    prefix = [0]
    for s in sets:  # sets are sorted by decreasing size already
        prefix.append(prefix[-1] + bc(s))
    lb_by_count = [0] * (universe_size + 1)
    t = 0
    for r in range(1, universe_size + 1):
        while prefix[t] < r:
            t += 1
        lb_by_count[r] = t

    # Upper bound: greedy cover, then greedy with each subset forced
    # first.  Forcing a first subset often closes the greedy gap, and a
    # tight upper bound prunes the search far more than it costs.
    def greedy_from(uncovered, count, limit):
        while uncovered:
            gain = max(sets, key=lambda m: bc(m & uncovered))
            uncovered &= ~gain
            count += 1
            if count >= limit:
                break
        return count

    best = greedy_from(full, 0, universe_size + 1)
    for s0 in sets:
        if 1 + lb_by_count[universe_size - bc(s0)] >= best:
            continue
        cand = greedy_from(full & ~s0, 1, best)
        if cand < best:
            best = cand

    # Root lower bound: packing of pairwise-conflict-free elements.
    rest = full
    root_lb = 0
    for e in pack_order:
        if rest >> e & 1:
            root_lb += 1
            rest &= ~conflict[e]
            if not rest:
                break
    if max(root_lb, lb_by_count[universe_size]) >= best:
        return best

    seen = {}  # (uncovered, excluded) -> shallowest depth reached

    def search(uncovered, excluded, depth):
        nonlocal best
        if not uncovered:
            if depth < best:
                best = depth
            return
        remaining = bc(uncovered)
        bound = lb_by_count[remaining]
        if depth + bound >= best:
            return
        if depth + bound >= best - 3:
            # Dynamic packing bound: greedily pick uncovered elements no
            # two of which share an available subset; each needs a
            # distinct subset.  Stop as soon as it prunes.
            count = 0
            rest = uncovered
            available = ~excluded
            for e in pack_order:
                if rest >> e & 1:
                    count += 1
                    if depth + count >= best:
                        return
                    union = 0
                    for i in elem_sets[e]:
                        if available >> i & 1:
                            union |= sets[i]
                    rest &= ~union
                    if not rest:
                        break
        key = (uncovered, excluded)
        prev = seen.get(key)
        if prev is not None and prev <= depth:
            return
        seen[key] = depth

        # Branch on the uncovered element with the fewest available
        # covering subsets; none available means this branch is dead.
        available = ~excluded
        branch_fam = 0
        branch_degree = 999
        m = uncovered
        while m:
            bit = m & -m
            fam = elem_fam[bit.bit_length() - 1] & available
            d = bc(fam)
            if d < branch_degree:
                branch_degree = d
                branch_fam = fam
                if d <= 1:
                    break
            m ^= bit
        if branch_degree == 0:
            return

        candidates = []
        fam = branch_fam
        while fam:
            bit = fam & -fam
            i = bit.bit_length() - 1
            s = sets[i]
            gain = s & uncovered
            candidates.append((-bc(gain), i, s, gain))
            fam ^= bit
        candidates.sort()

        # Drop candidates whose new coverage another candidate contains;
        # swapping in the larger one never hurts a cover.
        kept = []
        for neg_gain, i, s, gain in candidates:
            for _, _, _, kept_gain in kept:
                if gain | kept_gain == kept_gain:
                    break
            else:
                kept.append((neg_gain, i, s, gain))

        # Partition branching: branch i takes kept[i] and excludes the
        # candidates before it, so covers are never repeated across
        # sibling subtrees.
        excluded_so_far = excluded
        for neg_gain, i, s, gain in kept:
            gain_count = -neg_gain
            if gain_count == remaining:
                if depth + 1 < best:
                    best = depth + 1
            elif depth + 1 + lb_by_count[remaining - gain_count] < best:
                search(uncovered & ~s, excluded_so_far, depth + 1)
            excluded_so_far |= 1 << i

    search(full, 0, 0)
    return best


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = next(n for n in os.listdir(in_dir) if n.endswith(".in"))
    with open(os.path.join(in_dir, name), "rb") as f:
        data = f.read()
    numbers = list(map(int, data.split()))
    pos = 1
    answers = []
    for _ in range(numbers[0]):
        universe_size = numbers[pos]
        subset_count = numbers[pos + 1]
        pos += 2
        masks = []
        for _ in range(subset_count):
            k = numbers[pos]
            pos += 1
            mask = 0
            for _ in range(k):
                mask |= 1 << numbers[pos]
                pos += 1
            masks.append(mask)
        answers.append(str(solve_instance(universe_size, masks)))
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as f:
        f.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()
