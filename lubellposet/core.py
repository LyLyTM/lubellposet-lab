"""Exact lab for Lubell bounds and the poset Ramsey number of (A<B)||C.

Based only on the abstract of arXiv:2612.37543 (Yuan Si, submitted
22 Dec 2026).  The abstract defines: for n >= 4 a family F of subsets
of [n] is *legal* if the empty set and [n] are not in F and F contains
no three pairwise distinct sets A, B, C with A a proper subset of B
and C incomparable with both A and B.  The Lubell function is
lambda_n(F) = sum_{X in F} 1 / C(n, |X|), and the author proves
lambda_n(F) <= 1 + 1/(n+2) for legal F, with the k-colour induced
poset Ramsey number of the forbidden triple equal to k+2 for k >= 2.

This lab does not reproduce the proof.  It reconstructs everything
from the definitions with exact arithmetic (fractions.Fraction and
integer-scaled weights): brute-force census for n <= 4, a
branch-and-bound maximiser / exact counter of legal families for
n <= 6, an explicit extremal-style construction, Ramsey colourings,
maximal-chain interpretation of the Lubell function, and seeded
greedy / local search for larger n.  Standard library only.

Sets are represented as bit masks over range(n).
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations
from math import comb, factorial, lcm
import random
import sys

sys.setrecursionlimit(10000)


# ---------------------------------------------------------------- basics

def popcount(x):
    return bin(x).count("1")


def proper_sets(n):
    """All nonempty proper subsets of [n] as masks, ascending."""
    return list(range(1, (1 << n) - 1))


def incomparable(x, y):
    return not (x & y == x or x & y == y)


def is_forbidden_triple(a, b, c):
    """True iff distinct a, b, c can be labelled A proper-subset B, C||A, C||B."""
    if len({a, b, c}) < 3:
        return False
    for x, y, z in permutations((a, b, c)):
        if x & y == x and x != y and incomparable(x, z) and incomparable(y, z):
            return True
    return False


def forbidden_triples(n):
    """All unordered forbidden triples inside the proper nonempty sets."""
    sets = proper_sets(n)
    out = set()
    for a in sets:
        for b in sets:
            if a != b and a & b == a:
                for c in sets:
                    if c not in (a, b) and incomparable(a, c) and incomparable(b, c):
                        out.add(tuple(sorted((a, b, c))))
    return sorted(out)


def find_forbidden(n, family):
    """Oracle: return a forbidden triple inside family, or None.

    Independent of forbidden_triples(): checks ordered roles directly.
    Also rejects the empty set and [n] (returns them as a 1-tuple).
    """
    fam = list(dict.fromkeys(family))
    full = (1 << n) - 1
    for x in fam:
        if x == 0 or x == full:
            return (x,)
    for a in fam:
        for b in fam:
            if a != b and a & b == a:
                for c in fam:
                    if c not in (a, b) and incomparable(a, c) and incomparable(b, c):
                        return (a, b, c)
    return None


def is_legal(n, family):
    return find_forbidden(n, family) is None


def lubell(n, family):
    return sum(Fraction(1, comb(n, popcount(x))) for x in set(family))


def author_bound(n):
    return Fraction(n + 3, n + 2)  # 1 + 1/(n+2)


def construction(n, pair=(0, 1)):
    """F_P = {{x}, {y}, {x,y}} + {[n]\\{q} : q not in P}, P = {x, y}.

    Legal for n >= 4 (checked by oracle in tests/benchmarks);
    lambda = 1 + 2/(n(n-1)).
    """
    x, y = pair
    full = (1 << n) - 1
    fam = [1 << x, 1 << y, (1 << x) | (1 << y)]
    fam += [full ^ (1 << q) for q in range(n) if q not in pair]
    return fam


def construction_value(n):
    return 1 + Fraction(2, n * (n - 1))


def construction_t(n, subset):
    """Generalised F_T = singletons of T + {T} + {[n]\\{q} : q not in T}.

    For 2 <= |T| <= n-2 the members are distinct, the family is legal
    (oracle-checked in tests), and lambda = 1 + 1/C(n, |T|).  The
    pair construction above is |T| = 2; its complement is |T| = n-2.
    """
    full = (1 << n) - 1
    t_mask = sum(1 << e for e in subset)
    fam = [1 << e for e in subset] + [t_mask]
    fam += [full ^ (1 << q) for q in range(n) if q not in subset]
    return fam


def complement_family(n, family):
    full = (1 << n) - 1
    return [full ^ x for x in family]


def full_rank(n, k):
    return [x for x in proper_sets(n) if popcount(x) == k]


def profile(family):
    return tuple(sorted(popcount(x) for x in family))


# ------------------------------------------------- exact search machinery

_PARTNERS_CACHE = {}


def _partners(n):
    """partners[x][y] = set of z with {x, y, z} a forbidden triple (cached)."""
    if n not in _PARTNERS_CACHE:
        sets = proper_sets(n)
        partners = {x: {} for x in sets}
        for t in forbidden_triples(n):
            for x, y, z in permutations(t):
                partners[x].setdefault(y, set()).add(z)
        _PARTNERS_CACHE[n] = (sets, partners)
    return _PARTNERS_CACHE[n]


def _scaled_weights(n, sets):
    scale = 1
    for k in range(1, n):
        scale = lcm(scale, comb(n, k))
    return scale, {x: scale // comb(n, popcount(x)) for x in sets}


def count_legal(n):
    """Exact histogram of legal families by scaled Lubell value.

    DFS over the proper sets in ascending order; including x bans
    every z that would complete a forbidden triple with an already
    chosen y.  Returns (scale, Counter scaled_value -> count,
    Counter family_size -> count, nodes).
    """
    sets, partners = _partners(n)
    scale, w = _scaled_weights(n, sets)
    hist, sizes = Counter(), Counter()
    nodes = [0]

    def dfs(i, chosen, banned, cur):
        nodes[0] += 1
        while i < len(sets) and sets[i] in banned:
            i += 1
        if i >= len(sets):
            hist[cur] += 1
            sizes[len(chosen)] += 1
            return
        x = sets[i]
        nb = set(banned)
        for y in chosen:
            nb |= partners[x].get(y, set())
        chosen.append(x)
        dfs(i + 1, chosen, nb, cur + w[x])
        chosen.pop()
        dfs(i + 1, chosen, banned | {x}, cur)

    dfs(0, [], set(), 0)
    return scale, hist, sizes, nodes[0]


def max_lubell(n, node_limit=None):
    """Branch and bound for max lambda over legal families.

    Initialised with the construction value, so completing the search
    proves no legal family beats the construction and enumerates all
    extremal families.  Returns dict with best (Fraction), proved
    (bool), extremal_count, extremal_examples (capped), nodes.
    """
    sets, partners = _partners(n)
    scale, w = _scaled_weights(n, sets)
    order = sorted(sets, key=lambda x: -w[x])
    best = [int(construction_value(n) * scale)]
    assert Fraction(best[0], scale) == construction_value(n)
    extremal = []
    extremal_count = [0]
    nodes = [0]
    proved = [True]

    def dfs(i, chosen, banned, cur, rem):
        nodes[0] += 1
        if node_limit is not None and nodes[0] > node_limit:
            proved[0] = False
            return
        if cur + rem < best[0]:
            return
        while i < len(order) and order[i] in banned:
            rem -= w[order[i]]
            i += 1
            if cur + rem < best[0]:
                return
        if i >= len(order):
            if cur > best[0]:
                best[0] = cur
                extremal.clear()
                extremal_count[0] = 0
            if cur == best[0]:
                extremal_count[0] += 1
                if len(extremal) < 200:
                    extremal.append(list(chosen))
            return
        x = order[i]
        nb = set(banned)
        for y in chosen:
            nb |= partners[x].get(y, set())
        chosen.append(x)
        dfs(i + 1, chosen, nb, cur + w[x], rem - w[x])
        chosen.pop()
        dfs(i + 1, chosen, banned | {x}, cur, rem - w[x])

    dfs(0, [], set(), 0, sum(w.values()))
    return {
        "best": Fraction(best[0], scale),
        "proved": proved[0],
        "extremal_count": extremal_count[0],
        "extremal_examples": extremal,
        "nodes": nodes[0],
    }


def census_bruteforce(n):
    """Independent mask census over all families (feasible n <= 4)."""
    sets = proper_sets(n)
    idx = {x: i for i, x in enumerate(sets)}
    trip_masks = [sum(1 << idx[x] for x in t) for t in forbidden_triples(n)]
    w = [Fraction(1, comb(n, popcount(x))) for x in sets]
    hist = Counter()
    maximal = []
    for mask in range(1 << len(sets)):
        if any(mask & t == t for t in trip_masks):
            continue
        val = sum(w[i] for i in range(len(sets)) if mask >> i & 1)
        hist[val] += 1
        if all(
            any((mask | (1 << i)) & t == t for t in trip_masks)
            for i in range(len(sets))
            if not mask >> i & 1
        ):
            maximal.append((mask, val))
    return hist, maximal, sets


# ---------------------------------------------------------------- Ramsey

def rank_coloring(n, k):
    """Colour proper sets by rank 1..k (needs n - 1 <= k); empty/[n] colour 0.

    Each colour class is a single rank (an antichain) plus possibly
    the empty set / [n], which are comparable with everything, so no
    monochromatic forbidden triple exists.  This shows R_k > k + 1.
    """
    col = {}
    for x in range(1 << n):
        s = popcount(x)
        col[x] = 0 if s in (0, n) else min(s, k) - 1
    return col


def mono_triples(n, coloring):
    return [t for t in forbidden_triples(n)
            if coloring[t[0]] == coloring[t[1]] == coloring[t[2]]]


def avoiding_colorings_bruteforce(n, k):
    """Count k-colourings of proper sets with no mono forbidden triple."""
    sets = proper_sets(n)
    trips = forbidden_triples(n)
    count = 0
    for code in range(k ** len(sets)):
        col, c = {}, code
        for x in sets:
            col[x] = c % k
            c //= k
        if not any(col[a] == col[b] == col[c] for a, b, c in trips):
            count += 1
    return count


def avoiding_coloring_search(n, k, node_limit=2_000_000):
    """Backtracking search for an avoiding k-colouring of B_n proper sets.

    Returns (coloring or None, nodes, exhausted).  exhausted=True with
    coloring None proves every k-colouring has a monochromatic triple.
    """
    sets, partners = _partners(n)
    order = sorted(sets, key=lambda x: -sum(len(v) for v in partners[x].values()))
    col = {}
    nodes = [0]

    def dfs(i):
        nodes[0] += 1
        if nodes[0] > node_limit:
            return None
        if i >= len(order):
            return dict(col)
        x = order[i]
        forbidden_colours = set()
        for y, zs in partners[x].items():
            if y in col:
                for z in zs:
                    if z in col and col[z] == col[y]:
                        forbidden_colours.add(col[y])
        for c in range(k):
            if c in forbidden_colours:
                continue
            col[x] = c
            got = dfs(i + 1)
            if got is not None:
                return got
            del col[x]
            if nodes[0] > node_limit:
                return None
        return None

    got = dfs(0)
    return got, nodes[0], nodes[0] <= node_limit


def ramsey_upper_via_bound(k, per_colour_max):
    """Arithmetic: n = k+2, total Lubell of proper sets is n-1 = k+1.

    If every colour class is legal with lambda <= per_colour_max and
    k * per_colour_max < k + 1, some colour class contains a triple.
    Returns (k * per_colour_max, k + 1, holds).
    """
    total = k * per_colour_max
    return total, k + 1, total < k + 1


# ------------------------------------------------------- chains / orbits

def chain_distribution(n, family):
    """Distribution of |F cap chain| over all maximal chains (permutations).

    The mean equals lambda_n(F) exactly (Lubell-Yamamoto-Meshalkin).
    """
    fam = set(family)
    dist = Counter()
    for perm in permutations(range(n)):
        cur, hits = 0, 0
        for i, e in enumerate(perm):
            cur |= 1 << e
            if i < n - 1 and cur in fam:
                hits += 1
        dist[hits] += 1
    return dist


def canonical_form(n, family):
    """Least tuple image of family under all permutations of [n]."""
    best = None
    for perm in permutations(range(n)):
        def img(x):
            y = 0
            for e in range(n):
                if x >> e & 1:
                    y |= 1 << perm[e]
            return y
        form = tuple(sorted(img(x) for x in family))
        if best is None or form < best:
            best = form
    return best


# ------------------------------------------------------------ heuristics

def greedy_maximal(n, rng, weight_order=False):
    """Random-order (or weight-descending) greedy maximal legal family."""
    sets, partners = _partners(n)
    scale, w = _scaled_weights(n, sets)
    order = list(sets)
    if weight_order:
        order.sort(key=lambda x: -w[x])
    else:
        rng.shuffle(order)
    chosen, banned = [], set()
    for x in order:
        if x in banned:
            continue
        for y in chosen:
            banned |= partners[x].get(y, set())
        chosen.append(x)
    return chosen


def local_search(n, rng, restarts=200, steps=400):
    """Seeded hill climbing: add/remove/swap moves keeping legality.

    Returns (best family, best lambda).  Used only as a heuristic
    probe for n where exact search is out of reach.
    """
    sets, partners = _partners(n)
    # Not seeded with the construction: the returned value is what the
    # search itself actually found.
    best_fam, best_val = [], Fraction(0)

    def bad_counts(chosen):
        """bad[x] = number of chosen pairs {y, z} with {x, y, z} forbidden."""
        bad = {x: 0 for x in sets}
        chosen_list = sorted(chosen)
        for i, y in enumerate(chosen_list):
            for z in chosen_list[i + 1:]:
                for x in partners[y].get(z, set()):
                    bad[x] += 1
        return bad

    for _ in range(restarts):
        chosen = set(greedy_maximal(n, rng))
        val = lubell(n, chosen)
        if val > best_val:
            best_fam, best_val = sorted(chosen), val
        for _step in range(steps):
            move = rng.random()
            if move < 0.45:  # add a random legal set
                bad = bad_counts(chosen)
                cand = [x for x in sets if x not in chosen and bad[x] == 0]
                if not cand:
                    continue
                chosen.add(rng.choice(cand))
                val = lubell(n, chosen)
            elif move < 0.9 and chosen:  # swap: remove one, refill greedily
                trial = chosen - {rng.choice(sorted(chosen))}
                bad = bad_counts(trial)
                order = [y for y in sets if y not in trial]
                rng.shuffle(order)
                for y in order:
                    if bad[y] == 0:
                        for z in trial:
                            for x in partners[y].get(z, set()):
                                bad[x] += 1
                        trial.add(y)
                tval = lubell(n, trial)
                if tval >= val:
                    chosen, val = trial, tval
            else:  # restart from greedy
                chosen = set(greedy_maximal(n, rng))
                val = lubell(n, chosen)
            if val > best_val:
                best_fam, best_val = sorted(chosen), val
    return best_fam, best_val


def candidate_families(n):
    """Named candidate families: (name, family)."""
    full = (1 << n) - 1
    cands = [
        ("construction F_P", construction(n)),
        ("complement of F_P", complement_family(n, construction(n))),
        ("full rank 1", full_rank(n, 1)),
        ("full rank 2", full_rank(n, 2)),
        ("full middle rank", full_rank(n, n // 2)),
        ("maximal chain (proper part)",
         [(1 << k) - 1 for k in range(1, n)]),
        ("singletons + co-singletons",
         full_rank(n, 1) + full_rank(n, n - 1)),
        ("sets containing 0, size <= 2",
         [x for x in proper_sets(n) if x & 1 and popcount(x) <= 2]),
        ("sets containing 0 and not 1",
         [x for x in proper_sets(n) if x & 1 and not x & 2]),
        ("intervals [a,b] proper nonempty",
         sorted({sum(1 << e for e in range(a, b + 1))
                 for a in range(n) for b in range(a, n)} - {0, full})),
        ("majority sets (size > n/2, proper)",
         [x for x in proper_sets(n) if popcount(x) > n / 2]),
    ]
    return cands
