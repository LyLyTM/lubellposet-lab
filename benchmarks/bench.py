"""Benchmark tables for lubellposet-lab. Run: python3 -m benchmarks.bench"""
import random
import time
from collections import Counter
from fractions import Fraction
from math import comb, factorial

from lubellposet.core import (
    author_bound,
    avoiding_coloring_search,
    avoiding_colorings_bruteforce,
    candidate_families,
    canonical_form,
    census_bruteforce,
    chain_distribution,
    complement_family,
    construction,
    construction_value,
    count_legal,
    forbidden_triples,
    full_rank,
    greedy_maximal,
    is_legal,
    local_search,
    lubell,
    max_lubell,
    mono_triples,
    profile,
    proper_sets,
    ramsey_upper_via_bound,
    rank_coloring,
)


def fmt(fr):
    return f"{fr} ({float(fr):.4f})"


def table1_census():
    print("== 1. Census toan bo n=3,4 (oracle mask doc lap) ==")
    for n in (3, 4):
        hist, maximal, _ = census_bruteforce(n)
        top = sorted(hist.items(), reverse=True)[:4]
        print(f"n={n}: {len(proper_sets(n))} tap, {len(forbidden_triples(n))} bo ba cam, "
              f"{sum(hist.values())} ho hop le / {2 ** len(proper_sets(n))}")
        print("   gia tri lambda lon nhat:", [(str(v), c) for v, c in top])
        vals = [v for _, v in maximal]
        print(f"   ho toi dai (maximal) theo bao ham: {len(maximal)}, "
              f"lambda {min(vals)}..{max(vals)}, "
              f"co {dict(sorted(Counter(bin(m).count('1') for m, _ in maximal).items()))}")


def table2_max():
    print("\n== 2. Max lambda chinh xac (B&B) n=4,5,6 so chan tac gia ==")
    for n in (4, 5, 6):
        t0 = time.time()
        res = max_lubell(n)
        profiles = Counter(profile(f) for f in res["extremal_examples"])
        orbits = Counter(canonical_form(n, f) for f in res["extremal_examples"])
        print(f"n={n}: max={fmt(res['best'])} chan={fmt(author_bound(n))} "
              f"proved={res['proved']} cuc tri={res['extremal_count']} ho, "
              f"{len(orbits)} quy dao S_n {sorted(orbits.values())}, "
              f"nodes={res['nodes']} ({time.time()-t0:.1f}s)")
        print(f"   profile cuc tri: {dict(profiles)}")


def table3_construction_gap():
    print("\n== 3. Xay dung F_P va phan bu: lambda=1+2/(n(n-1)) so chan 1+1/(n+2) ==")
    for n in range(4, 21):
        gap = author_bound(n) - construction_value(n)
        print(f"n={n:2d}: F_P={fmt(construction_value(n))} chan={fmt(author_bound(n))} "
              f"gap={gap} ({float(gap):.5f}) legal={is_legal(n, construction(n))}")


def table4_count():
    print("\n== 4. Dem chinh xac ho hop le n=3..6 (DFS cam bo ba) ==")
    for n in (3, 4, 5, 6):
        t0 = time.time()
        scale, hist, sizes, nodes = count_legal(n)
        top = [(str(Fraction(v, scale)), c)
               for v, c in sorted(hist.items(), reverse=True)[:4]]
        mean_size = Fraction(sum(s * c for s, c in sizes.items()),
                             sum(sizes.values()))
        print(f"n={n}: {sum(hist.values())} ho hop le, nodes={nodes} "
              f"({time.time()-t0:.1f}s), co ho max={max(sizes)}, "
              f"co TB={float(mean_size):.2f}, top lambda={top}")


def table5_ramsey():
    print("\n== 5. Ramsey poset R_k: can duoi to mau hang, can tren Lubell ==")
    for k in range(2, 8):
        n = k + 1
        mono = len(mono_triples(n, rank_coloring(n, k)))
        total, need, holds = ramsey_upper_via_bound(k, author_bound(k + 2))
        print(f"k={k}: n=k+1={n} to mau hang bo ba don sac={mono} (R_k>{n}); "
              f"n=k+2={k+2}: k*chan={fmt(total)} < {need} ? {holds} (R_k<={k+2})")
    print("kiem chung truc tiep: k=2,n=4 to mau tranh duoc =",
          avoiding_colorings_bruteforce(4, 2))
    coloring, nodes, exhausted = avoiding_coloring_search(5, 3)
    print(f"k=3,n=5 tim to mau tranh: coloring={coloring} nodes={nodes} "
          f"exhausted={exhausted}")
    for k, best in [(2, Fraction(7, 6)), (3, Fraction(11, 10)),
                    (4, Fraction(16, 15))]:
        total, need, holds = ramsey_upper_via_bound(k, best)
        print(f"max rieng cua lab chung minh R_{k}={k+2}: {k}*{best}={total} < {need}: {holds}")


def table6_chains():
    print("\n== 6. Lambda = ky vong |F cap xich toi dai ngau nhien| ==")
    for n in (4, 5, 6):
        for name, fam in [("F_P", construction(n)),
                          ("phan bu F_P", complement_family(n, construction(n))),
                          ("hang giua", full_rank(n, n // 2))]:
            dist = chain_distribution(n, fam)
            mean = Fraction(sum(h * c for h, c in dist.items()), factorial(n))
            print(f"n={n} {name}: lambda={lubell(n, fam)} mean={mean} "
                  f"dist={dict(sorted(dist.items()))} max hits={max(dist)}")


def table7_candidates():
    print("\n== 7. Ho ung vien quen thuoc: hop le? lambda? ==")
    for n in (6, 7, 8):
        print(f"-- n={n} (chan {fmt(author_bound(n))}, F_P {fmt(construction_value(n))})")
        for name, fam in candidate_families(n):
            legal = is_legal(n, fam)
            print(f"   {name:34s} |F|={len(set(fam)):3d} legal={legal} "
                  f"lambda={fmt(lubell(n, fam))}")


def table8_heuristics():
    print("\n== 8. Greedy / local search co seed, n=7,8 (tham do, khong chung minh) ==")
    for n in (7, 8):
        rng = random.Random(20261223 + n)
        greedy_vals = [lubell(n, greedy_maximal(n, rng)) for _ in range(60)]
        weight_val = lubell(n, greedy_maximal(n, rng, weight_order=True))
        t0 = time.time()
        fam, val = local_search(n, rng, restarts=40, steps=150)
        print(f"n={n}: greedy ngau nhien lambda TB={float(sum(greedy_vals)/len(greedy_vals)):.4f} "
              f"max={fmt(max(greedy_vals))}; greedy trong so={fmt(weight_val)}; "
              f"local search tot nhat={fmt(val)} |F|={len(fam)} "
              f"so F_P={fmt(construction_value(n))} chan={fmt(author_bound(n))} "
              f"({time.time()-t0:.1f}s)")


if __name__ == "__main__":
    t0 = time.time()
    table1_census()
    table2_max()
    table3_construction_gap()
    table4_count()
    table5_ramsey()
    table6_chains()
    table7_candidates()
    table8_heuristics()
    print(f"\nTong thoi gian: {time.time()-t0:.1f}s")
