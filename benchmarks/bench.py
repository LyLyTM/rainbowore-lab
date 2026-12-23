"""Benchmark tables for rainbowore-lab.  Run: python3 -m benchmarks.bench"""

import random
import time
from collections import Counter
from math import factorial
from statistics import median

from rainbowore.core import (
    all_edges, anneal_min_rainbow, census_graphs, census_systems,
    complete_graph, complete_rainbow_count, complete_system, count_rainbow,
    count_rainbow_dp, delta, edges_of, graph_from_edges, graph_from_mask,
    greedy_deletion_system, ham_cycle_count, hamiltonian_cycles,
    identical_system, join_independent, low_degree_graph,
    rotating_low_degree_system, sigma2,
)


def table1_census_graphs():
    print("== 1. Census of graphs: sigma_2 distribution, Ore vs Dirac ==")
    for n in range(3, 7):
        dist, ore, dirac = Counter(), [], 0
        for mask in range(1 << len(all_edges(n))):
            g = graph_from_mask(n, mask)
            s = sigma2(g)
            dist[min(s, 2 * n)] += 1
            if s >= n:
                ore.append(g)
            if 2 * delta(g) >= n:
                dirac += 1
        print(f"n={n} sigma2 dist={sorted(dist.items())} ore={len(ore)} "
              f"dirac={dirac} ore-not-dirac="
              f"{sum(1 for g in ore if 2 * delta(g) < n)} "
              f"min-edges-ore={min(len(edges_of(g)) for g in ore)} "
              f"delta-dist-ore={sorted(Counter(delta(g) for g in ore).items())}")


def table2_census_systems():
    print("== 2. Census of systems (exhaustive, n <= 4) ==")
    for n, thr in [(3, 2), (3, 3), (4, 3), (4, 4)]:
        graphs, dist = census_systems(n, thr)
        total = sum(dist.values())
        print(f"n={n} thr={thr} graphs/colour={graphs} systems={total} "
              f"no-rainbow={dist.get(0, 0)} min={min(dist)} "
              f"systems-at-min={dist[min(dist)]} max={max(dist)}")


def table3_identical():
    print("== 3. Identical colours: Ore graphs are Hamiltonian ==")
    for n in (5, 6):
        cycles = hamiltonian_cycles(n)
        ore = census_graphs(n, n)
        hams = [ham_cycle_count(g, cycles) for g in ore]
        near = [graph_from_mask(n, m) for m in range(1 << len(all_edges(n)))
                if sigma2(graph_from_mask(n, m)) == n - 1]
        h2 = [ham_cycle_count(g, cycles) for g in near]
        print(f"n={n} ore-graphs={len(ore)} min-ham-cycles={min(hams)} "
              f"non-ham={sum(1 for h in hams if h == 0)} | "
              f"sigma2=n-1 graphs={len(near)} non-ham="
              f"{sum(1 for h in h2 if h == 0)}")


def table4_sharpness():
    print("== 4. Sharpness constructions at sigma_2 = n-1 ==")
    for n in range(4, 9):
        pendant = identical_system(low_degree_graph(n, 0, {1}))
        rotating = tuple(low_degree_graph(n, i, {(i + 1) % n})
                         for i in range(n))
        b = n // 2 + 1

        def rotjoin(shift):
            indep = {(shift + k) % n for k in range(b)}
            return graph_from_edges(
                n, [(u, v) for u, v in all_edges(n)
                    if not (u in indep and v in indep)])

        join_sys = tuple(rotjoin(i) for i in range(n))
        print(f"n={n} identical-pendant rainbow={count_rainbow(pendant)} | "
              f"rotating-pendant sigma2={sigma2(rotating[0])} "
              f"rainbow={count_rainbow(rotating)} | rotating-join "
              f"sigma2={sigma2(join_sys[0])} rainbow={count_rainbow(join_sys)}")


def table5_anneal_min():
    print("== 5. Annealing: fewest rainbow cycles under sigma_2 >= thr ==")
    for n, thr, iters, restarts in [(5, 5, 800, 4), (6, 6, 800, 4),
                                    (7, 7, 200, 3), (8, 8, 60, 2),
                                    (5, 4, 800, 4), (6, 5, 800, 4)]:
        rng = random.Random(11)
        count, system = anneal_min_rainbow(n, thr, rng, iters,
                                           restarts=restarts)
        print(f"n={n} thr={thr} best={count} "
              f"complete={complete_rainbow_count(n)} "
              f"ratio={count / complete_rainbow_count(n):.4f} "
              f"edges/colour={[len(edges_of(g)) for g in system]}")


def table6_greedy_deletion():
    print("== 6. Greedy-deletion Ore systems (near-extremal, random) ==")
    for n in (6, 7, 8):
        rng = random.Random(5)
        counts, edge_counts = [], []
        for _ in range(40):
            system = greedy_deletion_system(n, n, rng)
            counts.append(count_rainbow(system))
            edge_counts.append(median(len(edges_of(g)) for g in system))
        print(f"n={n} rainbow min={min(counts)} median={int(median(counts))} "
              f"max={max(counts)} median-edges/colour={median(edge_counts)} "
              f"complete={complete_rainbow_count(n)}")


def table7_weakening():
    print("== 7. Weakening colours ==")
    for n in (6, 7, 8):
        weak = graph_from_edges(n, [(0, 1)])
        one = (weak,) + tuple(complete_graph(n) for _ in range(n - 1))
        two = (weak, weak) + tuple(complete_graph(n) for _ in range(n - 2))
        print(f"n={n} one single-edge colour rainbow={count_rainbow(one)} | "
              f"two identical single-edge colours rainbow={count_rainbow(two)}")
    # rotating low-degree: delta=2 in every colour, Ore with equality
    for n in range(4, 9):
        system = rotating_low_degree_system(n)
        print(f"n={n} rotating delta=2 system rainbow={count_rainbow(system)} "
              f"complete={complete_rainbow_count(n)} "
              f"ratio={count_rainbow(system) / complete_rainbow_count(n):.4f}")


def table8_solver():
    print("== 8. Solver: closed form, DP oracle, timing ==")
    rng = random.Random(3)
    for n in (5, 6):
        agree = all(
            count_rainbow_dp(s) == 2 * count_rainbow(s)
            for s in (greedy_deletion_system(n, n, rng) for _ in range(15)))
        print(f"n={n} DP oracle agrees on 15 greedy-deletion systems: {agree}")
    for n in range(5, 10):
        t0 = time.time()
        c = count_rainbow(complete_system(n))
        print(f"n={n} complete count={c} closed-form="
              f"{complete_rainbow_count(n)} match={c == complete_rainbow_count(n)} "
              f"time={time.time() - t0:.2f}s cycles={factorial(n - 1) // 2}")


if __name__ == "__main__":
    start = time.time()
    for table in (table1_census_graphs, table2_census_systems,
                  table3_identical, table4_sharpness, table5_anneal_min,
                  table6_greedy_deletion, table7_weakening, table8_solver):
        table()
    print(f"total {time.time() - start:.1f}s")
