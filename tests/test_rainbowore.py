import random
import unittest
from math import factorial

from rainbowore.core import (
    INF, anneal_min_rainbow, census_graphs, census_systems, complete_graph,
    complete_rainbow_count, complete_system, count_rainbow,
    count_rainbow_dp, delta, edges_of, find_rainbow, graph_from_edges,
    greedy_deletion_system, ham_cycle_count, hamiltonian_cycles,
    identical_system, join_independent, low_degree_graph,
    rotating_low_degree_system, sigma2,
)


class TestSigma2(unittest.TestCase):
    def test_complete_is_inf(self):
        self.assertEqual(sigma2(complete_graph(5)), INF)

    def test_join_independent(self):
        # b independent vertices of degree n-b, clique side degree n-1
        for n, b in [(5, 3), (6, 3), (7, 4), (8, 4)]:
            g = join_independent(n, b)
            self.assertEqual(sigma2(g), 2 * (n - b))
            self.assertEqual(delta(g), n - b)

    def test_low_degree_ore_not_dirac(self):
        for n in range(4, 11):
            g = low_degree_graph(n, 0, {1, 2})
            self.assertEqual(sigma2(g), n)   # Ore holds with equality
            self.assertEqual(delta(g), 2)    # Dirac fails badly

    def test_pendant_sigma2_n_minus_1(self):
        for n in range(4, 9):
            g = low_degree_graph(n, 0, {1})
            self.assertEqual(sigma2(g), n - 1)

    def test_ore_forces_delta_at_least_2(self):
        for g in census_graphs(5, 5):
            self.assertGreaterEqual(delta(g), 2)

    def test_min_edges_ore(self):
        self.assertEqual(
            min(len(edges_of(g)) for g in census_graphs(5, 5)), 7)
        self.assertEqual(
            min(len(edges_of(g)) for g in census_graphs(6, 6)), 9)


class TestCounting(unittest.TestCase):
    def test_complete_closed_form(self):
        for n in range(3, 8):
            self.assertEqual(count_rainbow(complete_system(n)),
                             complete_rainbow_count(n))

    def test_dp_oracle_agrees(self):
        rng = random.Random(3)
        for n in (5, 6):
            for _ in range(15):
                system = greedy_deletion_system(n, n, rng)
                self.assertEqual(count_rainbow_dp(system),
                                 2 * count_rainbow(system))

    def test_identical_system_factorial(self):
        for g in census_graphs(5, 5)[:20]:
            self.assertEqual(count_rainbow(identical_system(g)),
                             ham_cycle_count(g) * factorial(5))

    def test_hamiltonian_cycle_count(self):
        for n in range(3, 9):
            self.assertEqual(len(hamiltonian_cycles(n)),
                             factorial(n - 1) // 2)

    def test_find_rainbow_witness_valid(self):
        system = rotating_low_degree_system(6)
        cycle, colours = find_rainbow(system)
        self.assertEqual(sorted(colours), list(range(6)))
        for (u, v), c in zip(cycle, colours):
            self.assertTrue(system[c][u] >> v & 1)

    def test_find_rainbow_none(self):
        system = identical_system(low_degree_graph(6, 0, {1}))
        self.assertIsNone(find_rainbow(system))
        self.assertEqual(count_rainbow(system), 0)


class TestTheoremSmall(unittest.TestCase):
    def test_census_n4_ore(self):
        graphs, dist = census_systems(4, 4)
        self.assertEqual(graphs, 10)
        self.assertEqual(sum(dist.values()), 10 ** 4)
        self.assertNotIn(0, dist)          # theorem holds, exhaustively
        self.assertEqual(min(dist), 12)    # extremal systems exist
        self.assertEqual(dist[12], 42)

    def test_census_n4_below_threshold(self):
        graphs, dist = census_systems(4, 3)
        self.assertEqual(graphs, 22)
        self.assertEqual(dist[0], 12)      # sharp: failures at sigma_2 = n-1

    def test_census_n3(self):
        _, dist = census_systems(3, 3)
        self.assertEqual(dist, {6: 1})
        _, dist2 = census_systems(3, 2)
        self.assertEqual(dist2[0], 3)

    def test_identical_ore_graphs_hamiltonian(self):
        for n in (5, 6):
            for g in census_graphs(n, n):
                self.assertGreater(ham_cycle_count(g), 0)

    def test_rotating_low_degree_has_rainbow(self):
        for n in range(4, 9):
            system = rotating_low_degree_system(n)
            self.assertTrue(all(sigma2(g) == n for g in system))
            self.assertGreater(count_rainbow(system), 0)

    def test_rotating_pendant_below_threshold_still_rainbow(self):
        # every colour at sigma_2 = n-1, but the pendant vertex rotates
        for n in range(4, 9):
            system = tuple(low_degree_graph(n, i, {(i + 1) % n})
                           for i in range(n))
            self.assertTrue(all(sigma2(g) == n - 1 for g in system))
            self.assertGreater(count_rainbow(system), 0)


class TestSearch(unittest.TestCase):
    def test_greedy_deletion_keeps_ore(self):
        rng = random.Random(9)
        for n in (6, 7):
            system = greedy_deletion_system(n, n, rng)
            self.assertTrue(all(sigma2(g) >= n for g in system))
            self.assertGreater(count_rainbow(system), 0)

    def test_anneal_min_positive_under_ore(self):
        rng = random.Random(11)
        count, system = anneal_min_rainbow(5, 5, rng, 300, restarts=2)
        self.assertGreater(count, 0)
        self.assertTrue(all(sigma2(g) >= 5 for g in system))

    def test_two_weak_single_edge_colours_block(self):
        # two colours that both contain only the same single edge can
        # never both be used, however dense the other colours are
        n = 6
        weak = graph_from_edges(n, [(0, 1)])
        system = (weak, weak) + tuple(complete_graph(n) for _ in range(n - 2))
        self.assertEqual(count_rainbow(system), 0)

    def test_one_weak_single_edge_colour_ok(self):
        n = 6
        weak = graph_from_edges(n, [(0, 1)])
        system = (weak,) + tuple(complete_graph(n) for _ in range(n - 1))
        self.assertGreater(count_rainbow(system), 0)


if __name__ == "__main__":
    unittest.main()
