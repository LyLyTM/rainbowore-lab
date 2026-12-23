"""Rainbow Hamiltonian cycles in graph systems under Ore-type conditions.

A graph system is a tuple of n graphs G_0..G_{n-1} on the same n vertices.
A rainbow Hamiltonian cycle is a Hamiltonian cycle whose n edges can be
labelled e_0..e_{n-1} with e_i in E(G_i) for every colour i.

sigma_2(G) = min{d(x)+d(y) : xy not in E(G)}, and +inf if G is complete.
The theorem under study (Li & Li, arXiv:2612.34874, abstract only):
sigma_2(G_i) >= n for all i implies a rainbow Hamiltonian cycle exists.

Graphs are represented as tuples of adjacency bitmasks.  Standard library
only; every count below is exact.
"""

from itertools import combinations, permutations, product
from math import factorial

INF = 10 ** 9


def all_edges(n):
    return list(combinations(range(n), 2))


def graph_from_edges(n, edges):
    adj = [0] * n
    for u, v in edges:
        adj[u] |= 1 << v
        adj[v] |= 1 << u
    return tuple(adj)


def complete_graph(n):
    return tuple(((1 << n) - 1) ^ (1 << v) for v in range(n))


def edges_of(adj):
    n = len(adj)
    return [(u, v) for u, v in all_edges(n) if adj[u] >> v & 1]


def degrees(adj):
    return [bin(a).count("1") for a in adj]


def delta(adj):
    return min(degrees(adj))


def sigma2(adj):
    """Ore's sigma_2; INF when the graph is complete."""
    n = len(adj)
    d = degrees(adj)
    best = INF
    for u, v in all_edges(n):
        if not (adj[u] >> v & 1):
            best = min(best, d[u] + d[v])
    return best


def graph_from_mask(n, mask):
    return graph_from_edges(
        n, [e for i, e in enumerate(all_edges(n)) if mask >> i & 1])


def census_graphs(n, threshold):
    """All graphs on n vertices with sigma_2 >= threshold (n <= 6 sane)."""
    out = []
    for mask in range(1 << len(all_edges(n))):
        g = graph_from_mask(n, mask)
        if sigma2(g) >= threshold:
            out.append(g)
    return out


def hamiltonian_cycles(n):
    """Undirected Hamiltonian cycles as tuples of n edges, canonical order."""
    out = []
    for p in permutations(range(1, n)):
        if p[0] < p[-1]:  # kill the reverse direction
            c = (0,) + p
            out.append(tuple(
                tuple(sorted((c[i], c[(i + 1) % n]))) for i in range(n)))
    return out


def colour_availability(system):
    """Map edge -> bitmask of colours whose graph contains the edge."""
    avail = {}
    for i, g in enumerate(system):
        for e in edges_of(g):
            avail[e] = avail.get(e, 0) | (1 << i)
    return avail


def _matching_count(avail_masks, n):
    """Perfect matchings between cycle positions and colours (subset DP)."""
    dp = [0] * (1 << n)
    dp[0] = 1
    for mask in range(1 << n):
        k = bin(mask).count("1")
        if k >= n or dp[mask] == 0:
            continue
        rest = avail_masks[k] & ~mask
        while rest:
            b = rest & -rest
            dp[mask | b] += dp[mask]
            rest -= b
    return dp[(1 << n) - 1]


def count_rainbow(system, cycles=None):
    """Exact number of rainbow Hamiltonian cycles.

    A cycle together with a colour assignment counts once; the same
    undirected cycle with a different assignment counts separately.
    """
    n = len(system)
    if cycles is None:
        cycles = hamiltonian_cycles(n)
    avail = colour_availability(system)
    total = 0
    for c in cycles:
        masks = [avail.get(e, 0) for e in c]
        if 0 not in masks:
            total += _matching_count(masks, n)
    return total


def find_rainbow(system, cycles=None):
    """One witness (cycle edges, colour per position) or None."""
    n = len(system)
    if cycles is None:
        cycles = hamiltonian_cycles(n)
    avail = colour_availability(system)
    for c in cycles:
        masks = [avail.get(e, 0) for e in c]
        if 0 in masks:
            continue
        # backtracking assignment, most constrained position first
        order = sorted(range(n), key=lambda k: bin(masks[k]).count("1"))
        assign = [None] * n

        def bt(idx, used):
            if idx == n:
                return True
            k = order[idx]
            rest = masks[k] & ~used
            while rest:
                b = rest & -rest
                assign[k] = b.bit_length() - 1
                if bt(idx + 1, used | b):
                    return True
                rest -= b
            assign[k] = None
            return False

        if bt(0, 0):
            return c, tuple(assign)
    return None


def count_rainbow_dp(system):
    """Independent oracle: DP over (vertex mask, last, colour mask).

    Counts directed cycles starting at vertex 0, so the result is exactly
    twice count_rainbow (each undirected cycle in two directions).
    """
    n = len(system)
    # dp[(vmask, last, cmask)] = ways; start at 0 with no edge used yet
    dp = {(1, 0, 0): 1}
    for _ in range(n - 1):
        ndp = {}
        for (vmask, last, cmask), ways in dp.items():
            for colour in range(n):
                if cmask >> colour & 1:
                    continue
                nbrs = system[colour][last] & ~vmask
                while nbrs:
                    b = nbrs & -nbrs
                    key = (vmask | b, b.bit_length() - 1, cmask | (1 << colour))
                    ndp[key] = ndp.get(key, 0) + ways
                    nbrs -= b
        dp = ndp
    total = 0
    full_v = (1 << n) - 1
    for (vmask, last, cmask), ways in dp.items():
        if vmask != full_v:
            continue
        rest = ((1 << n) - 1) ^ cmask
        colour = rest.bit_length() - 1
        if system[colour][last] & 1:  # closing edge last -> 0
            total += ways
    return total


def ham_cycle_count(graph, cycles=None):
    n = len(graph)
    if cycles is None:
        cycles = hamiltonian_cycles(n)
    es = set(edges_of(graph))
    return sum(1 for c in cycles if all(e in es for e in c))


def census_systems(n, threshold):
    """Distribution of rainbow counts over all systems with each
    sigma_2(G_i) >= threshold.  Feasible for n <= 4."""
    graphs = census_graphs(n, threshold)
    cycles = hamiltonian_cycles(n)
    dist = {}
    for system in product(graphs, repeat=n):
        c = count_rainbow(system, cycles)
        dist[c] = dist.get(c, 0) + 1
    return len(graphs), dist


# ---------------------------------------------------------------- constructions

def join_independent(n, b):
    """Clique on n-b vertices joined to an independent set of size b.

    Degrees: b-1 on the independent side, n-1 on the clique side, so
    sigma_2 = 2(b-1).  No Hamiltonian cycle when b > n/2.
    """
    indep = set(range(b))
    return graph_from_edges(
        n, [(u, v) for u, v in all_edges(n)
            if not (u in indep and v in indep)])


def low_degree_graph(n, vertex, neighbours):
    """Complete graph with every edge at `vertex` removed except to the
    given neighbours.  With |neighbours| = 2, sigma_2 = n exactly while
    delta = 2: Ore holds, Dirac fails as badly as possible."""
    keep = set(neighbours)
    return graph_from_edges(
        n, [(u, v) for u, v in all_edges(n)
            if not ((u == vertex and v not in keep)
                    or (v == vertex and u not in keep))])


def rotating_low_degree_system(n):
    """Colour i has vertex i of degree 2 (neighbours i+1, i+2 mod n)."""
    return tuple(
        low_degree_graph(n, i, {(i + 1) % n, (i + 2) % n}) for i in range(n))


def identical_system(graph):
    return tuple(graph for _ in range(len(graph)))


def complete_system(n):
    return identical_system(complete_graph(n))


def complete_rainbow_count(n):
    """Closed form: (n-1)!/2 undirected cycles times n! colour assignments."""
    return factorial(n - 1) // 2 * factorial(n)


# ---------------------------------------------------------------- search

def greedy_deletion_system(n, threshold, rng):
    """Start complete; delete edges in random order whenever sigma_2 of
    that colour stays >= threshold.  Near-extremal Ore systems."""
    system = [set(all_edges(n)) for _ in range(n)]
    order = [(i, e) for i in range(n) for e in all_edges(n)]
    rng.shuffle(order)
    for i, e in order:
        system[i].discard(e)
        if sigma2(graph_from_edges(n, system[i])) < threshold:
            system[i].add(e)
    return tuple(graph_from_edges(n, s) for s in system)


def anneal_min_rainbow(n, threshold, rng, iterations, restarts=1):
    """Local search for a system with each sigma_2 >= threshold and as few
    rainbow Hamiltonian cycles as possible.  Returns (count, system)."""
    cycles = hamiltonian_cycles(n)
    edges = all_edges(n)
    best_count, best_system = None, None
    for _ in range(restarts):
        system = [set(edges_of(g))
                  for g in greedy_deletion_system(n, threshold, rng)]
        cur = count_rainbow(
            tuple(graph_from_edges(n, s) for s in system), cycles)
        for _ in range(iterations):
            if cur == 0:
                break
            i = rng.randrange(n)
            e = rng.choice(edges)
            trial = [set(s) for s in system]
            trial[i].symmetric_difference_update({e})
            if sigma2(graph_from_edges(n, trial[i])) < threshold:
                continue
            c = count_rainbow(
                tuple(graph_from_edges(n, s) for s in trial), cycles)
            if c <= cur or rng.random() < 0.01:
                system, cur = trial, c
        if best_count is None or cur < best_count:
            best_count = cur
            best_system = tuple(graph_from_edges(n, s) for s in system)
        if best_count == 0:
            break
    return best_count, best_system
