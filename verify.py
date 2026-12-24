#!/usr/bin/env python3
"""Checks for the paper "The spectral radius of graph powers: two conjectures of Fan and Wang".

The k-th power G^k of a connected graph G joins two vertices if their distance in G is at most k. The spectral radius rho is
the largest eigenvalue of the adjacency matrix. This program starts from these definitions. Whether rho(M) < r holds for a
fraction r is decided with whole numbers: it does exactly if all leading principal minors of rI - M are positive. Floating
point numbers are only used to choose r, so there are no rounding errors in the results.

1. Theorem 3: the numbers k^2-1, 2k^2-k-2, 2k^2-k-1 at the vertices of U_n, a triangle with a path, for k = 2, ..., 8 and
   n = k+3, ..., 60. At every vertex the sum over the neighbors in U_n^k is at most 2k times the own number. The powers of the
   cycle C_n are regular. The tree with the same k-th power as U_n.
2. Corollary 4 for all unicyclic graphs with at most 9 vertices, k = 2, 3, 4, 5: only U_n has the smallest rho(G^k).
3. Theorem 5 for all trees with at most 11 vertices, k = 2, 3, 4, 5: among the trees with n vertices and diameter d the tree
   B(n,d), a path with all other vertices attached to its middle vertex, has the largest rho(T^k). It is the only one if
   d >= 2k-2, and it is not the only one if 3 <= d <= 2k-3 and n >= d+3.
4. Lemma 10 for the same trees: apart from the path only D_n, a path with one leaf at the second vertex, has the smallest value.

Python 3.8 or later, no packages. The last line is CONFIRMED, or the program stops with an error.
"""
from fractions import Fraction

TREES = {2: 1, 3: 1, 4: 2, 5: 3, 6: 6, 7: 11, 8: 23, 9: 47, 10: 106, 11: 235}      # known numbers of trees
UNICYCLIC = {3: 1, 4: 2, 5: 5, 6: 13, 7: 33, 8: 89, 9: 240}                        # known numbers of unicyclic graphs


def check(condition, *what):
    if not condition:
        raise SystemExit('ERROR: ' + ' '.join(map(str, what)))


# A graph is a list adj: adj[v] is the list of the neighbors of v.

def graph(n, edges):
    adj = [[] for _ in range(n)]
    for i, j in edges:
        check(i != j and j not in adj[i], 'bad edge', i, j)
        adj[i].append(j)
        adj[j].append(i)
    return adj


def distances(adj):
    table = []
    for s in range(len(adj)):
        dist = {s: 0}
        queue = [s]
        for v in queue:
            for w in adj[v]:
                if w not in dist:
                    dist[w] = dist[v] + 1
                    queue.append(w)
        check(len(dist) == len(adj), 'graph is not connected', adj)
        table.append([dist[v] for v in range(len(adj))])
    return table


def power(table, k):
    """The adjacency matrix of the k-th power, from the table of the distances."""
    return [[int(0 < x <= k) for x in row] for row in table]


def below(M, r):
    """Whether the largest eigenvalue of the symmetric matrix M is smaller than the fraction r (elimination without fractions)."""
    n = len(M)
    W = [[(r.numerator if i == j else 0) - r.denominator * M[i][j] for j in range(n)] for i in range(n)]
    last = 1
    for k in range(n):
        minor = W[k][k]
        if minor <= 0:
            return False
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                W[i][j] = (W[i][j] * minor - W[i][k] * W[k][j]) // last
        last = minor
    return True


def estimate(M):
    """The largest eigenvalue of M in floating point arithmetic."""
    lists = [[j for j, x in enumerate(row) if x] for row in M]
    x = [1.0] * len(M)
    r = 0.0
    for step in range(5000):
        y = [x[i] + sum(x[j] for j in a) for i, a in enumerate(lists)]
        old, r = r, sum(a * b for a, b in zip(x, y)) / sum(a * a for a in x) - 1
        top = max(y)
        x = [a / top for a in y]
        if step > 50 and abs(r - old) < 1e-14:
            break
    return r


def polynomial(M):
    """The characteristic polynomial of M (Faddeev and LeVerrier)."""
    n = len(M)
    K = [[int(i == j) for j in range(n)] for i in range(n)]
    c = [1]
    for k in range(1, n + 1):
        K = [[sum(M[i][v] * K[v][j] for v in range(n) if M[i][v]) for j in range(n)] for i in range(n)]
        trace = sum(K[i][i] for i in range(n))
        check(trace % k == 0, 'characteristic polynomial')
        c.append(-trace // k)
        for i in range(n):
            K[i][i] += c[k]
    return c


def rooted(adj, v, excluded):
    return tuple(sorted(rooted(adj, w, (v,)) for w in adj[v] if w not in excluded))


def tree_code(adj):
    """The same for two trees exactly if they differ only by the names of the vertices."""
    return min(rooted(adj, v, ()) for v in range(len(adj)))


def all_trees(n_max):
    level = [[[1], [0]]]
    yield 2, level
    for n in range(3, n_max + 1):
        larger = {}
        for adj in level:
            for v in range(n - 1):
                new = [list(a) for a in adj] + [[v]]
                new[v].append(n - 1)
                larger.setdefault(tree_code(new), new)
        level = list(larger.values())
        yield n, level


def unicyclic_code(adj):
    """The rooted trees along the cycle, read in all ways."""
    degree = [len(a) for a in adj]
    leaves = [v for v in range(len(adj)) if degree[v] == 1]
    for v in leaves:                                                     # remove leaves until only the cycle is left
        degree[v] = 0
        for w in adj[v]:
            if degree[w] > 0:
                degree[w] -= 1
                if degree[w] == 1:
                    leaves.append(w)
    rest = [v for v in range(len(adj)) if degree[v] == 2]
    cycle = [rest[0]]
    while len(cycle) < len(rest):
        cycle.append(next(w for w in adj[cycle[-1]] if degree[w] == 2 and w not in cycle))
    trees = [rooted(adj, v, [w for w in cycle if w in adj[v]]) for v in cycle]
    g = len(cycle)
    return min(tuple(trees[(i + s * j) % g] for j in range(g)) for i in range(g) for s in (1, -1))


def U(n):
    """Vertices 0 and 1 and the path 2, 3, ..., n-1, where 0, 1, 2 form a triangle."""
    return graph(n, [(0, 1), (0, 2)] + [(i, i + 1) for i in range(1, n - 1)])


def cycle(n):
    return graph(n, [(i, (i + 1) % n) for i in range(n)])


def path_with_leaves(n, d, i):
    """The tree T(i): a path with the vertices 1, ..., d+1 (here 0, ..., d) and n-d-1 leaves at the vertex i."""
    return graph(n, [(j, j + 1) for j in range(d)] + [(i - 1, j) for j in range(d + 1, n)])


def separate(low, high):
    """A fraction between two floating point numbers."""
    check(high - low > 1e-7, 'two values are too close', low, high)
    return Fraction((low + high) / 2).limit_denominator(10 ** 8)


def part_1():
    for n in range(5, 61):
        table, table_c = distances(U(n)), distances(cycle(n))
        tree = distances(path_with_leaves(n, n - 2, 2))
        for k in range(2, min(8, n - 3) + 1):
            # vertex 0 and 1: k^2-1; the first k-1 vertices of the path: 2k^2-k-2; the others: 2k^2-k-1
            y = [k * k - 1] * 2 + [2 * k * k - k - 2] * (k - 1) + [2 * k * k - k - 1] * (n - k - 1)
            M = power(table, k)
            sums = [sum(b for a, b in zip(row, y) if a) for row in M]
            check(all(s <= 2 * k * b for s, b in zip(sums, y)) and any(s < 2 * k * b for s, b in zip(sums, y)), 'Theorem 3', n, k)
            degrees = {sum(row) for row in power(table_c, k)}
            check(degrees == {min(2 * k, n - 1)}, 'power of the cycle', n, k)
            if n <= 2 * k:
                check(any(0 in row[:i] + row[i + 1:] for i, row in enumerate(M)), 'U_n^k is not complete', n, k)
            order = [0, 2] + list(range(3, n)) + [1]                     # path 1, 2, 3, ..., n-1 and the leaf at vertex 2
            check(all(M[order[i]][order[j]] == int(0 < tree[i][j] <= k) for i in range(n) for j in range(n)), 'the same power', n, k)
    print('Theorem 3: rho(U_n^k) < rho(C_n^k) for k = 2, ..., 8 and n = k+3, ..., 60')


def part_2(trees):
    for n in range(4, 10):
        graphs = {}
        for adj in trees[n]:
            for i in range(n):
                for j in range(i):
                    if j not in adj[i]:
                        new = [list(a) for a in adj]
                        new[i].append(j)
                        new[j].append(i)
                        graphs.setdefault(unicyclic_code(new), new)
        check(len(graphs) == UNICYCLIC[n], 'number of unicyclic graphs', n, len(graphs))
        special = unicyclic_code(U(n))
        tables = {c: distances(g) for c, g in graphs.items()}
        for k in range(2, min(5, n - 3) + 1):
            powers = {c: power(t, k) for c, t in tables.items()}
            values = {c: estimate(M) for c, M in powers.items()}
            r = separate(values[special], min(v for c, v in values.items() if c != special))
            check(below(powers[special], r), 'Corollary 4, U_n', n, k)
            check(not any(below(M, r) for c, M in powers.items() if c != special), 'Corollary 4', n, k)
            print('n = %d, k = %d: %3d unicyclic graphs, rho(U_n^k) = %.6f < %.6f < rho(G^k) for all others'
                  % (n, k, len(graphs), values[special], r))


def part_3(trees):
    for n in range(4, 12):
        tables = [distances(t) for t in trees[n]]
        classes = {}
        for t in tables:
            classes.setdefault(max(map(max, t)), []).append(t)
        for k in range(2, 6):
            ties = []
            for d in range(2, n - 1):
                B = path_with_leaves(n, d, d // 2 + 1)
                table = distances(B)
                check(max(map(max, table)) == d and len(classes[d]) > 0, 'diameter', n, d)
                M = power(table, k)
                best = estimate(M)
                c = polynomial(M)
                others = []
                equal = 0
                for t in classes[d]:
                    K = power(t, k)
                    v = estimate(K)
                    if abs(v - best) < 1e-9:
                        check(polynomial(K) == c, 'nearly the same value', n, k, d)
                        equal += 1
                    else:
                        check(v < best, 'Theorem 5', n, k, d)
                        others.append((v, K))
                check(equal >= 1, 'the balanced tree is in the list', n, d)
                if others:
                    r = separate(max(v for v, K in others), best)
                    check(not below(M, r) and all(below(K, r) for v, K in others), 'Theorem 5', n, k, d)
                if d >= 2 * k - 2:
                    check(equal == 1, 'Theorem 5, only one tree', n, k, d)
                elif d >= 3 and n >= d + 3:
                    check(equal >= 2, 'the condition d >= 2k-2', n, k, d)
                ties.append('%d:%d' % (d, equal))
            print('n = %2d, k = %d: %3d trees; diameter:number of trees with the largest value  %s' % (n, k, len(tables), ' '.join(ties)))


def part_4(trees):
    for k in range(2, 6):
        for n in range(k + 3, 12):
            special = tree_code(path_with_leaves(n, n - 2, 2))
            path = tree_code(path_with_leaves(n, n - 1, 1))
            powers = [(tree_code(t), power(distances(t), k)) for t in trees[n]]
            low = [M for c, M in powers if c == special]
            others = [M for c, M in powers if c not in (special, path)]
            check(len(low) == 1 and len(others) == TREES[n] - 2, 'trees in Lemma 10', n, k)
            r = separate(estimate(low[0]), min(map(estimate, others)))
            check(below(low[0], r) and not any(below(M, r) for M in others), 'Lemma 10', n, k)
    print('Lemma 10: only the tree D_n has the second smallest value, k = 2, ..., 5 and n = k+3, ..., 11')


def main():
    part_1()
    trees = dict(all_trees(11))
    for n in trees:
        check(len(trees[n]) == TREES[n], 'number of trees', n, len(trees[n]))
    part_2(trees)
    print('Corollary 4: U_n is the only unicyclic graph with the smallest value in these cases')
    part_3(trees)
    print('Theorem 5: the tree B(n,d) has the largest value, and it is the only one if d >= 2k-2')
    part_4(trees)
    print('CONFIRMED')


main()
