#!/usr/bin/env python3
"""Second program for the paper "The spectral radius of graph powers: two conjectures of Fan and Wang".

It shares no code with verify.py and follows the proof of Theorem 5.

1. Lemma 9, with fractions, for d = 4, ..., 13, k = 2, ..., 5, every i <= d/2 and several numbers r: formula (4) for the
   inverse of a block matrix, the reflection, the matrix B with its signs, equation (7), D >= 0 on the left half, the sign of
   g_(i+1)(r) - g_i(r), and equality exactly if i >= d+2-k.
2. Lemma 7 for all trees with 5 to 10 vertices, in floating point arithmetic: the tree T(i) with the largest sum of eigenvector
   entries in a window has at least the spectral radius of T, and it is larger if d >= 2k-2 and T is not a tree T(j).
3. Lemma 8 in floating point arithmetic: r - m + 1 = m g_i(r) for the spectral radius r of T(i)^k.
4. The moves in the proof of Lemma 10 for all trees with 5 to 9 vertices, in floating point arithmetic: no move makes the spectral
   radius of T^k larger, and it gets smaller if k >= 3 and n >= k+3 and the result is the tree D_n.
5. The condition d >= 2k-2: two different trees with the same k-th power if 3 <= d <= 2k-3 and n >= d+3.

Python 3.8 or later, no packages. The last line is CONFIRMED, or the program stops with an error.
"""
import sys
from fractions import Fraction as Q
from itertools import product


def need(ok, text, *data):
    if not ok:
        print('ERROR in', text, *data)
        sys.exit(1)


def solve(M, b):
    """Solve Mx = b for a positive definite matrix M; None if a pivot is not positive."""
    n = len(b)
    M = [list(row) + [b[i]] for i, row in enumerate(M)]
    for k in range(n):
        if not M[k][k] > 0:
            return None
        for i in range(n):
            if i != k and M[i][k] != 0:
                q = M[i][k] / M[k][k]
                for j in range(k, n + 1):
                    M[i][j] -= q * M[k][j]
    return [M[i][n] / M[i][i] for i in range(n)]


def line(points, k):
    """Adjacency matrix of the k-th power of the path on consecutive integers."""
    return [[int(0 < abs(a - b) <= k) for b in points] for a in points]


def shifted(A, r):
    return [[(r if i == j else 0) - A[i][j] for j in range(len(A))] for i in range(len(A))]


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


# ---------------------------------------------------------------- part 1

def above(A, k):
    """A fraction that is a little larger than the largest eigenvalue of A."""
    low, high = Q(0), Q(2 * k)
    while high - low > Q(1, 200):
        r = (low + high) / 2
        if solve(shifted(A, r), [Q(1)] * len(A)) is None:
            low = r
        else:
            high = r
    return high


def lemma_9(d, k, i, r):
    p, q = i - 1, d + 1 - i
    need(q - p >= 2, 'range of i')
    window = lambda a: int(abs(a) <= k - 1)
    I = list(range(-p, q))
    need(len(I) == d, 'length of I')
    A = line(I, k)
    u = [window(a) for a in I]
    F = solve(shifted(A, r), [Q(x) for x in u])
    need(min(F) >= 0, 'f >= 0')
    results, brackets = [], []
    for z in (q, -p - 1):
        J = I + [z]
        s = [int(abs(a - z) <= k) for a in I]
        whole = solve(shifted([[int(0 < abs(a - b) <= k) for b in J] for a in J], r), [Q(x) for x in u + [window(z)]])
        g = dot(whole, u + [window(z)])
        den = r - dot(s, solve(shifted(A, r), [Q(x) for x in s]))
        bracket = window(z) + dot(s, F)
        need(den > 0 and g == dot(u, F) + bracket ** 2 / den, '(4)', d, k, i, r)
        results.append(g)
        brackets.append((den, bracket))
    need(brackets[0][0] == brackets[1][0], 'denominators', d, k, i, r)
    mirror = lambda a: q - 1 - p - a
    f = dict(zip(I, F))
    D = {a: f[a] - f[mirror(a)] for a in I}
    S = I[:min(k, d)]
    need(sorted(mirror(a) for a in S) == [a for a in I if q - a <= k], 'neighbors of q')
    difference = window(-p - 1) - window(q) + sum(D[a] for a in S)
    need(difference == brackets[1][1] - brackets[0][1] >= 0, '(5)', d, k, i, r)
    half = [a for a in I if 2 * a < q - 1 - p]
    link = lambda a, b: int(0 < abs(a - b) <= k)
    B = {(a, b): link(a, b) - link(a, mirror(b)) for a in half for b in half}
    for a in half:
        right = window(a) - window(mirror(a))
        need(right >= 0 and D[a] >= 0, '(6)', d, k, i, r, a)
        need(r * D[a] - sum(B[a, b] * D[b] for b in half) == right, '(7)', d, k, i, r, a)
        need(all(B[a, b] == B[b, a] and B[a, b] in ((-1, 0) if a == b else (0, 1)) for b in half), 'signs of B', d, k, a)
    if q >= k and p >= k - 1:
        need(D[-p] > 0 and window(-(k - 1)) > window(mirror(-(k - 1))) and mirror(-p) not in S, 'strict inequality', d, k, i, r)
        need(all(B[a, a + 1] == 1 for a in range(-p, -(k - 1))), 'connected part of B', d, k, i)
    left, right = results
    need(right >= left and (right == left) == (i >= d + 2 - k) and (q >= k) == (i <= d + 1 - k), 'Lemma 9', d, k, i, r)
    return right > left


count = strict = 0
for d, k in product(range(4, 14), range(2, 6)):
    start = above(line(range(d + 1), k), k)
    for i in range(2, d // 2 + 1):
        for r in (start, start + Q(1, 9), Q(2 * k), Q(2 * k) + Q(8, 3), Q(41)):
            count += 1
            strict += lemma_9(d, k, i, r)
print('Lemma 9: %d comparisons with fractions, %d strict, %d equalities' % (count, strict, count - strict), flush=True)


# ---------------------------------------------------------------- parts 2 to 5

def dist_table(parent):
    """Distances in the tree in which vertex v > 0 is joined to parent[v] < v."""
    n = len(parent)
    T = [[0] * n for _ in range(n)]
    for v in range(1, n):
        for w in range(v):
            T[v][w] = T[w][v] = T[parent[v]][w] + 1
    return T


def top(table, k):
    """Largest eigenvalue of the k-th power and its positive eigenvector with length 1."""
    n = len(table)
    near = [[j for j in range(n) if 0 < table[i][j] <= k] for i in range(n)]
    x = [1.0] * n
    for step in range(20000):
        y = [2 * x[i] + sum(x[j] for j in near[i]) for i in range(n)]
        size = sum(a * a for a in y) ** 0.5
        y = [a / size for a in y]
        change = max(abs(a - b) for a, b in zip(x, y))
        x = y
        if change < 1e-14:
            break
    r = sum(x[i] * x[j] for i in range(n) for j in near[i])
    need(all(abs(sum(x[j] for j in near[i]) - r * x[i]) < 1e-10 for i in range(n)), 'eigenvector', table, k)
    return r, x


def standard(n, d, i):
    """Distances in T(i): the path 0, ..., d and n-d-1 leaves at the vertex i-1."""
    return dist_table([0] + list(range(d)) + [i - 1] * (n - d - 1))


def shape(table):
    """The sorted rows of the table of distances, a name that is the same for equal trees."""
    return tuple(sorted(tuple(sorted(row)) for row in table))


def longest_path(table):
    n = len(table)
    d, a, b = max((table[i][j], -i, -j) for i in range(n) for j in range(n))
    a, b = -a, -b
    return d, sorted((v for v in range(n) if table[a][v] + table[v][b] == d), key=lambda v: table[a][v])


def every_tree(n):
    """Every tree with n vertices, some of them several times: lists of parents that do not decrease."""
    def extend(parent):
        if len(parent) == n:
            yield parent
        else:
            for w in range(parent[-1], len(parent)):
                yield from extend(parent + [w])
    return extend([0, 0])


memory = {}
for n in range(5, 11):
    seen, tests, equal = set(), 0, 0
    for parent in every_tree(n):
        table = dist_table(parent)
        name = shape(table)
        if name in seen:
            continue
        seen.add(name)
        d, P = longest_path(table)
        need(len(P) == d + 1, 'longest path', parent)
        outer = [v for v in range(n) if v not in P]
        m = len(outer)
        if m == 0:
            continue
        is_standard = any(name == shape(standard(n, d, j)) for j in range(2, d + 1))
        for k in range(2, 6):
            rho, x = top(table, k)
            sums = {j: sum(x[P[l - 1]] for l in range(1, d + 2) if abs(l - j) <= k - 1) for j in range(2, d + 1)}
            i = max(sums, key=sums.get)
            for z in outer:
                h, j = min((table[z][P[l - 1]], l) for l in range(1, d + 2))
                need(2 <= j <= d and all(table[z][P[l - 1]] == h + abs(l - j) for l in range(1, d + 2)), 'nearest vertex', parent)
                seen_sum = sum(x[v] for v in P if table[z][v] <= k)
                need(seen_sum <= sums[i] + 1e-12, 'Lemma 7, sums', parent, k)
            if (n, d, i, k) not in memory:
                memory[n, d, i, k] = top(standard(n, d, i), k)[0]
            other = memory[n, d, i, k]
            tests += 1
            need(other > rho - 1e-10, 'Lemma 7', parent, k)
            if abs(other - rho) < 1e-9:
                equal += 1
                need(is_standard or d <= 2 * k - 3, 'Lemma 7, equality', parent, k)
    need(len(seen) == {5: 3, 6: 6, 7: 11, 8: 23, 9: 47, 10: 106}[n], 'number of trees', n, len(seen))
    print('Lemma 7: n = %2d, %3d trees, %4d tests, %4d equalities' % (n, len(seen), tests, equal), flush=True)

for n, d, k in product(range(6, 13), range(2, 11), range(2, 6)):
    m = n - d - 1
    if m < 1:
        continue
    values = []
    for i in range(2, d + 1):
        r, _ = top(standard(n, d, i), k)
        u = [float(abs(l - i) <= k - 1) for l in range(1, d + 2)]
        y = solve(shifted(line(range(d + 1), k), r), u)
        need(y is not None and abs(r - m + 1 - m * dot(u, y)) < 1e-7, 'Lemma 8', n, d, k, i)
        values.append(r)
    best = max(values)
    middle = values[d // 2 + 1 - 2]
    need(abs(middle - best) < 1e-9, 'Theorem 5', n, d, k)
    if d >= 2 * k - 2:
        need(sum(abs(v - best) < 1e-9 for v in values) == 1 + d % 2, 'Theorem 5, uniqueness', n, d, k)
print('Lemma 8 and Theorem 5 for the trees T(i) with 6 to 12 vertices', flush=True)


def neighbors(table):
    return [[w for w in range(len(table)) if table[v][w] == 1] for v in range(len(table))]


def pendant_paths(near, v):
    """All pendant paths at v, as lists that begin next to v."""
    paths = []
    for w in near[v]:
        way = [v, w]
        while len(near[way[-1]]) == 2:
            way.append(next(x for x in near[way[-1]] if x != way[-2]))
        if len(near[way[-1]]) == 1:
            paths.append(way[1:])
    return paths


def after_move(table, x, y):
    """Distances after the last vertex of the pendant path y is joined to the last vertex of the pendant path x."""
    z = y[-1]
    new = [list(row) for row in table]
    for w in range(len(table)):
        if w != z:
            new[z][w] = new[w][z] = table[x[-1]][w] + 1
    return new


radius = {}
moves = strict_moves = 0
for n in range(5, 10):
    seen = {}
    for parent in every_tree(n):
        table = dist_table(parent)
        seen.setdefault(shape(table), table)
    D = shape(standard(n, n - 2, 2))
    path = shape(dist_table([0] + list(range(n - 1))))
    for k in range(2, 6):
        for name, table in seen.items():
            radius[name, k] = top(table, k)[0]
        for name, table in seen.items():
            near = neighbors(table)
            for v in range(n):
                legs = pendant_paths(near, v) if len(near[v]) >= 3 else []
                for x, y in product(legs, legs):
                    if x is not y and len(x) >= len(y):
                        target = shape(after_move(table, x, y))
                        moves += 1
                        need(target in seen and radius[target, k] <= radius[name, k] + 1e-10, 'moves, Lemma 10', n, k, table)
                        need(name != D or target == path, 'moves in D_n', n)
                        if target == D and k >= 3 and n >= k + 3:
                            strict_moves += 1
                            need(radius[target, k] < radius[name, k] - 1e-6, 'strict move, Lemma 10', n, k, table)
print('moves of a leaf to the end of another pendant path: %d, none makes the spectral radius larger; %d moves that lead to D_n are strict'
      % (moves, strict_moves), flush=True)

for k in range(3, 9):
    for d in range(3, 2 * k - 2):
        for n in range(d + 3, d + 6):
            i = max(2, d + 2 - k)
            first = standard(n, d, d // 2 + 1)
            second = dist_table([0] + list(range(d)) + [i - 1] * (n - d - 2) + [i])
            need(i + 1 <= min(d, k), 'the condition d >= 2k-2', k, d)
            near = lambda T: [[0 < x <= k for x in row] for row in T]
            need(near(first) == near(second) and shape(first) != shape(second), 'the condition d >= 2k-2', k, d, n)
            need(max(map(max, second)) == d, 'diameter', k, d, n)
print('the condition d >= 2k-2: other trees with the same k-th power, k = 3, ..., 8')
print('CONFIRMED')
