"""Signed roots, right multiplication and Coxeter lengths for H3 and H4.

A positive root has an even label 2*i, its negative has 2*i+1.
In H the coefficients in the simple-root basis are in Z[phi], phi^2=phi+1.
No numerical root comparisons are used.
"""
from collections import deque
from math import isqrt


def is_positive(root):
    for a, b in root:
        if a or b:
            # Sign of 2a + b + b sqrt(5), using the floor for a noninteger term.
            integer_part = 2*a+b
            if b:
                floor_term = isqrt(5*b*b)
                integer_part += floor_term if b > 0 else -floor_term-1
                return integer_part >= 0
            return a > 0
    raise ValueError("zero root")


def root_system(edges):
    assert set(edges) <= {3, 5}
    n = len(edges)+1
    simple = [tuple((int(i == j), 0) for i in range(n)) for j in range(n)]

    def reflect(i, root):
        a, b = root[i]
        a, b = -a, -b
        for j in (i-1, i+1):
            if not 0 <= j < n:
                continue
            u, v = root[j]
            label = edges[min(i, j)]
            if label == 5:
                u, v = v, u+v
            a, b = a+u, b+v
        return root[:i] + ((a, b),) + root[i+1:]

    roots = []
    index = {}
    queue = deque(simple)
    while queue:
        root = queue.popleft()
        if root in index:
            continue
        negative = tuple((-a, -b) for a, b in root)
        if not is_positive(root):
            root, negative = negative, root
        index[root], index[negative] = len(roots), len(roots)+1
        roots.extend([root, negative])
        queue.extend(reflect(i, root) for i in range(n))
    generators = [bytes(index[reflect(i, r)] for r in roots) for i in range(n)]
    return generators, len(roots)//2


def group(edges):
    generators, N = root_system(edges)
    identity = bytes(range(2*N))
    perms = [identity]
    index = {identity: 0}
    transitions, lengths = [], [0]
    for pos, perm in enumerate(perms):
        row = []
        for i, gen in enumerate(generators):
            adjacent = bytes(perm[r] for r in gen)
            if adjacent not in index:
                index[adjacent] = len(perms)
                perms.append(adjacent)
                lengths.append(lengths[pos]+1)
            p = index[adjacent]
            assert lengths[p] == lengths[pos]+(1 if perm[2*i] % 2 == 0 else -1)
            row.append((p, 1 << (perm[2*i]//2)))
        transitions.append(row)
    assert max(lengths) == N
    return transitions, lengths, N
