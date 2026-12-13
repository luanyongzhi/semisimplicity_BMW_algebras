"""Coxeter-word certificate for the quantum H4 single-cup column.

Pure Python 3.10+. Keep assertions enabled. No specialization or linear algebra
is involved. Flags for pair and triple reductions are computed for every
Coxeter element, using all right and left descents.
"""
from collections import Counter
from coxeter_roots import group, root_system

if not __debug__:
    raise RuntimeError("Enable Python assertions")

edges = [5, 3, 3]
gens, nroots = root_system(edges)
table, length, N = group(edges)
assert N == nroots == 60 and len(table) == 14400
W = range(len(table))
S = range(4)


def act(w, word):
    for i in word:
        w = table[w][i][0]
    return w


def alt(d, i, j):
    return tuple(i if t % 2 == 0 else j for t in range(d))


# For each w choose a reduced word. Use the generating permutations
# to evaluate the action on root lines independently of the descent tests.
words = [()]
image = [list(range(N))]
for w in range(1, len(table)):
    i = next(i for i in S if length[act(w, (i,))] < length[w])
    u = act(w, (i,))
    words.append(words[u] + (i,))
    image.append([image[u][gens[i][2*b]//2] for b in range(N)])
    assert len(words[w]) == length[w]
inverses = [act(0, word[::-1]) for word in words]
assert all(inverses[inverses[w]] == w for w in W)


def right_moves(w, i):
    # None means direct shortening. Otherwise return equally long neighbors.
    ties = []
    n = length[w]
    for k in S:
        if length[act(w, (k,))] >= n:
            continue
        if abs(i-k) != 1:
            return None
        h = edges[min(i, k)]//2
        if length[act(w, alt(h+1, k, i))] == n-h-1:
            return None
        if length[act(w, alt(h, k, i))] == n-h:
            v = act(w, alt(2*h, k, i))
            assert length[v] <= n
            assert image[v][k] == image[w][i]
            if length[v] < n:
                return None
            ties.append((v, k))
    return ties


def components(moves):
    # Follow directed implications to mark every state which can shorten.
    marked = {key for key, values in moves.items() if values is None}
    active = set(moves) - marked
    passes = [len(active)]
    while True:
        new = {key for key in active
               if any(target in marked for target in moves[key])}
        if not new:
            break
        marked.update(new)
        active.difference_update(new)
        passes.append(len(active))
    print("Unmarked states by pass:", passes)
    if moves is pairs:
        assert passes == [1552, 382, 218, 182]
    else:
        assert passes == [347, 35, 15, 9, 5, 3, 2]
    # On the surviving graph prove bidirectionality, then take components.
    seen, parts = set(), []
    for a in sorted(active):
        if a in seen:
            continue
        orbit = [a]
        seen.add(a)
        for key in orbit:
            for target in moves[key]:
                assert target in active and key in moves[target]
                if target not in seen:
                    seen.add(target)
                    orbit.append(target)
        parts.append(orbit)
    assert seen == active
    return parts


pairs = {(w, i): right_moves(w, i) for w in W for i in S}


def triple_moves(j, w, i):
    if w == 0:
        return None
    right = pairs[w, i]
    left = pairs[inverses[w], j]
    if right is None or left is None:
        return None
    return ([(j, v, k) for v, k in right]
            + [(k, inverses[v], i) for v, k in left])


triples = {(j, w, i): triple_moves(j, w, i) for j in S for w in W for i in S}
print("Triple states:", len(triples))
exceptional = components(triples)
assert all(len(part) == 1 for part in exceptional)
labels = {(j, words[w], i) for part in exceptional for j, w, i in part}
assert labels == {(0, (1,), 0), (1, (0,), 1)}
print("Remaining contractions:", sorted(labels))

print("Pair states:", len(pairs))
columns = components(pairs)
sizes = Counter(map(len, columns))
assert sizes == {1:8, 2:8, 3:18, 4:26}
print("Component sizes and their counts:", dict(sorted(sizes.items())))
by_root = {}
for part in columns:
    beta = image[part[0][0]][part[0][1]]
    assert beta not in by_root
    assert all(image[w][i] == beta for w, i in part)
    by_root[beta] = min(part, key=lambda pair:(words[pair[0]],pair[1]))
assert set(by_root) == set(range(N))
assert all(length[by_root[image[w][i]][0]] <= length[w] for w in W for i in S)
print("Representative length counts:",
      dict(sorted(Counter(length[w] for w, i in by_root.values()).items())))
print("All 60 root lines attained with minimal lengths. PASS")
