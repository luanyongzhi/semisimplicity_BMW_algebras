"""Exact Diamond-lemma certificate for the odd-edge H3 presentation.

Use Python 3.9+ without -O. Nodes 0,1,2 have labels 5,3 on successive
edges. Letters 0,1,2 denote X_i and letters 3,4,5 denote E_i. Parameters
are l,m with tau = 1 + (l - l^(-1))/m. The coefficient dictionaries are
integer Laurent polynomials in the two *independent* parameters l and m.
No prime reductions or numerical substitutions occur.

We impose the positive AND inverse odd contractions (Chen, Def. 2.1 on
each edge). To start completion we use the equivalent rank-two relations
given in the accompanying proof. The final basis is also checked against
both sets of defining relations. A second run adjoins E_0 E_2 = 0.
"""

from functools import lru_cache
from heapq import heappush, heappop
from itertools import product

if not __debug__:
    raise RuntimeError("This proof requires enabled assertions")

ONE = {(0, 0): 1}
ELL = {(1, 0): 1}
INV_ELL = {(-1, 0): 1}
M = {(0, 1): 1}
TAU = {(0, 0): 1, (1, -1): 1, (-1, -1): -1}
EDGES = [(0, 1, 5), (1, 2, 3)]


def add(p, q):
    if not p:
        return q
    if not q:
        return p
    result = p.copy()
    for degree, coefficient in q.items():
        value = result.get(degree, 0) + coefficient
        if value:
            result[degree] = value
        else:
            result.pop(degree, None)
    return result


def mul(p, q):
    if p == ONE:
        return q
    if q == ONE:
        return p
    result = {}
    for (a, b), c in p.items():
        for (i, j), d in q.items():
            degree = (a+i, b+j)
            value = result.get(degree, 0) + c*d
            if value:
                result[degree] = value
            else:
                result.pop(degree, None)
    return result


def neg(p):
    return {a: -c for a, c in p.items()}


def unit_inverse(p):
    assert len(p) == 1
    (a, b), c = next(iter(p.items()))
    assert abs(c) == 1
    return {(-a, -b): c}


def regular_at_brauer(p):
    # At m^{-k} the Laurent coefficient must be divisible by (l-l^{-1})^k.
    # This suffices for membership in Z[l^{+-1},m,tau] on the surface.
    slices = {}
    for (a,b), c in p.items():
        if b < 0:
            slices.setdefault(b, {})[a] = c
    for b, row in slices.items():
        for _ in range(-b):
            quotient = {}
            if not row:
                break
            low = min(row)
            while row and max(row) > low+1:
                top = max(row)
                coeff = row.pop(top)
                quotient[top-1] = coeff
                row[top-2] = row.get(top-2,0) + coeff
                if not row[top-2]:
                    del row[top-2]
            if row:
                return False
            row = quotient
    return True


def merge(p, w, coeff):
    value = add(p.get(w, {}), coeff)
    if value:
        p[w] = value
    else:
        p.pop(w, None)


def order(word):
    return len(word), sum(a < 3 for a in word), word


def find(word):
    for length in lengths:
        if length > len(word):
            break
        for pos in range(len(word)-length+1):
            lhs = word[pos:pos+length]
            if lhs in rules:
                return pos, lhs
    return None


@lru_cache(maxsize=30000)
def normalize(word):
    match = find(word)
    if match is None:
        return {word: ONE}
    pos, lhs = match
    out = {}
    for replacement, c in rules[lhs].items():
        smaller = word[:pos] + replacement + word[pos+len(lhs):]
        for w, a in normalize(smaller).items():
            merge(out, w, mul(c, a))
    return out


def reduce_sum(p):
    result = {}
    for word, coeff in p.items():
        for w, c in normalize(word).items():
            merge(result, w, mul(c, coeff))
    return result


def schedule_overlap(x, y, k):
    word = x + y[k:]
    heappush(queue, (len(word), word, x, y, k))


def insert(lhs, rhs):
    assert lhs not in rules
    assert all(order(word) < order(lhs) for word in rhs)
    if len(lhs) not in lengths:
        lengths.append(len(lhs))
        lengths.sort()
    normalize.cache_clear()
    rules[lhs] = rhs
    for other in rules:
        for x, y in ((other, lhs), (lhs, other)):
            for k in range(1, min(len(x), len(y))):
                if x[-k:] == y[:k]:
                    schedule_overlap(x,y,k)
            if len(y) < len(x):
                for pos in range(len(x)-len(y)+1):
                    if x[pos:pos+len(y)] == y:
                        heappush(queue, (len(x), x, x, y, -pos-1))


def difference(word, x, y, k):
    # Negative k is an inclusion. Positive k is the overlap length.
    if k < 0:
        pos = -k-1
        out = rules[x].copy()
        for w, c in rules[y].items():
            merge(out, word[:pos]+w+word[pos+len(y):], neg(c))
        return out
    out = {w+y[k:]: c for w,c in rules[x].items()}
    for w,c in rules[y].items():
        merge(out, x[:-k]+w, neg(c))
    return out


def seed(quotient):
    for i in range(3):
        e = 3+i
        insert((i,i), {():ONE, (i,):neg(M), (e,):mul(M,ELL)})
        insert((i,e), {(e,):ELL})
        insert((e,i), {(e,):ELL})
        insert((e,e), {(e,):TAU})
    for x, y in product((2,5),(0,3)):
        insert((max(x,y),min(x,y)), {(min(x,y),max(x,y)):ONE})
    for i, j, d in EDGES:
        n = d//2
        insert((j,i)*n+(j,), {(i,j)*n+(i,):ONE})
        for a,b in ((i,j),(j,i)):
            e,f = 3+a,3+b
            for h in range(n):
                insert((e,)+(b,a)*h+(b,e), {(e,):INV_ELL})
            insert((e,f,e), {(e,):ONE})
            insert((a,b)*n+(e,), {(f,e):ONE})
            insert((e,)+(b,a)*n, {(e,f):ONE})
    if quotient:
        insert((3,5), {})


def complete(quotient):
    global rules, lengths, queue
    rules, lengths, queue = {}, [], []
    normalize.cache_clear()
    seed(quotient)
    # Degree 11 is merely a search cutoff. We check all overlaps without
    # a cutoff after the monic candidates have been generated.
    while queue:
        degree, word, x, y, k = heappop(queue)
        if degree > 11:
            break
        relation = reduce_sum(difference(word,x,y,k))
        if relation:
            lhs = max(relation, key=order)
            scale = neg(unit_inverse(relation.pop(lhs)))
            insert(lhs, {w:mul(c,scale) for w,c in relation.items()})
    generated = rules.copy()
    minimal = {}
    for lhs, rhs in generated.items():
        if all(lhs[i:j] not in generated
               for i in range(len(lhs)) for j in range(i+1,len(lhs)+1)
               if j-i < len(lhs)):
            minimal[lhs] = reduce_sum(rhs)
    rules = minimal
    normalize.cache_clear()
    for lhs, rhs in rules.items():
        assert all(order(w) < order(lhs) and not find(w) for w in rhs)
        assert all(regular_at_brauer(c) for c in rhs.values())
    # Verify that elimination of redundant rules has lost no relation.
    for lhs, rhs in generated.items():
        assert normalize(lhs) == reduce_sum(rhs)
    print("Rules before/after minimization:", len(generated), len(rules),flush=True)


def verify_overlaps():
    global queue
    queue = []
    for x in rules:
        for y in rules:
            assert x == y or all(x[i:i+len(y)] != y for i in range(len(x)-len(y)+1))
            for k in range(1, min(len(x),len(y))):
                if x[-k:] == y[:k]:
                    schedule_overlap(x,y,k)
    count = len(queue)
    while queue:
        _, word, x, y, k = heappop(queue)
        assert not reduce_sum(difference(word,x,y,k)), (word,x,y,k)
    assert (len(rules), count) in ((157, 5725), (148, 5109))
    print("All proper critical overlaps verified:",count,flush=True)


def inverse_action(i, v):
    out = {}
    for word, c in v.items():
        merge(out, (i,)+word, c)
        merge(out, word, mul(c,M))
        merge(out, (i+3,)+word, neg(mul(c,M)))
    return reduce_sum(out)


def left(word, v):
    return reduce_sum({word+w:c for w,c in v.items()})


def verify_original():
    # Local quadratics and same-node relations imply the skein and the
    # stated inverse because m(tau-1) = l-l^{-1}. Check also the two
    # transports and every inverse odd contraction in the final system.
    for i, j, d in EDGES:
        n = d//2
        for a,b in ((i,j),(j,i)):
            e,f = 3+a, 3+b
            assert normalize((a,b)*n+(e,)) == normalize((f,)+(a,b)*n)
            assert normalize((e,)+(b,a)*n) == normalize((b,a)*n+(f,))
            for t in range(n):
                v = {(e,):ONE}
                for k in range(2*t+1):
                    v = inverse_action(a if k%2 else b, v)
                assert left((e,),v) == {(e,):ELL}


def standard_words():
    basis = [()]
    frontier = [()]
    degrees = [1]
    while frontier:
        frontier = [word+(a,) for word in frontier for a in range(6)
                    if not find(word+(a,))]
        if frontier:
            basis.extend(frontier)
            degrees.append(len(frontier))
        assert len(degrees) <= 16
    print("Word counts by degree:",degrees,"total",len(basis),flush=True)
    return basis

def verify_layers(basis, quotient):
    e, q = (3,), (3,5)
    x = (2,)
    u = (1,2,0,1,0,1)

    def apply_y(v):
        v = left((0,)+u, v)
        for i in u:
            v = inverse_action(i,v)
        return v

    identity = {e:ONE}
    xe = left(x, identity)
    ye = apply_y(identity)
    xye = left(x, ye)
    assert xye == apply_y(xe)
    q_normal = normalize(q)
    for generator, square in [(xe, left(x,xe)),(ye, apply_y(ye))]:
        expected = identity.copy()
        for w,c in generator.items():
            merge(expected,w,neg(mul(M,c)))
        for w,c in q_normal.items():
            merge(expected,w,mul(mul(M,ELL),c))
        assert expected == square
    corner_basis = [identity, xe, ye]
    if not quotient:
        corner_basis.append(q_normal)
    corner_basis.append(xye)
    support = set()
    for vec in corner_basis:
        new = set(vec)-support
        assert len(new) == 1
        unit_inverse(vec[next(iter(new))])
        support.update(new)
    right = {a for w in basis for a in normalize(w+e)}
    corner = {a for w in basis for a in normalize(e+w+e)}
    assert corner == support
    assert len(right) == (60 if quotient else 65)
    print("Support sizes of A E0 and E0 A E0:",len(right),len(corner),flush=True)
    if quotient:
        assert not q_normal
        return

    # The alternating representatives ending X1 span the bottom column
    # with a unitriangular change of coordinates on five standard words.
    words = [tuple((t-j)%2 for j in range(t)) for t in range(5)]
    q_support = {a for w in basis for a in normalize(w+q)}
    support = set()
    for t in (0,1,2,4,3):
        vec = normalize(words[t]+q)
        new = set(vec)-support
        assert len(new)==1
        unit_inverse(vec[next(iter(new))])
        support.update(new)
    assert q_support == support
    values = [mul(TAU,TAU),mul(TAU,INV_ELL),TAU,mul(TAU,INV_ELL),TAU]
    for word, scalar in zip(words, values):
        assert normalize(q+word+q) == {q:scalar}
    print("Bottom column support and contractions verified:",len(support),flush=True)


if __name__ == "__main__":
    for quotient, size in [(False,1045),(True,1020)]:
        print("E0 E2 = 0 imposed:", quotient,flush=True)
        complete(quotient)
        verify_original()
        basis = standard_words()
        assert len(basis) == size
        verify_layers(basis, quotient)
        verify_overlaps()
    print("All symbolic checks passed.")
