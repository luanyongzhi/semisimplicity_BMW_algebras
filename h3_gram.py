"""Symbolic H3 singleton Gram determinants, with a Laurent unit basis check.

Run next to h3_diamond.py with sage -python h3_gram.py. Here m = v-v^{-1}
and X_i E_i = l E_i in Chen's convention. The basis and contraction
identities are over Z[l^{+-1},m^{+-1}]. The final four identities are
checked over Q[v,l] after multiplying by the displayed denominators.
"""

from collections import deque
from itertools import permutations
import h3_diamond as hd


def compose(a, b):
    return tuple(a[b[i]] for i in range(5))


def permutation_order(a):
    p = a
    for i in range(1, 11):
        if p == tuple(range(5)):
            return i
        p = compose(p, a)
    raise ArithmeticError("Unexpected permutation")


def transporter_words():
    # Only the word list is needed. Generate it by a breadth first search
    # on the double transpositions in A5, the 15 unoriented root lines.
    identity = tuple(range(5))
    reflections = [a for a in permutations(identity)
                   if permutation_order(a) == 2
                   and sum(i == x for i, x in enumerate(a)) == 1]
    a,b,c = next((a,b,c) for a in reflections for b in reflections for c in reflections
                 if permutation_order(compose(a,b)) == 5
                 and permutation_order(compose(b,c)) == 3
                 and permutation_order(compose(a,c)) == 2)
    words = {a: ()}
    waiting = deque([a])
    while waiting:
        root = waiting.popleft()
        for i, t in enumerate([a,b,c]):
            image = compose(t, compose(root,t))
            if image not in words:
                words[image] = (i,) + words[root]
                waiting.append(image)
    assert len(words) == 15
    return list(words.values())


def corner_basis():
    hd.complete(True)
    e = (3,)
    x = (2,)
    u = (1,2,0,1,0,1)
    identity = {e:hd.ONE}
    xe = hd.left(x, identity)
    ye = hd.left((0,)+u, identity)
    for i in u:
        ye = hd.inverse_action(i,ye)
    xye = hd.left(x,ye)
    expected = [identity, {(2,3):hd.ONE}, {(3,4,0,5,4,3):hd.ONE},
                {(3,4,0,5,4,3):hd.neg(hd.M), (3,1,0,5,4,3):hd.ONE}]
    assert [identity,xe,ye,xye] == expected
    for row in expected:
        assert hd.reduce_sum({w[::-1]:c for w,c in row.items()}) == row
    return expected


def unit_pivots(vectors):
    # Greedy elimination never divides by a coefficient other than
    # +/- l^a m^b. Save the pivot positions as the standard coordinates.
    positions = set()
    while vectors:
        chosen = None
        for i, row in enumerate(vectors):
            for a, c in row.items():
                if len(c) == 1 and abs(next(iter(c.values()))) == 1:
                    if chosen is None or len(row) < chosen[0]:
                        chosen = (len(row),i,a,c)
        assert chosen is not None
        _, i, a, c = chosen
        pivot_row = vectors.pop(i)
        inverse = hd.unit_inverse(c)
        pivot_row = {k:hd.mul(v,inverse) for k,v in pivot_row.items()}
        positions.add(a)
        for row in vectors:
            if a in row:
                scale = hd.neg(row[a])
                for k, v in pivot_row.items():
                    hd.merge(row,k,hd.mul(v,scale))
    return positions


def gram_entries(words):
    keys = [(3,), (2,3), (3,4,0,5,4,3), (3,1,0,5,4,3)]
    table = []
    for w in words:
        row = []
        for u in words:
            product = hd.normalize((3,)+w[::-1]+u+(3,))
            assert set(product).issubset(keys)
            coeff = [product.get(i,{}) for i in keys]
            # (3,1,0,5,4,3) = XY E_0 + m Y E_0.
            coeff[2] = hd.add(coeff[2],hd.mul(hd.M,coeff[3]))
            row.append(coeff)
        table.append(row)
    assert all(table[i][j] == table[j][i] for i in range(15) for j in range(15))
    return table


def determinants(data):
    from sage.all import PolynomialRing, QQ, matrix
    P = PolynomialRing(QQ, names=("v", "l"))
    v, l = P.gens()
    K = P.fraction_field()
    m = v - 1/v
    plus = (v*l-1)**10 * (l-v**2)**4 * (l+v**2)**4 * (v**3*l+1)**6 * (l+v**5)**5 * (v**13*l-1)
    mixed = (l-1)**4 * (l+1)**4 * (v**3*l+1)**5 * (l-v**3)**5 * (v**5*l-1)**6 * (l+v**5)**6
    minus = (v**2*l-1)**4 * (v**2*l+1)**4 * (l+v)**10 * (l-v**3)**6 * (v**5*l-1)**5 * (l+v**13)
    cases = [(1/v, 1/v, plus), (1/v, -v, mixed), (-v, 1/v, mixed), (-v, -v, minus)]
    determinants = []
    for x, y, expected in cases:
        weights = (1, x, y, x*y)

        def entry(p):
            return K(sum(w*c*l**i*m**j for w, s in zip(weights, p) for (i, j), c in s.items()))

        G = matrix(K, [[entry(p) for p in row] for row in data])
        # Clear all denominators before computing the 15 by 15 determinant.
        shift = P.one()
        for value in G.list():
            shift = shift.lcm(value.denominator())
        D = (shift * G).change_ring(P).det()
        determinant = K(D) / shift**15
        determinants.append(determinant)
        power = 26 if x == y else 30
        assert v**power * (l*(v**2-1))**15 * determinant == expected
        print("Verified scaled determinant for", x, y, "with v-power", power, flush=True)
    assert determinants[1] == determinants[2]


if __name__ == '__main__':
    words = transporter_words()
    basis = corner_basis()
    rows = [hd.left(w,col) for w in words for col in basis]
    coordinates = {k for row in rows for k in row}
    assert len(coordinates) == 60
    assert unit_pivots(rows) == coordinates
    print('All 60 column pivots are Laurent units.')
    determinants(gram_entries(words))
    print('All four exact polynomial identities passed.')
