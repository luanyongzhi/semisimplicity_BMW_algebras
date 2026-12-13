"""Class-sum spectra on all ten H4 singleton coefficient modules, exactly over Z.

Run python verify_H4_singletons.py next to coxeter_roots.py.
Each conjugacy class is computed as an orbit under the four simple conjugations.
"""
from collections import Counter
from math import prod
from coxeter_roots import root_system


def compose(p, q):
    return bytes(p[i] for i in q)


def group_data():
    generators, roots = root_system([5, 3, 3])
    assert roots == 60
    identity = bytes(range(120))
    elements = [identity]
    sign = {identity: 1}
    for w in elements:
        for g in generators:
            v = compose(w, g)
            if v not in sign:
                elements.append(v)
                sign[v] = -sign[w]
            assert sign[v] == -sign[w]
    assert len(elements) == 14400
    classes, lookup = [], {}
    for w in elements:
        if w in lookup:
            continue
        orbit = [w]
        index = len(classes)
        lookup[w] = index
        for z in orbit:
            for g in generators:
                other = compose(g, compose(z, g))
                if other not in lookup:
                    lookup[other] = index
                    orbit.append(other)
                assert lookup[other] == index
        classes.append(orbit)
    assert len(classes) == 34
    reflections = classes[lookup[generators[0]]]
    assert len(reflections) == 60
    transition = [Counter(lookup[compose(s,row[0])] for s in reflections) for row in classes]
    return sign, lookup, reflections, transition


def character_rows(sign, lookup, reflections, width):
    reflection = {}
    for s in reflections:
        labels = [k for k in range(60) if s[2*k] == 2*k+1]
        assert len(labels) == 1
        reflection[labels[0]] = s
    # The five frames through the distinguished line are mutually orthogonal triples
    # in its perpendicular root system. The permutation of the five frames gives A5.
    frames = set()
    for i in range(60):
        perpendicular = {j for j in range(60) if reflection[i][2*j] == 2*j}
        assert len(perpendicular) == 15
        image_count = Counter(s[2*i]//2 for s in reflections)
        assert image_count[i] == 16
        assert all(image_count[j] == (0 if j in perpendicular else 1)
                   for j in range(60) if j != i)
        if i == 0:
            for j in perpendicular:
                triple = tuple(sorted(k for k in perpendicular if k == j or
                                      reflection[j][2*k] == 2*k))
                assert len(triple) == 3
                frames.add(triple)
    frames = sorted(frames)
    assert len(frames) == 5
    rows = {(eps,d):[0]*width for eps in (1,-1) for d in (1,3,4,5)}
    # The 3 row is the sum of both 3-dimensional characters.
    table = {5:(1,6,4,5),1:(1,-2,0,1),2:(1,0,1,-1),0:(1,1,-1,0)}
    image = set()
    for w, det in sign.items():
        if w[0]//2:
            continue
        perm = tuple(frames.index(tuple(sorted(w[2*j]//2 for j in f))) for f in frames)
        assert sum(perm[i]>perm[j] for i in range(5) for j in range(i+1,5)) % 2 == 0
        orientation = det * (1 if w[0] == 0 else -1)
        image.add((perm,orientation))
        fixed = sum(i==j for i,j in enumerate(perm))
        if w in reflections and w[0] == 0:
            assert fixed == 1 and orientation == -1
        for d, value in zip((1,3,4,5), table[fixed]):
            rows[(1,d)][lookup[w]] += value
            rows[(-1,d)][lookup[w]] += orientation*value
    assert len(image) == 120 and sum(rows[1,1]) == 240
    return rows


def main():
    sign, lookup, reflections, transition = group_data()
    rows = character_rows(sign,lookup,reflections,len(transition))
    powers = [[1]+[0]*(len(transition)-1)]
    # Every central eigenvalue is integral: a rational algebraic integer,
    # 60 times the trace ratio at an involution. Its absolute value is <=60.
    for _ in range(120):
        last = powers[-1]
        powers.append([sum(m*last[j] for j,m in row.items()) for row in transition])
    # Lagrange projectors in the class sum, formed by exact polynomial division.
    poly = [1]
    for z in range(-60,61):
        poly = [a-z*b for a,b in zip([0]+poly, poly+[0])]
    spectra = {k:Counter() for k in rows}
    for z in range(-60,61):
        coeff = [1]
        for a in reversed(poly[1:-1]):
            coeff.append(a+z*coeff[-1])
        assert coeff[-1]*z == -poly[0]
        coeff.reverse()
        denom = prod(z-j for j in range(-60,61) if j!=z)
        vector = [sum(c*p[i] for c,p in zip(coeff,powers)) for i in range(len(transition))]
        for key, row in rows.items():
            num = 60*sum(u*b for u,b in zip(vector,row))
            if key[1]==3:
                # The conjugate irreducibles have identical rational-integral spectra.
                assert num%2 == 0
                num //= 2
            mult, rem = divmod(num,denom)
            assert rem==0 and mult>=0
            if mult:
                eps, dim = key
                central = eps*{1:15,3:-5,4:0,5:3}[dim]
                spectra[key][1+central-z] = mult
    for key, spec in spectra.items():
        assert sum(spec.values()) == 60*key[1]
        print(key,dict(sorted(spec.items())))
    # The regular multiplicities alone do not fix the individual table rows.
    expected = {
        (1,1): {-44:1,-4:18,1:16,4:25},
        (1,3): {-4:130,8:25,11:16,16:9},
        (1,4): {-14:16,-11:25,1:174,13:25},
        (1,5): {-16:18,-11:16,-8:50,4:216},
        (-1,1): {-4:36,1:16,16:8},
        (-1,3): {-24:4,-9:16,-4:72,6:88},
        (-1,4): {-14:16,-9:36,1:152,11:36},
        (-1,5): {-12:36,-2:176,8:72,13:16},
    }
    assert {k:dict(m) for k,m in spectra.items()} == expected
    print("All eight displayed spectra, including the two conjugate pairs, verified.")
    extra = set().union(*(spec for (eps,_),spec in spectra.items() if eps==-1))
    folded = set().union(*(spec for (eps,_),spec in spectra.items() if eps==1))
    assert folded == {-44,-16,-14,-11,-8,-4,1,4,8,11,13,16}
    assert extra-folded == {-24,-12,-9,-2,6}
    print("Additional singleton parameters:",sorted(extra-folded))
    # Multiplicities for the scalar determinant of the regular coefficient action.
    weights = Counter()
    for (_,dim), row in spectra.items():
        for t, mult in row.items():
            weights[t] += dim*(2 if dim==3 else 1)*mult
    assert dict(weights)=={1:1336, 4:1105, 6:528, 8:510, 11:240, 13:180, 16:62, -44:1, -4:1266, -14:128, -11:180, -16:90, -8:250, -24:24, -9:240, -12:180, -2:880}
    assert sum(weights.values()) == 60*120
    assert all(weights[d]==weights[2-d] for d in weights if d%2)
    print("Regular singleton determinant exponents:",dict(sorted(weights.items())))


if __name__ == "__main__":
    main()

