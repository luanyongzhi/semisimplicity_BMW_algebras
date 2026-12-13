"""Monic closure of the H4 frame column A Q over Z[l^±1,m^±1].

Run python verify_H4_frame_column.py next to h3_diamond.py (Python 3.10+).
Letters 0..3 denote X_i and 4..7 denote E_i, Q=E_0 E_2 being implicit
on the right. Each rule is an identity w Q = sum_z coefficient_z z Q
in the actual algebra. A prefix may be prepended to such an identity.
No confluence or freeness of H4 is assumed. A closed list of 75 suffix-
normal words proves a spanning bound, independently of an identity
skipped on account of a non-unit pivot or a search cutoff.
"""
import h3_diamond as h
from itertools import product
from functools import lru_cache
from h3_diamond import ONE,M,TAU,ELL,INV_ELL,neg,add,mul,merge,unit_inverse
from collections import Counter

if not __debug__:
    raise RuntimeError("This certificate requires enabled assertions.")


def seed_relations(relations):
    # Every identity here follows from one of the odd dihedral presentations.
    # At d=3 we additionally use b e f = a^{-1} f (and its reversal),
    # which follows from e f = b^{-1} a^{-1} f.

    def emit(lhs, rhs):
        relations.append({lhs:ONE, **{w:neg(c) for w,c in rhs.items()}})
    for i in range(4):
        e = 4+i
        emit((i,i), {():ONE, (i,):neg(M), (e,):mul(M,ELL)})
        emit((i,e), {(e,):ELL})
        emit((e,i), {(e,):ELL})
        emit((e,e), {(e,):TAU})
    for i in range(4):
        for j in range(i+2,4):
            for x, y in product((i,i+4),(j,j+4)):
                emit((y,x),{(x,y):ONE})
    for i, j, d in [(0,1,5),(1,2,3),(2,3,3)]:
        n = d//2
        emit((j,i)*n+(j,), {(i,j)*n+(i,):ONE})
        for a,b in ((i,j),(j,i)):
            e,f = 4+a,4+b
            for k in range(n):
                emit((e,)+(b,a)*k+(b,e), {(e,):INV_ELL})
            emit((e,f,e), {(e,):ONE})
            emit((a,b)*n+(e,), {(f,e):ONE})
            emit((e,)+(b,a)*n, {(e,f):ONE})
            if d == 3:
                emit((e,b,f),{(e,f):ELL})
                emit((b,e,f),{(a,f):ONE,(f,):M,(e,f):neg(M)})
                emit((f,e,b),{(f,a):ONE,(f,):M,(f,e):neg(M)})

def order(word):
    return len(word),sum(i < 4 for i in word),word

def h3rules():
    # The restricted H3 action on Q is calculated by the monic H3 rules
    # in h3_diamond.py. Only the validity of reductions is used. H3 cup
    # letters 3,4,5 become H4 letters 4,5,6.
    h.complete(False)
    q=(3,5)
    words=[(),(1,),(4,),(0,1),(0,4)]
    def new(v):return tuple(i+1 if i>=3 else i for i in v)
    out={}
    for z in words:
        for a in range(6):
            w=(a,)+z
            if w in words: continue
            ans=h.normalize(w+q)
            assert all(k[-2:]==q and k[:-2] in words for k in ans)
            out[new(w)]={new(k[:-2]):c for k,c in ans.items()}
    return out

rules=h3rules()
relations=[]
seed_relations(relations)
assert all(order(z)<order(w) for w,r in rules.items() for z in r)

@lru_cache(maxsize=500000)
def norm(w):
    for i in range(len(w)):
        r=rules.get(w[i:])
        if r is not None:
            rst={}
            for z,c in r.items():
                for x,b in norm(w[:i]+z).items():
                    merge(rst,x,mul(c,b))
            return rst
    return {w:ONE}

def reduce(v):
    rst={}
    for z,c in v.items():
        for x,b in norm(z).items():
            merge(rst,x,mul(c,b))
    return rst

def unit(p):return len(p)==1 and abs(next(iter(p.values())))==1
def impose(v):
    global miss
    r=reduce(v)
    if not r:return 0
    w=max(r,key=order)
    if not unit(r[w]):
        miss+=1
        return 0
    scale=neg(unit_inverse(r.pop(w)))
    assert w not in rules and all(order(z)<order(w) for z in r)
    rules[w]={z:mul(scale,c) for z,c in r.items()}
    norm.cache_clear()
    return 1

def words(maxlen):
    basis=[()]
    for w in basis:
        if len(w)==maxlen:break
        for j in range(8):
            if (j,)+w not in rules:basis.append((j,)+w)
    return basis

def run(stop=9):
    global miss
    for deg in range(2,stop):
        while True:
            cnt=0
            miss=0
            basis=words(deg-1)
            for w in basis:
                if norm(w)!={w:ONE}: continue
                for rel in relations:
                    if len(w)+max(map(len,rel))>deg:continue
                    cnt+=impose({k+w:c for k,c in rel.items()})
            for w in list(rules):
                # An old pivot with a reducible proper suffix can be removed.
                # Its identity can still furnish a new reduction.
                if any(w[i:] in rules for i in range(1,len(w))):
                    v=rules.pop(w)
                    norm.cache_clear()
                    cnt+=impose({**{z:neg(c) for z,c in v.items()},w:ONE})
            if cnt==0:
                assert len(rules) == (38, 81, 142, 178, 230, 330, 450, 464, 526)[deg-2]
                print("search degree",deg,"module rules",len(rules),"remaining nonunit leads",miss)
                break


def frame_basis():
    run(11)
    B=sorted(words(10),key=order)
    assert len(B)==75 and len(rules)==526
    assert [sum(len(w)==d for w in B) for d in range(11)]==[1,4,6,10,6,8,10,10,10,10,0]
    assert all(norm(w)=={w:ONE} for w in B)
    # This closure, and not the value of the search cutoff, proves spanning.
    for a in range(8):
        for w in B:
            v=norm((a,)+w)
            assert set(v).issubset(B)
            assert all(h.regular_at_brauer(c) for c in v.values())
            assert all(j >= (0 if a<4 else -1) for c in v.values() for i,j in c)
    print("75 normal words closed under all eight generators.")
    print("All actions regular at finite Brauer parameters.")
    print("X_i and m E_i actions regular at m=0 for fixed l.")
    return B


def frame_gram(B):
    rows=[]
    for a in B:
        row=[]
        for b in B:
            # The implicit terminal Q means this is Q rev(a) b Q.
            v=norm((4,6)+a[::-1]+b)
            assert set(v).issubset({()})
            p=v.get((),{})
            assert h.regular_at_brauer(p)
            assert all(j>=-2 and i<=2 for i,j in p)
            leading={i:c for (i,j),c in p.items() if j==-2}
            assert leading==({-2:1,0:-2,2:1} if a==b else {})
            row.append(p)
        rows.append(row)
    assert all(rows[i][j]==rows[j][i] for i in range(75) for j in range(75))
    print("All 5625 Gram compressions verified.")
    print("m^2 G modulo m equals (l-l^(-1))^2 I, max l-degree 2.")
    certify_frame(B, rows)
    return rows



def certify_frame(B, gram):
    """Check the resulting module over Z[l^±1,m^±1] without any suffix
    reductions after extracting the eight action tables. In particular
    the inverse contractions are checked in the original presentation.
    """
    generators = [{w: norm((a,)+w) for w in B} for a in range(8)]
    X, E = generators[:4], generators[4:]
    def on(T, v):
        result = {}
        for w, b in v.items():
            for z, c in T[w].items():
                merge(result, z, mul(b,c))
        return result

    def scaled(v, b):
        return {z:mul(c,b) for z,c in v.items() if c and b}

    def apply(operators, seq, v):
        for a in reversed(seq):
            v = on(operators[a], v)
        return v

    inv = []
    for i in range(4):
        data = {}
        for w in B:
            row = X[i][w].copy()
            merge(row,w,M)
            for z,b in E[i][w].items():
                merge(row,z,neg(mul(M,b)))
            data[w] = row
        inv.append(data)
    for w in B:
        unit = {w:ONE}
        assert apply(generators, w, {():ONE}) == unit
        for i in range(4):
            z = E[i][w]
            assert on(X[i], inv[i][w]) == on(inv[i], X[i][w]) == unit
            assert on(X[i],z) == on(E[i],X[i][w]) == scaled(z,ELL)
            assert on(E[i],z) == scaled(z,TAU)
            for j in range(4):
                if i == j:
                    continue
                if abs(i-j) > 1:
                    if i < j:
                        for A, D in product((X[i], E[i]), (X[j], E[j])):
                            assert on(A,D[w]) == on(D,A[w])
                    continue
                n = 2 if min(i,j) == 0 else 1
                if i < j:
                    assert apply(X,(i,j)*n+(i,),unit) == apply(X,(j,i)*n+(j,),unit)
                for k in range(n):
                    alt = (j,i)*k+(j,)
                    assert on(E[i],apply(X,alt,z)) == scaled(z,INV_ELL)
                    assert on(E[i],apply(inv,alt,z)) == scaled(z,ELL)
    # The action of Q sends each column to the initial line. Verify the
    # Gram entries again by applying one generator at a time, including Q.
    for i, w in enumerate(B):
        for j, u in enumerate(B):
            ans = apply(generators,(4,6)+w[::-1],{u:ONE})
            assert ans == scaled({():ONE},gram[i][j])
    print("All frame relations, both inverse orientations and direct Gram products passed.")


if __name__=='__main__':
    frame_gram(frame_basis())

