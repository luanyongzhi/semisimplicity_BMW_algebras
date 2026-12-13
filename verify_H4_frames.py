"""Exact classical H4 frame and simple-generator calculations. Python 3.10+."""
from verify_H4_singletons import group_data, compose
from coxeter_roots import root_system
from itertools import combinations

sgn, _, refs, _ = group_data()
s = {next(i for i in range(60) if p[2*i] == 2*i+1): p for p in refs}
idW = bytes(range(120))
simple, _ = root_system([5,3,3])
assert simple == [s[i] for i in range(4)]
def act(w, f):
    return tuple(sorted(w[2*i]//2 for i in f))

orth = {i:{j for j in s if s[i][2*j] == 2*j} for i in s}
frames = sorted({tuple(sorted([i,j]+list(orth[i]&orth[j]))) for i in s for j in orth[i]})
assert len(frames) == 75
assert all(len(f) == 4 and all(i in orth[j] for i,j in combinations(f,2)) for f in frames)
assert len({act(w, frames[0]) for w in sgn}) == 75
transport = {(w[2*i]//2,i):w for i in s for w in refs if w[2*i]//2 != i}
assert len(transport) == 60*44

# Groupoid of elementary conjugacies from the first simple line.
edges = {i:[] for i in range(4)}
for i in edges:
    for j in edges:
        if abs(i-j) != 1:
            edges[i].append((i,s[j]))
        else:
            c = compose(s[i],s[j])
            edges[i].append((j,compose(c,c) if min(i,j)==0 else c))
walk = [(0,idW)]
seen = set(walk)
for i,w in walk:
    for j,h in edges[i]:
        u = compose(h,w)
        assert u[0]//2 == j
        if (j,u) not in seen:
            walk.append((j,u))
            seen.add((j,u))
assert len(walk) == 960 and all(sum(i==j for i,w in walk)==240 for j in edges)
pairs = set()
for i,j in [(0,2),(1,2),(0,1),(0,s[1][0]//2)]:
    orbit = {act(w,(i,j)) for w in sgn}
    assert not pairs.intersection(orbit)
    assert len(orbit) == {(0, 2): 450, (1, 2): 600, (0, 1): 360,
                          (0, s[1][0]//2): 360}[i, j]
    pairs.update(orbit)
    print("Unordered pair orbit", (i,j), len(orbit))
assert len(pairs) == 1770
print("Elementary conjugacies:",len(walk))

a,b = 0,min(orth[0])
gens = [s[a],s[b]]+[compose(transport[z,b],transport[z,a]) for z in s
                     if (z,a) in transport and (z,b) in transport]
stab = [idW]
seen = set(stab)
for g in stab:
    for h in gens:
        gh = compose(g,h)
        if gh not in seen:
            seen.add(gh)
            stab.append(gh)
F = next(f for f in frames if a in f and b in f)
assert len(stab)==192 and all(act(w,F)==F for w in stab)
assert len({act(w,(a,b)) for w in stab}) == 6
print("Pair cup stabilizer:",len(stab), "frame orbit:",len(frames))
# A column is represented by its t-exponent and target frame.
post = {}
for i in s:
    for f in frames:
        if i in f:
            post[i,f] = (1,f)
        else:
            other = {act(transport[i,j],f) for j in f if (i,j) in transport}
            assert len(other)==1
            target = other.pop()
            assert target in frames and i in target
            post[i,f] = (0,target)
def double(i,j,f):
    k,g = post[j,f]
    l,h = post[i,g]
    return (k+l,h)

for i in s:
    for f in frames:
        k,g = post[i,f]
        assert act(s[i],g)==g and post[i,act(s[i],f)]==(k,g)
        assert double(i,i,f)==(k+1,g)
        for w in simple:
            assert post[w[2*i]//2,act(w,f)]==(k,act(w,g))
        for j in s:
            if i==j:
                continue
            if j in orth[i]:
                assert double(i,j,f)==double(j,i,f)
            else:
                l,h = post[j,f]
                assert double(i,j,f)==(l,act(transport[i,j],h))
graph = []
for F in frames:
    row = []
    for f in frames:
        outcomes = {double(i,j,f) for i,j in combinations(F,2)}
        assert len(outcomes)==1
        k,g = outcomes.pop()
        assert g==F and (k==2)==(F==f)
        row.append(int(k==1))
    graph.append(row)
assert all(sum(row)==18 for row in graph)
assert all(graph[i][j]==graph[j][i] for i in range(75) for j in range(75))
# Verify the square-free annihilator and projector traces.
spectra = {}
for root in (-5,-2,3,18):
    mat = [[int(i==j) for j in range(75)] for i in range(75)]
    denom = 1
    def step(mat,z):
        return [[sum(mat[k][j] for k in range(75) if graph[i][k])-z*mat[i][j]
                 for j in range(75)] for i in range(75)]
    for z in (-5,-2,3,18):
        if z != root:
            mat = step(mat,z)
            denom *= root-z
    assert not any(any(row) for row in step(mat,root))
    num = sum(mat[i][i] for i in range(75))
    assert num%denom==0
    spectra[root] = num//denom
assert spectra == {-5:25,-2:8,3:41,18:1}
print("Frame graph spectrum:",spectra)
print("All frame and transport identities passed, including t=0.")
