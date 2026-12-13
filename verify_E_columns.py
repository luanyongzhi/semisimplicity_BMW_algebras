"""Column spanning bounds in types E6, E7 and E8 (Section 3).

Use degree one for a braid and zero for a cup in the associated graded
right module. The degree of a right coefficient in the corner is zero.
A live state denotes a homogeneous vector up to powers of delta.
A merge uses a leading relation or left multiplication of an earlier
equality. The zero state means zero in the corresponding graded piece.
No independence assertion, previously computed table or parameter value
is used. This file also runs under plain Python 3.
"""
if not __debug__:
    raise RuntimeError("Enable assertions")

# Cocliques listed by strictly increasing size of their admissible closure.
BASES = {
    6: [(6,), (4,6), (2,3,6)],
    7: [(7,), (5,7), (2,5,7), (2,3,7), (2,3,5,7)],
    8: [(8,), (6,8), (2,3,8), (2,3,5,8)],
}

def enumerate_column(n, Y, witness=None):
    V = range(1,n+1)
    edges = {(1,3),(2,4)} | {(i,i+1) for i in range(3,n)}
    def adj(i,j):
        return (i,j) in edges or (j,i) in edges
    # Letters 0,...,n-1 are cups and n,...,2n-1 are braids.
    e=lambda i:i-1
    g=lambda i:n+i-1
    rules=[]
    for i in V:
        a,A=g(i),e(i)
        rules += [((a,a),None),((a,A),None),((A,a),None),((A,A),(A,))]
        for j in V:
            b,B=g(j),e(j)
            if i==j: continue
            if not adj(i,j):
                rules += [((a,B),(B,a))]
                if i<j: rules += [((a,b),(b,a)),((A,B),(B,A))]
            else:
                rules += [((a,b,A),None),((A,b,a),None),((A,b,A),None),
                          ((a,B,A),(b,A)),((A,B,a),(A,b)),((A,B,A),(A,))]
                if i<j:
                    rules += [((a,b,a),(b,a,b)),((a,B,a),(b,A,b))]
    # A deeper product vanishes on every suffix.
    for Z in BASES[n][BASES[n].index(Y)+1:]:
        rules.append((tuple(map(e,Z)),None))

    if witness is not None:
        witness.start(n, Y)

    # Congruence closure with zero. -1 denotes an unfilled slot.
    rows=[[0]*(2*n),[-1]*(2*n)]
    parent=[0,1]
    degree=[None,0]
    # Always keep the older representative. Copy missing transitions.
    # If both transitions exist, their targets must also be identified.
    def find(i):
        while parent[i]!=i:
            parent[i]=parent[parent[i]]
            i=parent[i]
        return i
    def merge(i,j):
        stack=[(i,j)]
        while stack:
            a,b=stack.pop()
            a=find(a);b=find(b)
            if a==b:continue
            if a>b:a,b=b,a
            assert a==0 or degree[a]==degree[b]
            parent[b]=a
            ra=rows[a]
            for x,v in enumerate(rows[b]):
                if v<0:continue
                if ra[x]<0:ra[x]=v
                elif ra[x]!=v:
                    if witness is not None:
                        witness.left_multiply(x,ra[x],v)
                    stack.append((ra[x],v))
            rows[b]=None
    def read(i,w,path=None):
        if w is None:return 0
        i=find(i)
        for x in reversed(w):
            v=rows[i][x]
            if v<0:
                v=len(rows)
                parent.append(v)
                degree.append(degree[i]+int(x>=n))
                rows.append([-1]*(2*n))
                rows[i][x]=v
                if witness is not None:
                    witness.term(v,x,i)
            if path is not None:
                path.append(v)
            i=find(v)
        return i
    # At f only. A braid image already in the right coefficient
    # algebra has zero symbol in degree one. A base cup acts by delta.
    initial=[]
    for i in V:
        if i in Y or all(not adj(i,j) for j in Y):
            initial.append(((g(i),),0))
            if i in Y: initial.append(((e(i),),1))
    if len(Y)<=2:
        P=tuple(e(i) for i in range(4,Y[0]+1))
        initial.append((P[::-1]+(e(3),g(2))+P,0))
    def impose(state,left,right,initial_only=False):
        left_path=[] if witness is not None else None
        right_path=[] if witness is not None else None
        a=read(state,left,left_path)
        b=read(state,right,right_path)
        if witness is not None:
            witness.relation(state,left,right,left_path,right_path,initial_only)
        merge(a,b)

    for w,j in initial:
        impose(1,w,() if j==1 else None,True)

    # Impose every relation at every surviving state. A newly allocated
    # state is scanned later. State 0 is absorbing.
    r=1
    while r<len(rows):
        if rows[r] is not None:
            for a,b in rules:
                impose(r,a,b)
                if rows[r] is None:break
        r+=1
    # Audit the completed action without creating further states.
    live={i for i in range(len(rows)) if parent[i]==i}
    N=len(rows)
    assert 1 in live and all(-1 not in rows[i] for i in live)
    assert all(read(1,w)==j for w,j in initial)
    assert all(read(i,a)==read(i,b) for i in live for a,b in rules)
    reachable=[1]
    seen={1}
    for i in reachable:
        for j in rows[i]:
            z=find(j)
            if z not in seen:
                seen.add(z)
                reachable.append(z)
    assert seen==live and len(rows)==N
    if witness is not None:
        witness.finish(rows,[find(i) for i in range(N)])
    print("E%d"%n,Y,"allocated",N,"nonzero classes",len(live)-1,
          "maximum degree",max(degree[i] for i in live if i),flush=True)
    return len(live)-1

if __name__=="__main__":
    result={n:[enumerate_column(n,Y) for Y in sets] for n,sets in BASES.items()}
    assert result=={6:[36,270,135],7:[63,945,315,945,135],
                    8:[120,3780,9450,2025]}
    print("All twelve exceptional column bounds verified.")

