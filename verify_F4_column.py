"""Exact generic representations and contraction determinants for the two-color F4 model.
Run: sage -python verify_F4_column.py
Requires SageMath (tested with Sage 10.1). All entries are in Q(v,u,L).
"""
from sage.all import QQ, PolynomialRing, matrix, identity_matrix, zero_matrix, block_matrix


R = PolynomialRing(QQ, names=('v','u','L'))
K = R.fraction_field()
v,u,L = map(K,R.gens())
mu,nu = v-1/v, u-1/u
q, tau, kappa = 1/v, 1+(L-1/L)/mu, nu/mu*(1/v+1/L)

def column(c,d):
    n = c.nrows()
    m = 12*n
    unit = identity_matrix(K,m)
    V = [unit[:,i*n:(i+1)*n] for i in range(12)]
    def operator(columns):
        return block_matrix(K,[columns],subdivide=False)
    ci = c + nu*identity_matrix(K,n)
    di = d + nu*identity_matrix(K,n)
    def apply(cols,z):
        assert z[len(cols)*n:,:].is_zero()
        return operator(cols)*z[:len(cols)*n,:]
    C = operator([V[0]*c,V[3],V[4],V[1]-nu*V[3],V[2]-nu*V[4],V[5]*c,
                  V[6]*d,V[7]*d,V[9],V[8]-nu*V[9],V[10]*d,V[11]*d])
    D = operator([V[0]*d,V[1]*d,V[2]*d,V[6],V[7],V[8],
                  V[3]-nu*V[6],V[4]-nu*V[7],V[5]-nu*V[8],V[9]*c,V[10]*c,V[11]*c])
    ev = [V[2], L*V[2], tau*V[2], q*V[2]*ci, kappa*V[2], L*q*V[2]*ci]
    ev += [D*ev[i] for i in (3,4,5)]
    ev.append(q**2*V[2]*d*ci*di)
    bv = [V[1], V[0]-mu*V[1]+mu*L*V[2], L*V[2], V[5],
          q*(V[4]+nu*V[2]), V[3]-mu*V[5]+mu*L*ev[3]]
    bv += [D*bv[i] for i in (3,4,5)]
    bv += [V[10],V[9]-mu*V[10]+mu*L*ev[9]]
    av = [L*V[0],V[2],V[1]+mu*(V[0]-V[2])]
    av += [C*av[i] for i in (1,2)]
    z = av[4]+nu*av[2]
    av.append(q*(apply(bv,z)+mu*z)-mu*V[2]*c)
    av += [D*av[i] for i in (3,4,5)]
    av += [C*av[8],V[11]]
    pv = [tau*V[0],V[0]/L,V[0],V[0]*c/L,V[0]*c,
          kappa*V[0]+mu*q*V[0]*ci-mu/L*V[0]*c]
    pv += [D*pv[i] for i in (3,4,5)]
    pv.append(C*pv[8])
    pv.append(apply(pv,apply(ev,av[9]+mu*V[9]-mu*pv[9])))
    pv.append(L*pv[10])
    av.append(V[10]-mu*V[11]+mu*L*pv[10])
    A = operator(av)
    bv.append(A*apply(bv,av[9]))
    B = operator(bv)
    ev += [L*ev[9],apply(ev,pv[9])]
    return A,B,C,D,operator(pv),operator(ev),V

def verify(c,d):
    A,B,C,D,P,E,V = column(c,d)
    I = identity_matrix(K,A.nrows())
    for X,F in ((A,P),(B,E)):
        assert X*X == I-mu*X+mu*L*F
        assert X*F == F*X == L*F
        assert F*F == tau*F
    for X in (C,D):assert X*X == I-nu*X
    for X,H,t in ((A,P,mu),(B,E,mu),(C,0*I,nu),(D,0*I,nu)):
        inv=X+t*(I-H)
        assert inv*X == I == X*inv
    assert A*B*A == B*A*B
    assert C*D*C == D*C*D
    assert B*C*B*C == C*B*C*B
    assert A*C == C*A and A*D == D*A and B*D == D*B
    for X,Y,F,G in ((A,B,P,E),(B,A,E,P)):
        assert F*Y*F == F/L
        assert F*(Y+mu*(I-G))*F == L*F
        assert F*G*F == F
        assert F*Y*X == F*G == Y*X*G
        assert Y*F*G == X*G + mu*(G-F*G)
        assert G*F*Y == G*X + mu*(G-G*F)
        assert Y*F*Y == X*G*X + mu*(G*X-F*Y+X*G-Y*F) + mu**2*(G-F)
    assert P*C == C*P and P*D == D*P and E*D == D*E
    assert E*C*E == kappa*E
    assert C*B*C*E == E*C*B*C == q*E
    assert E*B*C*B*C == B*C*B*C*E == L*q*E
    gens = [A,B,C,D]
    words = ['','1','01','21','201','121','321','3201','3121','23121','123121','0123121']
    rows = []
    for i,word in enumerate(words):
        vec = V[0]
        for letter in reversed(word):vec = gens[int(letter)]*vec
        assert vec == V[i]
        row = P[:c.nrows(),:]
        for letter in reversed(word):row = row*gens[int(letter)]
        rows.append(row)
    # Verify the right tail acts on the first block with the indicated
    # coefficient matrices. The opposite cups are zero throughout.
    assert C*V[0]==V[0]*c and D*V[0]==V[0]*d
    assert P[c.nrows():,:].is_zero()
    return block_matrix(K,[[row] for row in rows],subdivide=False)

def models():
    yield 'plus',matrix(K,[[1/u]]),matrix(K,[[1/u]])
    yield 'minus',matrix(K,[[-u]]),matrix(K,[[-u]])
    yield 'standard',matrix(K,[[1/u,1],[0,-u]]),matrix(K,[[-u,0],[1,1/u]])

if __name__ == '__main__':
    for name,c,d in models():
        G = verify(c,d)
        print(name,'relations PASS, Gram shape',G.dimensions(),flush=True)
        # After scaling, det Z is a polynomial of degree at most twice the size.
        # The leading coefficient is the determinant of the coefficient of L^2.
        Z=matrix(K,G.nrows(),G.ncols(),[x*L*mu for x in G.list()])
        for x in Z.list():
            assert x.denominator().degree(R.gen(2))==0
            assert x.numerator().degree(R.gen(2))<=2
        def leading(x):
            return K(x.numerator().coefficient({R.gen(2):2}))/x.denominator()
        lead=matrix(K,Z.nrows(),Z.ncols(),list(map(leading,Z.list())))
        det=K.one()
        for j in range(Z.nrows()):
            pivot=lead[j,j]
            assert pivot!=0
            det *= pivot
            for i in range(j+1,Z.nrows()):
                mult=lead[i,j]/pivot
                if mult!=0:lead.add_multiple_of_row(i,j,-mult,j)
        assert det==1
        print("scaled leading determinant is one",flush=True)
        if name=='standard':
            factors=[(v**(-9),2),(v**3,4),(-v**(-3),8),(-v**3,16),(u**4/v,9),(u**(-4)/v,9)]
        else:
            a=u if name=='plus' else -1/u
            factors=[(v**(-9)*a**(-6),1),(v**3*a**(-6),2),(-v**(-3),4),(-v**3,8),(a**2/v,9)]
        assert sum(a[1] for a in factors)==2*G.nrows()
        assert len(set(a[0] for a in factors)) == len(factors)
        # At each distinct candidate root the nullity bounds the order below.
        # Their sum exhausts the polynomial degree, proving the factorization.
        for val,multiplicity in factors:
            sub=R.hom([v,u,val],K)
            def spec(x):
                return sub(x.numerator())/sub(x.denominator())
            M=matrix(K,Z.nrows(),Z.ncols(),list(map(spec,Z.list())))
            rank=M.rank()
            print('  L =',val,'  nullity =',Z.nrows()-rank,flush=True)
            assert Z.nrows()-rank==multiplicity
        print(name,'determinant certified')

