"""Chen's two odd-edge matrix models, with both contractions over Q(l,m)."""
from sage.all import LaurentPolynomialRing, QQ, matrix, identity_matrix, PolynomialRing

R = LaurentPolynomialRing(QQ, names=('l','m'))
K = R.fraction_field()
l, m = K.gens()
tau = 1 + (l - 1/l)/m


def column(d):
    A, B, E, F = [matrix(K,d,d) for _ in range(4)]
    for j in range(d):
        if j == 0:
            A[0,j] = l
        elif j % 2:
            A[j+1,j] = 1
        else:
            A[0,j], A[j,j], A[j-1,j] = m,-m,1
        if j == d-1:
            B[j,j] = l
        elif j % 2:
            B[j-1,j], B[j,j], B[d-1,j] = 1,-m,m*l
        else:
            B[j+1,j] = 1
        E[0,j] = tau if j == 0 else 1/l if j%2 else 1
        F[d-1,j] = tau if j == d-1 else l if j%2 else 1
    return A, B, E, F


def verify(d):
    gens = column(d)
    A,B,E,F = gens
    I = identity_matrix(K,d)
    Z=PolynomialRing(K,'z')
    z=Z.gen()
    for a,b,e,f in (gens,(B,A,F,E)):
        assert Z(a.charpoly('z'))==(z-l)*(z*z+m*z-1)**(d//2)
        assert e.rank()==1
        assert a*(a+m*I-m*e) == I
        assert e*a == a*e == l*e and e*e == tau*e
        assert (a*b)**(d//2)*a == (b*a)**(d//2)*b
        assert (a*b)**(d//2)*e == f*(a*b)**(d//2)
        if d == 3:
            # All adjacent Cohen--Gijsbers--Wales identities.
            # Here l is the inverse of the parameter in Section 3.
            assert a*a == I-m*a+m*l*e
            assert b*e*b == a*f*a+m*(f*a-e*b+a*f-b*e)+m**2*(f-e)
            assert b*a*f == e*f == e*b*a
            assert b*e*f == a*f+m*(f-e*f)
            assert e*f*e == e and e*b*e == e/l
            assert f*e*b == f*a+m*(f-f*e)
        for k in range(d//2):
            assert e*b*(a*b)**k*e == e/l
            assert e*b.inverse()*(a.inverse()*b.inverse())**k*e == l*e
    # The two braid matrices are polynomial in m,l. Their residues
    # at m=0, l=1 are the alternating permutation model.
    def residue(T):
        def scalar(x):
            return QQ(x.numerator()(1,0))/QQ(x.denominator()(1,0))
        return matrix(QQ,d,d,[scalar(x) for x in T.list()])
    a,b=residue(A),residue(B)
    c=a*b
    assert a*a==b*b==identity_matrix(QQ,d)
    assert all(sum(x==1 for x in col)==1 and sum(x==0 for x in col)==d-1
               for T in (a,b) for col in T.columns())
    assert c**d==identity_matrix(QQ,d)
    assert all((c**k)[0,0]==0 for k in range(1,d))
    delta=c**(d//2)*a
    assert delta.trace()==1 and delta**2==identity_matrix(QQ,d)
    print(f"I2({d}): both generator orders, braids, contractions, spectra and residue permutations passed.")


if __name__ == "__main__":
    verify(3)
    print("Both orientations of the simply laced BMW identities passed.")
    verify(5)


