"""Chen's two odd-edge matrix models, with both contractions over Q(l,m)."""
from sage.all import LaurentPolynomialRing, QQ, matrix, identity_matrix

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
    for a,b,e,f in (gens,(B,A,F,E)):
        assert a*(a+m*I-m*e) == I
        assert e*a == a*e == l*e and e*e == tau*e
        assert (a*b)**(d//2)*a == (b*a)**(d//2)*b
        assert (a*b)**(d//2)*e == f*(a*b)**(d//2)
        for k in range(d//2):
            assert e*b*(a*b)**k*e == e/l
            assert e*b.inverse()*(a.inverse()*b.inverse())**k*e == l*e
    print(f"I2({d}): both generator orders, braids and positive/inverse contractions passed.")


if __name__ == "__main__":
    verify(3)
    verify(5)
