"""Exact 75 by 75 H4 frame determinant, with no factor guessing needed.

Use sage -python verify_H4_frame_det.py next to verify_H4_frame_column.py
and h3_diamond.py. All ranks are computed over Q(v), never at
sampled parameters. See the accompanying proof for the two symmetries.
"""
from verify_H4_frame_column import frame_basis, frame_gram
from sage.all import QQ, PolynomialRing, matrix, block_matrix, LaurentPolynomialRing


def verify(G):
    R = PolynomialRing(QQ,'v')
    v = R.gen()
    # Leading and subleading coefficients in l of m^2 G. For this step the
    # indeterminate of R stands for m; substitution v-v^(-1) is delayed.
    def part(k):
        return matrix(R, [[sum(c*v**(j+2) for (i,j),c in p.items() if i==k)
                           for p in row] for row in G])
    A,B = part(2),part(1)
    width = A.nrows()
    assert width == 75
    # A has determinant 1, find tr(A^{-1}B) using Gauss-Jordan elimination.
    Z = A.augment(B)
    for i in range(width):
        assert Z[i,i] == 1
        for j in range(width):
            if i!=j and Z[j,i]:
                Z.add_multiple_of_row(j,i,-Z[j,i])
    tr = Z[:,width:].trace()
    print('Leading coefficient determinant 1. Subleading coefficient:',tr, flush=True)
    L = LaurentPolynomialRing(QQ,'v')
    u = L.gen()
    missing = tr(u-1/u) - 25*(u**(-3)-u**3) - 42*(u**5-u**(-5))
    assert missing == u**15-u**(-15)
    print('Residual monic quadratic linear coefficient:',missing,flush=True)
    def specialization(k,jet=False):
        # Specialize m^2 G at l=v^k and clear powers of v by a common
        # nonzero monomial, including the derivative at l=1 if requested.
        assert not jet or k==0
        shift = -min(k*i-j-2 for row in G for p in row for i,j in p)
        def entry(p):
            return sum((i if jet else 1)*c*v**(shift+k*i-j-2)*(v**2-1)**(j+2)
                       for (i,j),c in p.items())
        return matrix(R, [[entry(p) for p in row] for row in G])
    K = R.fraction_field()
    def rank(matrix,expected):
        r = matrix.change_ring(K).rank()
        assert r == expected
        print('Verified exact rank',r,'of size',matrix.nrows(),flush=True)
        return r
    C = specialization(0)
    rank(C,1)
    D = specialization(0,jet=True)
    n1 = 150-rank(block_matrix([[C,D],[0,C]]),68)
    n4 = 75-rank(specialization(3),50)
    nm4 = 75-rank(specialization(-5),33)
    assert (n1,n4,nm4)==(82,25,42) and 2*(n1+n4+nm4)+2==300
    print('Certified determinant labels/exponents:',[(1,n1),(4,n4),(-4,nm4),(-14,1)])


if __name__ == '__main__':
    verify(frame_gram(frame_basis()))
