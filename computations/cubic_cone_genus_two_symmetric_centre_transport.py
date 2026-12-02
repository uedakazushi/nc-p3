"""Transport a verified self-dual presentation to any invertible centre.

2026-12-03 / v1.  Input: symmetric quadratic N and linear L in five Y,
with L*N=N*L.T.  All matrices use the same old-kernel generators.
The output has denominator det(L(c)) only and needs no new coefficient
kernel or constant-symmetrizer solve.  No window or twenty-mark condition
is transported by this algebraic identity.
"""
from itertools import combinations,combinations_with_replacement
import sympy as s

def zero_matrix(M):
    return all(s.cancel(s.expand(v))==0 for v in M)

def transport(L,N,variables,centre,*,chart=None,verify=True):
    """Return a polynomial symmetric presentation on the chosen chart.

The returned matrix is det(L(c)) times the transported matrix, so it is
an equivalent presentation for every centre at which that determinant
is nonzero.  Set chart to a nonzero coordinate of centre.  This method
also accepts symbolic centre coordinates on a specified affine chart.
"""
    Y=tuple(variables);c=tuple(map(s.sympify,centre))
    assert len(Y)==len(c)==5 and L.shape==N.shape==(4,4)
    if chart is None:chart=next(i for i,q in enumerate(c) if q!=0)
    assert c[chart]!=0
    if verify:
        assert zero_matrix(N-N.T)
        assert zero_matrix(L*N-N*L.T)
    C=L.subs(dict(zip(Y,c)),simultaneous=True)
    nc=N.subs(dict(zip(Y,c)),simultaneous=True)
    delta=s.factor(C.det(method='domain-ge'));assert delta!=0
    adj=C.adjugate(method='domain-ge')
    derivative=sum((c[i]*N.diff(Y[i]) for i in range(5)),s.zeros(4,4))
    # delta*(N C^t-L d_c N+L C^{-1}N(c)L^t).
    full=(delta*(N*C.T-L*derivative)+L*adj*nc*L.T).applyfunc(s.expand)
    if verify:
        assert zero_matrix(full-full.T)
        assert zero_matrix(sum((c[i]*full.diff(Y[i]) for i in range(5)),s.zeros(4,4)))
    reduced=full.subs(Y[chart],0)
    return dict(matrix=reduced,variables=tuple(Y[i] for i in range(5) if i!=chart),
                full_matrix=full,centre_matrix=C,centre_determinant=delta,
                cleared_denominator=delta,chart=chart)

def upper_coefficients(N,variables):
    pairs=list(combinations_with_replacement(range(4),2))
    return s.Matrix([[s.Poly(N[i,j],*variables).coeff_monomial(variables[u]*variables[v])
                      for u,v in pairs] for i,j in pairs])

def quartic_minor_coefficients(N,variables):
    """The 21 symmetry-distinct two-by-two minors, in 35 monomials."""
    pairs=list(combinations(range(4),2))
    monomials=[s.prod(variables[i] for i in m) for m in combinations_with_replacement(range(4),4)]
    rows=[];labels=[]
    for r0,(i,j) in enumerate(pairs):
        for u,v in pairs[r0:]:
            q=s.Poly(N[i,u]*N[j,v]-N[i,v]*N[j,u],*variables)
            rows.append([q.coeff_monomial(m) for m in monomials]);labels.append((i,j,u,v))
    return s.Matrix(rows),labels
