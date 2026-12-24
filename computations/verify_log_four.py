"""Check ribbon restrictions, linear contraction weights, and symbolic PBW
overlaps for all full-support limits on the four-plane component."""
from collections import defaultdict
from functools import cache
from itertools import combinations, combinations_with_replacement, product

import sympy as sp

from log_four import _bracket, _form, coords, complete_quadrilateral, x, y, z, t
from plane_geiser import from_seven, X


def ribbon_check():
    # Row and column frames are t,u,x,y and T,U,X,Y' from the paper.
    u, k, h, c, j = sp.symbols('u k h c j')
    d = k-2*h, -k-2*h
    def evaluate(left, right):
        return sp.kronecker_product(sp.Matrix(left), sp.Matrix(right)).T
    def relations(left, right):
        t, u, x, y = left
        T, U, X, Y = right
        return sp.Matrix([[t*U-(u+h*t)*T, x*T-t*X, y*T-t*Y, y*X-c*x*Y,
                           x*U-(u+(k-h)*t)*X, y*U-(u-(k+h)*t)*Y]])
    std = sp.eye(4)
    R = sp.Matrix.vstack(*(relations(std[:, i], std[:, m]) for i,m in product(range(4), repeat=2)))
    rows = []
    for left, right, jet in [
            ((t,u,0,0), (t,u+h*t,0,0), False),
            ((0,0,x,y), (0,0,x,y/c), False),
            ((t,u,x,0), (t,u+(k-h)*t,x,0), True),
            ((t,u,0,y), (t,u-(k+h)*t,0,y), True)]:
        row = evaluate(left, right)
        for i,m in combinations_with_replacement((t,u,x,y),2):
            if jet and i == m == t:
                continue
            r = row.diff(i).diff(m)
            if r != sp.zeros(1,16):
                rows.append(r)
    E = sp.Matrix.vstack(*rows)
    assert (E*R).applyfunc(sp.cancel) == sp.zeros(E.rows,6)
    piv = [0,5,10,15,1,6,7,14,2,3]
    # Independent for every c != 0. The first six independent relations
    # can be detected by the coefficients of the six reverse words.
    sub = E[:,piv]
    idx = sub.T.rref()[1]
    det = sp.factor(sub[list(idx),:].det())
    assert det != 0 and not sp.cancel(c*det).free_symbols, det
    assert abs(R[[1,8,12,14,9,13],:].det()) == 1
    for i in range(2):
        left = (t,u,x,0) if not i else (t,u,0,y)
        right = (t,u+h*t,x,0) if not i else (t,u+h*t,0,y)
        # When d_i=0 these restrictions extend to an entire plane.
        assert relations(left, right).subs(k, (2-4*i)*h).applyfunc(sp.expand).is_zero_matrix
        ratio = (1+(h+d[i])*j)/(1+h*j)
        assert sp.expand(ratio.diff(j).subs(j,0)-d[i]) == 0
    print('Ribbons and plane limits. Restriction and kernel minors', det, 1)


def equivariance():
    # Cubic covariants: list D characters reached by positive-length products.
    def char(i,j,k,l):
        return tuple([k,l].count(r)-[i,j].count(r) for r in range(4))
    space = {char(i,j,k,l) for i,j in combinations(range(4),2)
             for k,l in combinations_with_replacement(range(4),2)}
    for w,top in [((0,1,1,0),-1),((0,1,2,0),-1),((0,1,2,3),-3),((0,1,1,2),-2)]:
        low = min(sum(u*v for u,v in zip(c,w)) for c in space)
        if w == (0,1,2,0):
            chars = [(1,-1,0,0),(0,1,-1,0)]
            overlap = {tuple(map(sum,zip(*triple))) for triple in product(chars,repeat=3)}
            assert space.intersection(overlap)=={(2,-1,-1,0)} and low>5*top
        else:
            assert low>3*top
    print('Only allowed high term on 31 sends (y,z) to x^2')


def pbw(kind, weights):
    l, a, b = sp.symbols('lambda a b')
    alpha = _form(kind, l, a, b)
    B = _bracket(alpha)
    assert sp.expand(alpha.dot(sp.Matrix(coords))) == 0
    for i in range(4):
        assert sp.expand(sum(B[i,j].diff(v) for j,v in enumerate(coords))) == 0
    for I in combinations(range(4),3):
        assert sp.expand(sum(B[i,w]*B[j,k].diff(coords[w])
                             for i,j,k in (I,I[1:]+I[:1],I[2:]+I[:2]) for w in range(4))) == 0
    def terms(i,j):
        yield (j,i), sp.S.One
        for p,q in product(range(4), repeat=2):
            r = B[i,j].diff(coords[p]).diff(coords[q])/2
            if r:
                assert weights[p]+weights[q] < weights[i]+weights[j]
                yield (p,q), r
    @cache
    def nf(word, reverse):
        for i in ([1,0] if reverse else [0,1]):
            if word[i] > word[i+1]:
                total = defaultdict(int)
                for pair, c in terms(*word[i:i+2]):
                    for m, d in nf(word[:i]+pair+word[i+2:],reverse).items():
                        total[m] += c*d
                return {m: sp.expand(v) for m,v in total.items() if sp.expand(v)}
        return {word: sp.S.One}
    for m in combinations(range(3,-1,-1),3):
        assert nf(m,False) == nf(m,True)
    print(kind,'horizontal, divergence, Jacobi and four cubic ambiguities checked')


def planar():
    lines = [(1,0,0),(0,1,0),(0,0,1),(1,1,1)]
    p = (2,3,5)
    v, residues = complete_quadrilateral(lines,p)
    f = from_seven(v+[p])
    pol = sp.Matrix(lines)*X
    h = sp.zeros(3,1)
    for i in range(4):
        h += residues[i]*sp.Matrix(lines[i])*sp.prod(pol[j] for j in range(4) if i != j)
    assert sum(residues)==0 and X.cross(f).cross(h).applyfunc(sp.expand).is_zero_matrix
    assert X.cross(f) != sp.zeros(3,1) and h != sp.zeros(3,1)
    print('Four lines and their seventh point recovered the same foliation',residues)


if __name__ == '__main__':
    ribbon_check()
    equivariance()
    for kind, weights in zip(['22','31','4','4p'],
                             [(0,1,1,0),(0,1,2,0),(0,1,2,3),(0,1,1,2)],strict=True):
        pbw(kind,weights)
    planar()
