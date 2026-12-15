"""Curve invariants over QQ. Compare unsaturated quartics and open subschemes."""
from itertools import combinations, product

from finite_cofactor_pencil import curve_data
from finite_rank_recognition import I, maximal_minors, monomials, recognize, sparse, sp
from verify_finite_rank_recognition import change
from verify_positive_rank_recognition import skew
from verify_septic_bielliptic_forms import intersections


def cliff(form):
    quads=[[1]+[0]*9,[0]*4+[1]+[0]*5]+form
    pos = {w: i for i, w in enumerate(monomials(4))}
    matrix = sp.zeros(40, 35)
    for k, q in enumerate(quads):
        for j, u in enumerate(monomials(2)):
            for v, c in zip(monomials(2), q):
                matrix[10*k+j, pos[tuple(sorted(u+v))]] = c
    f, = matrix.nullspace()
    return sp.Matrix(16, 16, [f[pos[tuple(sorted(w))]] for w in product(I, repeat=4)])


def open_length(w, index, invert=False):
    # Length where x_index != 0, optionally also x_3 != 0.
    X = sp.symbols('x:4')
    variables = [X[i] for i in I if i!=index]
    polys = []
    for poly in maximal_minors([sparse(c) for c in w.columnspace()]):
        polys.append(sum(sp.Rational(str(c))*sp.prod(X[i] for i in word if i!=index)
                         for word,c in poly.items()))
    if invert:
        u = sp.Symbol('u')
        variables.append(u)
        polys.append(u*X[3]-1)
    G = sp.groebner(polys,*variables,domain=sp.QQ,order='grevlex')
    if list(G)==[1]:
        return 0
    assert G.is_zero_dimensional
    lead = [p.LM(order=G.order).exponents for p in G.polys]
    sides = [min(m[i] for m in lead if m[i]==sum(m)) for i in range(len(variables))]
    return sum(all(any(a<b for a,b in zip(v,m)) for m in lead)
               for v in product(*map(range,sides)))


def septic():
    # The alternating pair with D=h^2 and F=G=0.
    rel = []
    for i,j in combinations(range(3),2):
        row = [0]*16
        row[4*i+j],row[4*j+i] = 1,-1
        rel.append(row)
    for i,sign in [(0,-1),(1,1)]:
        row = [0]*16
        row[12+i],row[4*i+3] = 1,sign
        rel.append(row)
    rel.append([int(j==15)-int(j==10) for j in range(16)])
    rev = [list(map(int,sp.Matrix(4,4,row).T)) for row in rel]
    w, = intersections(intersections(rel,rev,2),intersections(rev,rel,2),3)
    return sp.Matrix(16,16,w)


def check(w,d,g,isolated):
    expected = dict(degree=d,arithmetic_genus=g,finite_defect=18-4*d+2*g)
    assert recognize(w,profile=True)==dict(expected,dimension=1)
    result = curve_data(w)
    assert result==dict(expected, max_rank=20-2*d,isolated_length=isolated,
                        embedded_length=expected['finite_defect']-isolated),result
    print('PASS',result,flush=True)


def test():
    assert __debug__
    line = cliff([[3,2,0,1,2,1,5,0,0,1], [0,1,2,0,2,1,5,7,0,0]])
    cubic = cliff([[0,1,0,0,0,0,0,1,0,0],[0,0,1,0,0,1,0,0,0,1]])
    quintic = cliff([[0,1,0,0,0,0,0,1,0,0],[0,0,0,0,0,0,0,0,0,1]])
    # Outside the coordinate line, and outside the plane of the cubic.
    assert open_length(line,2)+open_length(line,3)-open_length(line,2,True)==2
    assert open_length(cubic,3)==4
    check(line,1,0,2)
    check(change(cubic),3,1,4)
    check(quintic,5,2,0)
    quantum = [[1,3,5,7],[1,1,11,13],[1,1,1,17],[1]*4]
    check(skew(quantum),6,3,0)
    check(change(septic()),7,5,0)


if __name__ == '__main__':
    test()
