"""Simultaneous residual-fibre tests for the three rank-one marked prior values."""

from math import gcd, lcm

import sympy as sp

P = 1009
x, y, u, s, t = sp.symbols("x y u s t")
c, d = (0, 0), (4, 20)
bs = [(1, 1), (2, 4), (3, 1)]
B, L = y - x**2, y - 5*x


def condition(point, direction=(0, 0), order=0):
    return point, direction, order


def system(degree, jets):
    monomials = [x**i*y**j for i in range(degree+1) for j in range(degree+1-i)]
    matrix = []
    for point, direction, order in jets:
        row = []
        for monomial in monomials:
            f = monomial
            for _ in range(order):
                f = direction[0]*sp.diff(f, x) + direction[1]*sp.diff(f, y)
            row.append(f.subs({x: point[0], y: point[1]}))
        matrix.append(row)
    result = []
    for vec in sp.Matrix(matrix).nullspace():
        den = lcm(*(v.q for v in vec))
        primitive = [int(den*v) for v in vec]
        div = gcd(*primitive)
        result.append(sum(v//div*f for v, f in zip(primitive, monomials)))
    return result


def choose(forms):
    return sum((i*i+3*i+1)*f for i, f in enumerate(forms))


def rank(forms):
    rows = [[sp.Poly(f, x, y).coeff_monomial((i,j)) for i in range(4)
             for j in range(4-i)] for f in forms]
    return sp.Matrix(rows).rank()


def exceptional_coefficients(f, point, direction, weights):
    """Compare vanishing orders of the total section with its required total weights."""
    across = (0, 1) if direction[0] else (1, 0)
    coords = [a+s*(b+t*n) for a, b, n in zip(point, direction, across)]
    blown = sp.Poly(f.subs({x:coords[0], y:coords[1]}, simultaneous=True),
                    s, t, modulus=P)
    first = min(i for (i, j), value in blown.terms())
    excess = [first-weights[0]]
    if len(weights) == 2:
        second = min(i-first+j for (i, j), value in blown.terms())
        excess.append(first+second-sum(weights))
    assert min(excess) >= 0
    return excess


def value(f, point):
    return int(f.subs({x:point[0], y:point[1]})) % P


def sample(near, through):
    m = x-3*y if through else x-3
    dirs = [(1,2), (1,4), (3,1) if through else (0,1)]
    pts = list(map(condition, bs))
    tangents = [condition(b, dr, 1) for b, dr in zip(bs, dirs)]
    Q = choose(system(2, [pts[2], condition(c if near else d), tangents[2]]))
    kjet = [condition(c), condition(c,(1,0),1), condition(c,(0,1),1),
            *pts[:2], *tangents[:2]]
    K = choose(system(3, kjet+[condition(c,(1,5),2) if near else condition(d)]))
    cs = []
    for f in system(3, pts+tangents):
        if rank([B*m, *cs, f]) > len(cs)+1:
            cs.append(f)
    assert len(cs) == 3
    candidates = []
    for i, b in enumerate(bs):
        deriv = y if i < 2 else x
        ratio = lambda f: (value(sp.diff(f, deriv), b) *
                           pow(value(sp.diff(L*B*m, deriv), b), -1, P)) % P
        a, k = Q-ratio(B*Q)*L*m, K-ratio(m*K)*L*B
        assert sp.gcd(sp.Poly(a,x,y,modulus=P), sp.Poly(k,x,y,modulus=P)).total_degree() == 0
        assert sp.Poly(a,x,y,modulus=P).total_degree() == 2
        assert sp.Poly(k,x,y,modulus=P).total_degree() == 3
        clusters = [(b0,dr, [int(j == 2),int(j == 2)],
                       [int(j != 2),int(j != 2)]) for j,(b0,dr) in enumerate(zip(bs,dirs))]
        clusters[i][2][0] += 1
        clusters[i][2][1] -= 1
        clusters[i][3][0] += 1
        clusters[i][3][1] -= 1
        if near:
            clusters.append((c,(1,5),[1,0],[2,1]))
        else:
            clusters += [(c,(1,5),[0],[2]), (d,(1,5),[1],[1])]
        for point, dr, qweights, kweights in clusters:
            qe = exceptional_coefficients(a, point, dr, qweights)
            ke = exceptional_coefficients(k, point, dr, kweights)
            assert all(min(aa,kk) == 0 for aa,kk in zip(qe,ke))
        gb = sp.groebner([u*L*B*m-1, a, k], u, y, x, order='lex', modulus=P)
        affine = [q for q in gb if not q.has(u)]
        univ = [q for q in affine if not q.has(y)]
        graph = [q for q in affine if q.has(y)]
        assert len(univ) == len(graph) == 1
        h = sp.Poly(univ[0], x, modulus=P)
        assert h.degree() == (2 if near else 3) and sp.gcd(h,h.diff()).degree() == 0
        g = sp.Poly(graph[0],y)
        assert g.degree() == 1
        coefficient = sp.Poly(g.nth(1),x,modulus=P)
        yf = (-sp.Poly(g.nth(0),x,modulus=P)*sp.invert(coefficient,h) % h).as_expr()
        forms = [sp.Poly((f-ratio(L*f)*B*m).subs(y,yf), x, modulus=P) % h for f in cs]
        candidates.append((h, forms))
    ts = sp.symbols("t:3")
    constraints = sp.Matrix([[r.as_expr().subs(x,z) for r in forms]
                             for (_,forms),z in zip(candidates,ts)])
    norm = constraints.det()
    for j, ((h,_), z) in enumerate(zip(candidates,ts)):
        norm = sp.resultant(h.as_expr().subs(x,z), norm, z)
        norm = sp.Poly(norm, *ts[j+1:], modulus=P).as_expr() if j < 2 else int(norm) % P
    return norm


for near, through, expected in [(False,False,629),(False,True,577),(True,False,105)]:
    norm = sample(near, through)
    assert norm == expected
    print(f"near={near}, m_through_c={through}, determinant norm={norm}")
