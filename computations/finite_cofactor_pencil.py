"""Opposite cofactor test for a standard Frobenius window over QQ.

Read a list of 256 rational entries as in finite_rank_recognition.py.
The Frobenius hypothesis is required. The test alone does not decide AS.
"""
import argparse
import json
from itertools import combinations_with_replacement, permutations, product
from pathlib import Path

import sympy as sp
from flint import fmpq, fmpq_mat

I = range(4)
CUBES = list(combinations_with_replacement(I, 3))
TERM = {w: j for j, m in enumerate(CUBES) for w in permutations(m)}


def cofactors(w):
    """Rows and columns index monomials in the first and third positions."""
    M = [[[] for _ in I] for _ in I]
    for (i,j,k,l), val in zip(product(I, repeat=4), w):
        if val:
            M[j][l].append((i,k,fmpq(str(val))))
    table = {}
    for r, c in product(I, repeat=2):
        out = fmpq_mat(20,20)
        rows = [j for j in I if j != r]
        for cols in permutations(j for j in I if j != c):
            inv = sum(x > y for j,x in enumerate(cols) for y in cols[j+1:])
            sign = (-1)**(inv+r+c)
            terms = [M[j][k] for j,k in zip(rows,cols)]
            for (i,j,x),(k,l,y),(m,n,z) in product(*terms):
                a,b = TERM[i,k,m],TERM[j,l,n]
                out[a,b] += sign*x*y*z
        table[r,c] = out
    return table


def moment(t):
    return [1,t,t*t,t*t*t]


def contract(table, f, g):
    return sum((M*(f[i]*g[j]) for (i,j),M in table.items() if f[i] and g[j]),
               fmpq_mat(20,20))


def chart(w):
    table = cofactors(w)
    for t in range(121):
        f = moment(t)
        pivot = contract(table,f,f)
        if pivot.det():
            return table, f, pivot.inv()
    return None


def cube_vector(f):
    return fmpq_mat(20,1,[sum(f[i]*f[j]*f[k] for i,j,k in set(permutations(m)))
                          for m in CUBES])


def columns(cols):
    return fmpq_mat(20,len(cols),[col[i,0] for i in range(20) for col in cols])


def action(table, f, inv, transpose=False):
    def op(a,b):
        M = contract(table,a,b)
        return M.transpose()*inv.transpose() if transpose else M*inv
    basis = [[int(i==j) for j in I] for i in I]
    return [op(b,f) for b in basis], [op(f,b) for b in basis]


def recover_side(ops):
    # D has basis the 20 cubics of slot 1 divided by the chosen form cubed.
    powers = [ops[i]*ops[j]*ops[k] for i,j,k in CUBES]
    for t in range(61):
        g = moment(t)
        unit = cube_vector(g)
        change = columns([A*unit for A in powers])
        if change.det():
            # Column of x_i*g^2 in the cubic monomial basis.
            xyz = []
            for i in I:
                col = fmpq_mat(20,1)
                for j,k in product(I,repeat=2):
                    col[TERM[i,j,k],0] += g[j]*g[k]
                xyz.append(col)
            return change, change.inv()*columns(xyz), g
    raise ArithmeticError("No cyclic vector on the cubic moment curve")


def reconstruct(data):
    left, right = action(*data)
    other, _ = action(*data, transpose=True)
    C, x, g = recover_side(left)
    _, z, h = recover_side(other)
    unit = cube_vector(data[1])
    inv = C.inv()
    def ops(A):
        return [inv*T*C for T in A]
    y, w = ops(left), ops(right)
    powers = [y[i]*y[j]*y[k] for i,j,k in CUBES]
    def regular(cols):
        return [sum((powers[i]*cols[i,j] for i in range(20)), fmpq_mat(20,20))
                for j in I]
    return [regular(x),y,regular(z),w], unit, [g,data[1],h,data[1]]


def edge_maps(mats, unit):
    for i in I:
        yield columns([a*(b*unit) for a,b in product(mats[i],mats[(i+1)%4])])


def analyze(w):
    w = list(w)
    first = chart(w)
    if first is None or chart([w[64*(i%4)+i//4] for i in range(256)]) is None:
        return dict(four_finite=False)
    mats, unit, forms = reconstruct(first)
    powers = [mats[1][i]*mats[1][j]*mats[1][k] for i,j,k in CUBES]
    traces = fmpq_mat(1,20,[sum(T[j,j] for j in range(20)) for T in powers])
    gram = fmpq_mat([list(traces*T) for T in powers])
    return dict(four_finite=True, support=gram.rank(), moment_parameters=[f[1] for f in forms],
                edge_maps=[[[str(M[i,j]) for j in range(16)] for i in range(20)]
                           for M in edge_maps(mats,unit)])


def curve_spaces(entries):
    """Requires a one-dimensional graph. All spaces in cubic monomial coordinates."""
    table = cofactors(entries)
    matrices = []
    rank = -1
    for t in range(121):
        f = moment(t)
        M = contract(table, f, f)
        r = M.rank()
        if r > rank:
            matrices.clear()
            rank = r
        if r == rank:
            matrices.append((t,M))

    def common(transpose):
        # Intersect images by accumulating only independent annihilators.
        rows = sp.zeros(0,20)
        for _,M in matrices:
            A = sp.Matrix((M if transpose else M.transpose()).tolist())
            U = sp.Matrix.hstack(*A.nullspace())
            rows = sp.Matrix.hstack(*rows.T.row_join(U).columnspace()).T
        return sp.Matrix.hstack(*rows.nullspace())

    t, M = matrices[0]
    pivot = sp.Matrix(M.tolist())
    pure = common(False)
    opposite = common(True)
    whole = sp.Matrix.hstack(*(pivot*v for v in opposite.T.nullspace())).columnspace()
    K = sp.Matrix.hstack(*whole)
    d = (20-rank)//2
    g = d+1-K.cols
    e = pure.cols-K.cols
    assert rank == 20-2*d == 2*K.cols+e and e == 18-4*d+2*g
    return dict(degree=d, arithmetic_genus=g, finite_defect=e, max_rank=rank), (
        table, moment(t), pivot, pure, opposite, K)


def defect_operators(data):
    """Return slot 1 coordinate ratios acting on the finite-length ideal."""
    table, f, pivot, pure, opposite, K = data
    U = sp.Matrix.hstack(*K.T.nullspace())
    # Pull the opposite whole-graph cubics back by transposition.
    L = sp.Matrix.hstack(*(pivot.T*v for v in pure.T.nullspace())).columnspace()
    W = sp.Matrix.hstack(*sp.Matrix.hstack(*L).T.nullspace())
    P = U.T*pivot*W
    rows = list(P.T.rref()[1])
    cols = list(P.rref()[1])
    inv = P.extract(rows,cols).inv()
    ops = []
    for i in I:
        g = [int(j==i) for j in I]
        N = sp.Matrix(contract(table,g,f).tolist())
        ops.append((U.T*N*W).extract(rows,cols)*inv)
    return ops


def curve_data(w):
    """Input hypothesis: a standard Frobenius window with point fibers, dim X=1."""
    entries = list(w)
    out, data = curve_spaces(entries)
    e = out["finite_defect"]
    out["isolated_length"] = out["embedded_length"] = 0
    if not e:
        return out
    ops = defect_operators(data)
    rotated, second = curve_spaces([entries[64*(i%4)+i//4] for i in range(256)])
    assert all(out[k]==v for k,v in rotated.items())
    powers = [ops[i]*ops[j]*ops[k] for i,j,k in CUBES]
    cuts = [sum((c*M for c,M in zip(v,powers)), sp.zeros(e))
            for v in second[3].columnspace()]
    part = sp.eye(e)
    for _ in range(e):
        basis = sp.Matrix.hstack(*(M*part for M in cuts)).columnspace()
        if not basis or len(basis)==part.cols:
            break
        part = sp.Matrix.hstack(*basis)
    out.update(isolated_length=len(basis), embedded_length=e-len(basis))
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file",type=Path)
    parser.add_argument("--curve",action="store_true",
                        help="requires point fibers and a one-dimensional graph")
    args = parser.parse_args()
    data = json.loads(args.file.read_text())
    if not isinstance(data,list) or len(data)!=256 or not all(type(x) in (int,str) for x in data):
        parser.error("Expected 256 rational entries")
    method = curve_data if args.curve else analyze
    print(json.dumps(method([sp.Rational(x) for x in data])))
