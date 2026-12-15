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


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file",type=Path)
    args = parser.parse_args()
    data = json.loads(args.file.read_text())
    if not isinstance(data,list) or len(data)!=256 or not all(type(x) in (int,str) for x in data):
        parser.error("Expected 256 rational entries")
    print(json.dumps(analyze([sp.Rational(x) for x in data])))
