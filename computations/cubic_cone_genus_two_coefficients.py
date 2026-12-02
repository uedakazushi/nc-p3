#!/usr/bin/env python3
"""Exact F2 coefficient chart for the genus-two cubic-cone branch.

2026-12-02 / v2.  Requires Python 3 and SymPy; uses QQ and finite fields only.
The geometric hypotheses are in
sections/sectional_seventeen_cubic_cone_genus_two_vertex_centre.tex.

On s=1 a section of m*xi+n*f is a dictionary (j,k) -> coefficient of
U**(m-j)*V**j*t**k, with 0 <= k <= n+2*j.  The input bundle is 2*xi+f,
the kernel bundle is xi+f, and N(x)*kappa lies in four copies of
H0(5*xi+3*f).  Its coefficient matrix has shape 216 by 100.

This module constructs specified charts and clusters; it is not a coverage
or AS-existence assertion.  The cluster routines currently require finite
vertex and partner parameters.  In particular a fixed r is a sample, not
a normalization of all marked direction cubics.  No scratch files are read.
"""

from __future__ import annotations

from functools import reduce
from itertools import combinations_with_replacement
from math import gcd
from random import Random

import sympy as sp

t, U, V = sp.symbols("t U V")
X = sp.symbols("X0:4")
PAIRS = list(combinations_with_replacement(range(4), 2))
INPUT_KEYS = [(j, k) for j in range(3) for k in range(2 + 2*j)]
OUTPUT_KEYS = [(j, k) for j in range(6) for k in range(4 + 2*j)]
OUT_INDEX = {key: i for i, key in enumerate(OUTPUT_KEYS)}
PRIME = 1000003
assert len(INPUT_KEYS) == 12 and len(OUTPUT_KEYS) == 54


def primitive(values):
    """Primitive integral vector, with first nonzero coefficient positive."""
    values = [sp.Rational(q) for q in values]
    den = reduce(sp.ilcm, (q.q for q in values), 1)
    integers = [int(q*den) for q in values]
    content = reduce(gcd, integers, 0)
    if not content:
        return integers
    integers = [q//content for q in integers]
    return integers if next(q for q in integers if q) > 0 else [-q for q in integers]


def row(terms):
    return sp.Matrix([[sp.Rational(terms.get(key, 0)) for key in INPUT_KEYS]])


def jet(j, q, order=0):
    return row({(j, k): sp.prod(range(k-order+1, k+1))*q**(k-order)
                for jj, k in INPUT_KEYS if jj == j and k >= order})


def evaluation(q, u):
    if u == sp.oo:
        return jet(0, q)
    return row({(j, k): q**k*u**(2-j) for j, k in INPUT_KEYS})


def chart(kind, parameter, r=1):
    """Descent rows and kappa; r=None means the cuspidal flex b0=infinity.

    Node: a0=lambda*r^2*a1, b0=-lambda*r*b3, d0=lambda*d5.
    Cusp finite: a'= (tau-2/r)a, b'=(tau-1/r)b, d'=tau*d at t=0.
    Cusp flex: a'=tau*a, b'=tau*b, d'=tau*d at t=0.
    """
    parameter = sp.Rational(parameter)
    r = None if r is None else sp.Rational(r)
    if kind == "node":
        if r is None or r == 0 or parameter == 0 or parameter == -1/r:
            raise ValueError("Node needs r*lambda != 0 and lambda != -1/r.")
        lam = parameter
        constraints = sp.Matrix.vstack(
            row({(0, 0): 1, (0, 1): -lam*r*r}),
            row({(1, 0): 1, (1, 3): lam*r}),
            row({(2, 0): 1, (2, 5): -lam}))
        gamma = [[1, 0, 0, 1], [0, 1, 0, 0], [0, 0, 1, 0]]
        vertex = -lam*r*r
        partner = lam/r
        flex = r**3 == -1
    elif kind == "cusp":
        tau = parameter
        if r is None:
            if tau == 0:
                raise ValueError("Cuspidal flex needs tau != 0 (q' is not a base point).")
            shifts = [tau]*3
            vertex, partner, flex = -1/tau, None, True
        else:
            if r == 0 or tau == 1/r:
                raise ValueError("Finite cusp needs r != 0 and tau != 1/r.")
            if tau == 2/r:
                raise NotImplementedError("The cluster routines omit vertex v=infinity.")
            shifts = [tau-2/r, tau-1/r, tau]
            vertex = 1/(2/r-tau)
            partner = sp.oo if tau == -1/r else -1/(tau+1/r)
            flex = False
        constraints = sp.Matrix.vstack(*(
            row({(j, 1): 1, (j, 0): -shifts[j]}) for j in range(3)))
        gamma = [[1, 0, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]
    else:
        raise ValueError(kind)
    c = {(0, 0): 1} if r is None else {(0, 0): -r, (0, 1): 1}
    kappa = [c] + [{(1, k): q for k, q in enumerate(g) if q} for g in gamma]
    return constraints, kappa, {"kind": kind, "parameter": parameter, "r": r,
            "vertex": vertex, "picard_partner": partner, "double_direction_flex": flex}


def cluster_space(kind, parameter, r=1, cluster="proper", second_t=None,
                  second_u=(0, 1), epsilon=1, eta=2, mu=1, nu=1,
                  vertex_u=0):
    """Nullspace of descent plus four specified simple-centre conditions.

    proper: (v,infinity),(v,vertex_u),(w,u0),(w,u1), where u=U/V.
    split: proper centres at u=infinity and 0 over v, with free children
           V/U=epsilon*(t-v), respectively U/V=eta*(t-v).
    chain: z=t-v,w=V/U; blow z=w*z1, then w=z1*z2, choose z2=mu,
           then z2=mu+z1*z3 and choose z3=nu.  mu must be nonzero.
    """
    constraints, kappa, data = chart(kind, parameter, r)
    v = data["vertex"]
    epsilon, eta, mu, nu = map(sp.Rational, (epsilon, eta, mu, nu))
    if cluster == "proper":
        if second_t is None or second_t == sp.oo:
            raise ValueError("Specify a finite second_t for the proper chart.")
        w = sp.Rational(second_t)
        u0, u1 = map(sp.Rational, second_u)
        uv = sp.Rational(vertex_u)
        if w in (v, 0) or u0 == u1:
            raise ValueError("Proper pairs need distinct smooth parameters and centres.")
        centres = [(v, sp.oo), (v, uv), (w, u0), (w, u1)]
        extra = [evaluation(q, u) for q, u in centres]
        compatible = not data["double_direction_flex"] and w == data["picard_partner"]
        data.update(second_t=w, second_u=(u0, u1), vertex_u=uv, centres=centres)
    elif cluster == "split":
        if epsilon == 0:
            raise ValueError("The child above the vertex centre must avoid E'.")
        extra = [jet(0, v), jet(2, v), jet(0, v, 1)+epsilon*jet(1, v),
                 jet(2, v, 1)+eta*jet(1, v)]
        compatible = data["double_direction_flex"]
        data.update(epsilon=epsilon, eta=eta)
    elif cluster == "chain":
        if mu == 0:
            raise ValueError("The third chain centre must avoid the attachment point.")
        extra = [jet(0, v), jet(1, v), jet(0, v, 1)+mu*jet(2, v),
                 mu*jet(1, v, 1)+nu*jet(2, v)]
        compatible = data["double_direction_flex"]
        data.update(mu=mu, nu=nu)
    else:
        raise ValueError(cluster)
    constraints = sp.Matrix.vstack(constraints, *extra)
    basis = sp.Matrix([primitive(v) for v in constraints.nullspace()])
    assert constraints*basis.T == sp.zeros(constraints.rows, basis.rows)
    data.update(cluster=cluster, picard_compatible=bool(compatible))
    return basis, constraints, kappa, data


def choose_input(basis, seed=1):
    """Deterministic integer combinations of the canonical QQ-nullspace basis."""
    rng = Random(seed)
    for _ in range(100):
        coefficients = sp.Matrix([[rng.randint(-2, 2) for _ in range(basis.rows)]
                                  for _ in range(4)])
        W = coefficients*basis
        if W.rank() == 4:
            return W
    raise ArithmeticError("No four independent input sections selected.")


def input_section(coefficients):
    return {key: sp.Rational(q) for key, q in zip(INPUT_KEYS, coefficients) if q}


def expression(section, degree):
    return sp.Add(*(q*U**(degree-j)*V**j*t**k for (j, k), q in section.items()))


def multiply(left, right):
    result = {}
    for (j, k), q in left.items():
        for (l, m), r in right.items():
            key = (j+l, k+m)
            result[key] = result.get(key, 0)+q*r
    return {key: q for key, q in result.items() if q}


def coefficient_operator(x, kappa):
    """Column 10*h+m: PAIRS[h] matrix entry times input monomial PAIRS[m]."""
    assert len(x) == len(kappa) == 4
    products = [multiply(x[a], x[b]) for a, b in PAIRS]
    matrix = sp.zeros(216, 100)
    for h, (i, j) in enumerate(PAIRS):
        for m, product in enumerate(products):
            for target, kernel_index in ([(i, j)] if i == j else [(i, j), (j, i)]):
                for key, q in multiply(product, kappa[kernel_index]).items():
                    assert key in OUT_INDEX
                    matrix[54*target+OUT_INDEX[key], 10*h+m] += q
    return matrix


def matrix_polynomial(coefficients):
    assert len(coefficients) == 100
    matrix = sp.zeros(4)
    for h, (i, j) in enumerate(PAIRS):
        q = sum(coefficients[10*h+m]*X[a]*X[b] for m, (a, b) in enumerate(PAIRS))
        matrix[i, j] = matrix[j, i] = q
    return matrix


def direct_operator(W, kappa):
    """Independent SymPy substitution/expansion of all 100 columns.

    Does not use dictionary multiplication or coefficient_operator.
    """
    xx = [sum(W[i, n]*U**(2-j)*V**j*t**k
              for n, (j, k) in enumerate(INPUT_KEYS)) for i in range(4)]
    kk = [expression(q, 1) for q in kappa]
    substitution = dict(zip(X, xx))
    products = [(X[a]*X[b]).subs(substitution, simultaneous=True) for a, b in PAIRS]
    expanded = [[sp.Poly(sp.expand(q*k), t, U, V, domain=sp.QQ)
                 for k in kk] for q in products]
    matrix = sp.zeros(216, 100)
    for h, (i, j) in enumerate(PAIRS):
        for m in range(10):
            for target, source in ([(i, j)] if i == j else [(i, j), (j, i)]):
                polynomial = expanded[m][source]
                for (kt, ku, kv), coefficient in polynomial.terms():
                    if coefficient:
                        assert ku+kv == 5 and (kv, kt) in OUT_INDEX
                        matrix[54*target+OUT_INDEX[kv, kt], 10*h+m] = coefficient
    return matrix


def rational_mod(q, prime):
    q = sp.Rational(q)
    return int(q.p)*pow(int(q.q), -1, prime) % prime


def determinant_mod(matrix, prime=PRIME):
    """Exact determinant in F_p, retaining the original row/column order."""
    assert matrix.rows == matrix.cols and sp.isprime(prime)
    a = [[rational_mod(q, prime) for q in row] for row in matrix.tolist()]
    determinant = 1
    for i in range(matrix.rows):
        pivot = next((j for j in range(i, matrix.rows) if a[j][i]), None)
        if pivot is None:
            return 0
        if pivot != i:
            a[i], a[pivot] = a[pivot], a[i]
            determinant = -determinant
        value = a[i][i]
        determinant = determinant*value % prime
        inverse = pow(value, -1, prime)
        for j in range(i+1, matrix.rows):
            scale = a[j][i]*inverse % prime
            if scale:
                a[j] = [(x-scale*y) % prime for x, y in zip(a[j], a[i])]
    return determinant % prime


def modular_pivots(matrix, prime=PRIME):
    """Original indices of a nonzero minor over F_p; not an upper QQ bound."""
    assert sp.isprime(prime)
    a = [[rational_mod(q, prime) for q in row] for row in matrix.tolist()]
    tags = list(range(matrix.rows))
    rows, columns = [], []
    for c in range(matrix.cols):
        r = len(rows)
        pivot = next((i for i in range(r, matrix.rows) if a[i][c]), None)
        if pivot is None:
            continue
        a[r], a[pivot] = a[pivot], a[r]
        tags[r], tags[pivot] = tags[pivot], tags[r]
        inverse = pow(a[r][c], -1, prime)
        a[r] = [q*inverse % prime for q in a[r]]
        for i in range(r+1, matrix.rows):
            scale = a[i][c]
            if scale:
                a[i] = [(x-scale*y) % prime for x, y in zip(a[i], a[r])]
        rows.append(tags[r])
        columns.append(c)
        if len(rows) == matrix.rows:
            break
    return rows, columns


def exact_kernel(matrix, prime=PRIME):
    """Sandwich QQ rank by a nonzero modular minor and full rational kernels."""
    rows, columns = modular_pivots(matrix, prime)
    determinant = determinant_mod(matrix.extract(rows, columns), prime)
    assert determinant != 0
    basis = matrix.extract(rows, range(matrix.cols)).to_DM().nullspace().to_Matrix()
    kernel = [primitive(basis.row(i)) for i in range(basis.rows)]
    assert len(kernel) == matrix.cols-len(columns)
    assert all(matrix*sp.Matrix(v) == sp.zeros(matrix.rows, 1) for v in kernel)
    assert not kernel or sp.Matrix(kernel).rank() == len(kernel)
    return kernel, {"prime": prime, "rank": len(columns), "minor_rows": rows,
                   "minor_columns": columns, "determinant_mod_prime": determinant}


def fibre_coefficients(W, q):
    """Three coefficients on a ruling, for any number of input sections."""
    if q == sp.oo:
        return sp.Matrix([[W[i, INPUT_KEYS.index((j, 1+2*j))]
                           for j in range(3)] for i in range(W.rows)])
    return sp.Matrix([[sum(W[i, n]*q**k for n, (jj, k) in enumerate(INPUT_KEYS) if jj == j)
                       for j in range(3)] for i in range(W.rows)])
