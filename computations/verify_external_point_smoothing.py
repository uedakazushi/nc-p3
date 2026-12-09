#!/usr/bin/env python3
"""Point collisions and equivariant smoothing for a supplied exact Q(i) tensor.

Input JSON contains 256 exact Q(i) expressions in lexicographic order.
The fixed four coordinate point pairs must be part of the supplied frame.
Exact calculations check all singular support, local lengths, fixed points,
and the diagonal stabilizer. Modular calculations use BOTH adjacent rank
systems and all 40 negative-two-period tangent directions. Characteristic
zero lifting, smoothness, AS regularity and formal versality are separate
mathematical arguments; this certificate does not prove them alone.
No private coefficients, point ideals, or tensor rows are printed or stored.
"""

import argparse
import itertools
import json
from pathlib import Path

from flint import nmod_mat
import numpy as np
import sympy as s
from sympy.matrices.normalforms import smith_normal_form
from sympy.polys.matrices import DomainMatrix


def free_frame_jet(R, T, dRs, tensor, constants, prime):
    p = prime
    dim = T.ncols()
    w = np.array(tensor, dtype=np.int64).reshape((4,) * 4)
    # Solve local equations with original free coordinate u; record the second residual.
    models = []
    for c in (0, 1):
        inds = [j for j in range(4) if j != c]
        J = np.array(
            [
                [R[r, 4 * j + c] for j in inds] + [R[r, 4 * c + j] for j in inds]
                for r in range(6)
            ],
            dtype=np.int64,
        )
        for free in range(6):
            other = [j for j in range(6) if j != free]
            tab, rank = nmod_mat(J[:, other].T.tolist(), p).rref()
            if rank == 5:
                rows = [next(k for k in range(6) if tab[j, k]) for j in range(5)]
                break
        omit = next(j for j in range(6) if j not in rows)
        inv = np.array(
            nmod_mat(J[np.ix_(rows, other)].tolist(), p).inv().table(), dtype=np.int64
        )
        v1 = np.zeros(6, dtype=np.int64)
        v1[free] = 1
        v1[other] = -inv @ J[rows, free] % p
        h = np.array(
            [
                sum(
                    R[r, 4 * a + b] * v1[j] * v1[3 + k]
                    for j, a in enumerate(inds)
                    for k, b in enumerate(inds)
                )
                % p
                for r in range(6)
            ],
            dtype=np.int64,
        )
        v2 = np.zeros(6, dtype=np.int64)
        v2[other] = -inv @ h[rows] % p
        f2 = (J @ v2 + h)[omit] % p
        assert f2
        models.append((c, inds, J, free, other, rows, omit, inv, v1, f2))
    constraints = nmod_mat(constants, p)
    rhs = nmod_mat([[-int(m[-1])] for m in models] + [[0], [0]], p)
    tab, rank = nmod_mat(
        [list(a) + [int(rhs[j, 0])] for j, a in enumerate(constraints.table())], p
    ).rref()
    vector = [0] * dim
    for j in range(rank):
        pivot = next(k for k in range(dim) if tab[j, k])
        vector[pivot] = int(tab[j, dim])
    vector = nmod_mat([[x] for x in vector], p)
    assert constraints * vector == rhs
    pert = np.array((T * vector).table(), dtype=np.int64).reshape((4,) * 4)
    dR = (
        sum(
            (int(vector[j, 0]) * dRs[j] for j in range(dim)),
            np.zeros((6, 16), dtype=np.int64),
        )
        % p
    )
    pointcolumns = []
    for c, inds, J, free, other, rows, omit, inv, v1, f2 in models:
        vv = np.zeros((6, 4), dtype=np.int64)
        vv[:, 1] = v1

        def vals():
            xx = np.zeros((4, 4), dtype=np.int64)
            yy = xx.copy()
            xx[c, 0] = yy[c, 0] = 1
            xx[inds] = vv[:3]
            yy[inds] = vv[3:]
            ans = np.zeros((6, 4), dtype=np.int64)
            for a, b in itertools.product(range(4), repeat=2):
                product = np.convolve(xx[a], yy[b])[:4]
                ans = (ans + R[:, 4 * a + b, None] * product) % p
                ans[:, 2:] = (ans[:, 2:] + dR[:, 4 * a + b, None] * product[:2]) % p
            return ans

        for n in (2, 3):
            vv[other, n] = -inv @ vals()[rows, n] % p
        f3 = int(vals()[omit, 3])
        alpha = -f3 * pow(int(2 * f2), -1, p) % p
        vv[:, 2] = (vv[:, 2] + alpha * v1) % p
        for sign in (1, -1):
            even = np.zeros((3, 4), dtype=np.int64)
            odd = even.copy()
            even[0, c] = odd[0, c] = 1
            even[1, inds] = sign * v1[:3] % p
            odd[1, inds] = sign * v1[3:] % p
            even[2, inds] = vv[:3, 2]
            odd[2, inds] = vv[3:, 2]
            pointcolumns.append((even, odd))
    words = list(itertools.product(range(4), repeat=4))
    index = {q: j for j, q in enumerate(words)}
    exchange = (1, 0, 3, 2)
    representatives = [
        q
        for q in words
        if q < q[2:] + q[:2]
        and not (
            q[0] == q[1]
            or q[2] == q[3]
            or q[2] == exchange[q[1]]
            or q[0] == exchange[q[3]]
        )
    ]
    assert len(representatives) == 38
    layers = []
    even = np.stack([v[0] for v in pointcolumns], axis=2)
    odd = np.stack([v[1] for v in pointcolumns], axis=2)
    for n in range(3):
        value = np.zeros((4,) * 4, dtype=np.int64)
        for degrees in itertools.product(range(3), repeat=4):
            if sum(degrees) == n:
                value = (
                    value
                    + np.einsum(
                        "ijkl,ia,jb,kc,ld->abcd",
                        w,
                        even[degrees[0]],
                        odd[degrees[1]],
                        even[degrees[2]],
                        odd[degrees[3]],
                        optimize=True,
                    )
                ) % p
        if n == 2:
            value = (
                value
                + np.einsum(
                    "ijkl,ia,jb,kc,ld->abcd",
                    pert,
                    even[0],
                    odd[0],
                    even[0],
                    odd[0],
                    optimize=True,
                )
            ) % p
        assert np.all((value + value.transpose(2, 3, 0, 1)) % p == 0)
        assert all(
            value[q] == 0
            for q in words
            if q[0] == q[1]
            or q[2] == q[3]
            or q[2] == exchange[q[1]]
            or q[0] == exchange[q[3]]
        )
        layers.append(value)
    for j, degree in zip((32, 4, 7, 11, 28), (1, 2, 1, 2, 1)):
        assert int(layers[degree][representatives[j]]) != 0
    # The neutral9x9 base in the common-congruence reduction has rank6
    # along this same arc. All constant terms vanish, so the coefficients
    # through degree4 of its cubic6-Pfaffians are determined by the2-jet:
    # an unknown order3 entry could first contribute in degree5.
    from flint import nmod_poly
    assert np.all(layers[0] == 0)
    matrices = [value.reshape(16,16) for value in layers]
    rest = (1,2,3,4,6,8,12,13,14)
    def pfaffian_jet(indices):
        if not indices:
            return nmod_poly([1],p)
        total = nmod_poly([],p)
        for j in range(1,len(indices)):
            entry = nmod_poly([int(matrix[indices[0],indices[j]]) for matrix in matrices],p)
            remaining = indices[1:j]+indices[j+1:]
            total += (-1)**(j+1)*entry*pfaffian_jet(remaining)
        return total
    base_minor = None
    for selected in itertools.combinations(rest,6):
        polynomial = pfaffian_jet(selected)
        for degree in (3,4):
            if polynomial[degree]:
                base_minor = (selected,degree)
                break
        if base_minor:
            break
    assert base_minor is not None
    # The same arc enters the Grassmann base chart: z9,z37 start in
    # degree1, and delta=z7*z28-z11*z16 has nonzero degree2 since
    # z7,z28 start in degree1 whereas z11 starts in degree2.
    for j in (9,37):
        assert int(layers[1][representatives[j]]) != 0
    assert int(layers[1][representatives[11]]) == 0
    delta = (
        nmod_poly([int(v[representatives[7]]) for v in layers],p)
        * nmod_poly([int(v[representatives[28]]) for v in layers],p)
        - nmod_poly([int(v[representatives[11]]) for v in layers],p)
        * nmod_poly([int(v[representatives[16]]) for v in layers],p)
    )
    assert delta[2] != 0
    return {
        "coordinate_indices": [32, 4, 7, 11, 28],
        "nonzero_modular_coefficient_degrees": [1, 2, 1, 2, 1],
        "all_frame_zero_conditions_through_degree_two": True,
        "all_constant_frame_coefficients_zero": True,
        "neutral_base_six_pfaffian_rows": list(base_minor[0]),
        "neutral_base_nonzero_coefficient_degree": base_minor[1],
        "grassmann_chart_coordinate_indices": [9,37],
        "grassmann_chart_coordinate_degrees": [1,1],
        "grassmann_chart_delta_degree": 2,
        "scope": "Modular2-jet nonvanishing. A smooth characteristic-zero lift with the prescribed four local constant terms is required separately.",
    }


def certificate(D, p, i):
    assert len(D["tensor"]) == 256
    assert all(
        not s.sympify(z).free_symbols and not s.sympify(z).has(s.Float)
        for z in D["tensor"]
    )
    coefficients = [s.sympify(z) for z in D["tensor"]]
    cyclic_words = list(itertools.product(range(4), repeat=4))
    cyclic_index = {q: j for j, q in enumerate(cyclic_words)}
    first = next(j for j, z in enumerate(coefficients) if z)
    phase = s.cancel(
        coefficients[cyclic_index[cyclic_words[first][1:] + cyclic_words[first][:1]]]
        / coefficients[first]
    )
    assert phase in (s.I, -s.I)
    assert all(
        s.expand(coefficients[cyclic_index[q[1:] + q[:1]]] - phase * z) == 0
        for q, z in zip(cyclic_words, coefficients)
    )
    F = s.QQ_I
    W = DomainMatrix(
        [
            [F.from_sympy(s.sympify(z)) for z in D["tensor"][16 * j : 16 * j + 16]]
            for j in range(16)
        ],
        (16, 16),
        F,
    )
    RDM, piv = W.transpose().rref()
    RR = RDM.extract(range(6), range(16)).to_Matrix()
    u = s.Symbol("u")
    exact_orders = []
    tangent_pairs = []
    for c in range(4):
        inds = [j for j in range(4) if j != c]
        v = s.symbols("v:6")
        xx = [s.S.One if j == c else v[inds.index(j)] for j in range(4)]
        yy = [s.S.One if j == c else v[3 + inds.index(j)] for j in range(4)]
        eq = s.Matrix(
            [
                sum(
                    RR[r, 4 * a + b] * xx[a] * yy[b]
                    for a, b in itertools.product(range(4), repeat=2)
                )
                for r in range(6)
            ]
        )
        J = eq.jacobian(v).subs(dict.fromkeys(v, 0))
        assert J.rank() == 5
        direction = J.nullspace()[0]
        left, right = s.zeros(4, 1), s.zeros(4, 1)
        for j, k in enumerate(inds):
            left[k], right[k] = direction[j], direction[3 + j]
        tangent_pairs.append((left, right))
        for free in range(6):
            other = [j for j in range(6) if j != free]
            rows = list(J[:, other].T.rref()[1])
            if len(rows) == 5:
                break
        omitted = next(j for j in range(6) if j not in rows)
        inv = J.extract(rows, other).inv()
        series = [s.S.Zero] * 6
        series[free] = u
        for n in range(1, 5):
            subs = dict(zip(v, series))
            rhs = s.Matrix([s.expand(eq[r].subs(subs)).coeff(u, n) for r in rows])
            coef = -inv * rhs
            for j, a in zip(other, coef):
                series[j] += s.expand(a) * u**n
        result = s.Poly(s.expand(eq[omitted].subs(dict(zip(v, series)))), u)
        order = next(n for n in range(1, 5) if s.expand(result.nth(n)) != 0)
        exact_orders.append(order)
    assert exact_orders == [2, 2, 4, 4]
    for a, b in itertools.combinations(range(4), 2):
        for position in range(2):
            determinant = s.Matrix.hstack(
                s.eye(4)[:, a],
                tangent_pairs[a][position],
                s.eye(4)[:, b],
                tangent_pairs[b][position],
            ).det()
            assert s.expand(determinant) != 0
    assert s.isprime(p) and 3 < p < 1000000 and (i * i + 1) % p == 0

    def residue(a):
        a = s.expand(F.to_sympy(a) if not isinstance(a, s.Expr) else a)
        re, im = a.as_real_imag()
        rr = s.Rational(re)
        ii = s.Rational(im)
        return (
            int(rr.p) * pow(int(rr.q), -1, p) + i * int(ii.p) * pow(int(ii.q), -1, p)
        ) % p

    w = [residue(s.sympify(z)) for z in D["tensor"]]
    words = list(itertools.product(range(4), repeat=4))
    ix = {q: j for j, q in enumerate(words)}
    L = []
    for axes in [(0, 1, 2, 3), (1, 2, 3, 0)]:
        M = nmod_mat(
            16, 16, [w[ix[tuple(q[axes.index(j)] for j in range(4))]] for q in words], p
        )
        U, n = M.transpose().nullspace()
        V, m = M.nullspace()
        assert n == m == 10
        L.extend(
            [
                [
                    int(
                        U[4 * q[axes[0]] + q[axes[1]], a]
                        * V[4 * q[axes[2]] + q[axes[3]], b]
                    )
                    for q in words
                ]
                for a, b in itertools.product(range(10), repeat=2)
            ]
        )
    L = nmod_mat(L, p)
    columns = []
    seen = set()
    for q in words:
        r = q[2:] + q[:2]
        if q in seen:
            continue
        seen.update([q, r])
        if q == r:
            continue
        col = [0] * 256
        col[ix[q]] = 1
        col[ix[r]] = -1
        columns.append(col)
    C = nmod_mat(columns, p).transpose()
    K, dim = (L * C).nullspace()
    assert dim == 40
    T = C * nmod_mat([[int(K[j, k]) for k in range(dim)] for j in range(120)], p)
    cut = nmod_mat(16, 16, w, p).transpose()
    tab, rank = cut.transpose().rref()
    rowids = [next(k for k in range(16) if tab[j, k]) for j in range(6)]
    N = nmod_mat([[int(cut[j, k]) for k in range(16)] for j in rowids], p)
    tab, rank = N.rref()
    pivs = [next(k for k in range(16) if tab[j, k]) for j in range(6)]
    B = nmod_mat([[int(N[j, k]) for k in pivs] for j in range(6)], p)
    Binv = B.inv()
    R = Binv * N
    dRs = []
    for a in range(dim):
        delta = nmod_mat(16, 16, [int(T[j, a]) for j in range(256)], p).transpose()
        dN = nmod_mat([[int(delta[j, k]) for k in range(16)] for j in rowids], p)
        dB = nmod_mat([[int(dN[j, k]) for k in pivs] for j in range(6)], p)
        dRs.append(np.array((Binv * (dN - dB * R)).table(), dtype=np.int64))
    R = np.array(R.table(), dtype=np.int64)
    out = []
    constants = []
    orders = []
    for c in range(4):
        inds = [j for j in range(4) if j != c]
        J = np.array(
            [
                [R[r, 4 * j + c] for j in inds] + [R[r, 4 * c + j] for j in inds]
                for r in range(6)
            ],
            dtype=np.int64,
        )
        for free in range(6):
            other = [j for j in range(6) if j != free]
            tmp, rank = nmod_mat(J[:, other].T.tolist(), p).rref()
            if rank == 5:
                rows = [next(k for k in range(6) if tmp[j, k]) for j in range(5)]
                break
        omitted = next(j for j in range(6) if j not in rows)
        inv = np.array(
            nmod_mat(J[np.ix_(rows, other)].tolist(), p).inv().table(), dtype=np.int64
        )
        vv = np.zeros((6, 5), dtype=np.int64)
        vv[free, 1] = 1

        def values(A):
            xx = np.zeros((4, 5), dtype=np.int64)
            yy = xx.copy()
            xx[c, 0] = yy[c, 0] = 1
            xx[inds] = vv[:3]
            yy[inds] = vv[3:]
            ans = np.zeros((6, 5), dtype=np.int64)
            for a, b in itertools.product(range(4), repeat=2):
                ans = (ans + A[:, 4 * a + b, None] * np.convolve(xx[a], yy[b])[:5]) % p
            return ans

        for n in range(1, 5):
            vv[other, n] = -inv @ values(R)[rows, n] % p
        f = values(R)[omitted]
        order = next(n for n in range(1, 5) if f[n])
        orders.append(order)
        # Jacobian along the solved arc; left nullvector on the five eliminated columns.
        xx = np.zeros((4, 5), dtype=np.int64)
        yy = xx.copy()
        xx[c, 0] = yy[c, 0] = 1
        xx[inds] = vv[:3]
        yy[inds] = vv[3:]
        JJ = np.zeros((6, 6, 5), dtype=np.int64)
        for r, j in itertools.product(range(6), range(3)):
            JJ[r, j] = (
                sum(
                    (R[r, 4 * inds[j] + b] * yy[b] for b in range(4)),
                    np.zeros(5, dtype=np.int64),
                )
                % p
            )
            JJ[r, 3 + j] = (
                sum(
                    (R[r, 4 * a + inds[j]] * xx[a] for a in range(4)),
                    np.zeros(5, dtype=np.int64),
                )
                % p
            )
        lam = np.zeros((6, 5), dtype=np.int64)
        lam[omitted, 0] = 1
        for n in range(order - 1):
            rhs = JJ[omitted, other, n].copy()
            for k in range(1, n + 1):
                rhs = (
                    rhs + lam[rows, n - k] @ JJ[np.ix_(rows, other, [k])][:, :, 0]
                ) % p
            lam[rows, n] = -rhs @ inv % p
        block = []
        for dr in dRs:
            df = values(dr)
            res = (
                sum(
                    (np.convolve(lam[r], df[r])[: order - 1] for r in range(6)),
                    np.zeros(order - 1, dtype=np.int64),
                )
                % p
            )
            block.append(res.tolist())
        block = np.array(block, dtype=np.int64).T.tolist()
        out += block
        constants.append(block[0])
        assert nmod_mat(block, p).rank() == order // 2
    assert orders == exact_orders
    assert nmod_mat(out, p).rank() == 6 and nmod_mat(constants, p).rank() == 4

    frame_jet = free_frame_jet(R, T, dRs, w, constants, p)
    # Exact fixed-point scheme: R and its transpose span all off-diagonal words.
    reverse = s.Matrix(6, 16, lambda r, j: RR[r, 4 * (j % 4) + j // 4])
    assert RR.col_join(reverse).rank() == 12
    assert all(RR[r, 5 * j] == 0 for r in range(6) for j in range(4))
    # Exact singular support on every FULL affine projective chart.
    x = s.symbols("x:4")
    evaluation = s.Matrix(
        6, 4, lambda a, b: sum(RR[a, 4 * j + b] * x[j] for j in range(4))
    )
    minors = [
        s.Poly(evaluation[list(a), :].det(method="domain-ge"), *x, domain=F).as_expr()
        for a in itertools.combinations(range(6), 4)
    ]
    for c in range(4):
        variables = [z for z in x if z != x[c]]
        gb = s.groebner([f.subs(x[c], 1) for f in minors], *variables, domain=F)
        assert gb.is_zero_dimensional
        jac = s.Matrix(list(gb)).jacobian(variables)
        singular = s.groebner(
            list(gb)
            + [
                s.expand(jac[list(a), :].det())
                for a in itertools.combinations(range(len(gb)), 3)
            ],
            *variables,
            domain=F
        )
        assert all(singular.reduce(z**3)[1] == 0 for z in variables)
        assert all(f.subs(dict.fromkeys(variables, 0)) == 0 for f in singular)
    # The full four-position projective diagonal stabilizer has character lattice Z^12.
    support = [q for q, z in zip(words, D["tensor"]) if s.sympify(z) != 0]
    weights = [
        s.Matrix([int(q[j] == a) for j in range(4) for a in range(3)]) for q in support
    ]
    weight_matrix = s.Matrix.hstack(*[v - weights[0] for v in weights[1:]]).T
    smith = smith_normal_form(weight_matrix, domain=s.ZZ)
    assert all(abs(smith[j, j]) == 1 for j in range(12))
    # Verify that the point deformation map kills the entire two-position orbit.
    orbit = nmod_mat(
        [
            [
                sum(
                    w[ix[q[:slot] + (b,) + q[slot + 1 :]]] if q[slot] == a else 0
                    for slot in (parity, parity + 2)
                )
                for parity in range(2)
                for a, b in itertools.product(range(4), repeat=2)
            ]
            for q in words
        ],
        p,
    )
    assert orbit.rank() == 31
    tr, rank = T.transpose().rref()
    indices = [next(k for k in range(256) if tr[j, k]) for j in range(dim)]
    block = nmod_mat([[int(T[j, k]) for k in range(dim)] for j in indices], p)
    coordinates = block.inv() * nmod_mat(
        [[int(orbit[j, k]) for k in range(32)] for j in indices], p
    )
    assert T * coordinates == orbit
    assert nmod_mat(out, p) * coordinates == nmod_mat(8, 32, p)
    return {
        "coefficient_field": "Q(i)",
        "prime": p,
        "i_residue": i,
        "exact_coordinate_local_lengths": exact_orders,
        "all_six_pairs_of_tangent_lines_skew_in_both_projections": True,
        "exact_singular_support": "Only the four coordinate points, checked on all full affine charts",
        "fixed_two_step_scheme": "Four reduced coordinate pairs; R + R^op has rank12",
        "diagonal_stabilizer_smith_invariants": [1] * 12,
        "negative_two_affine_tangent_dimension": dim,
        "two_position_orbit_dimension": 31,
        "local_equivariant_smoothing_ranks": [1, 1, 2, 2],
        "total_smoothing_rank": 6,
        "four_constant_terms_rank": 4,
        "smoothing_map_annihilates_orbit": True,
        "common_quantum_frame_jet": frame_jet,
        "scope": "Exact local point data plus modular tangent certificate. The full indexed group, "
        "characteristic-zero versality, and generic reduced20/free involution conclusions "
        "require the separate smoothness, odd-group, and finite-flat arguments.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True)
    parser.add_argument("--prime", type=int, default=97)
    parser.add_argument("--i-residue", type=int, default=22)
    args = parser.parse_args()
    print(
        json.dumps(
            {
                "status": "PASS",
                **certificate(
                    json.loads(Path(args.input).read_text()), args.prime, args.i_residue
                ),
            },
            indent=2,
        )
    )
