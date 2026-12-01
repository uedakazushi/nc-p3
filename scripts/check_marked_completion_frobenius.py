#!/usr/bin/env python3
"""Exact finite-dimensional checks for the marked completion criterion.

2026-12-02 / v4. Reconstruct the normal-form tensor and its relation windows,
then check centralizers, cubic intersections, the Frobenius dimensions and
pairing ranks, and the general quartic identity dim(A_4)=34+dim(K) on samples
both inside and outside the scalar-centralizer locus.
The general theorem and the Tor identity are proved in
sections/marked_completion_frobenius.tex. This script does not compute Tor
independently, prove the general theorem from samples, or certify Koszul/AS.

    python scripts/check_marked_completion_frobenius.py

Add --source to reconstruct the existing rectangular obstruction fixture
and verify its exact change of basis. This optional provenance check uses
its original generator, which additionally requires python-flint.
Add --quintic to mark the existing degree-five obstruction, verify all four
one-dimensional completion kernels, and exhibit a nonfinite edge fiber.
The --quintic check itself uses only the usual SymPy dependencies.
"""

import argparse
from fractions import Fraction
from itertools import product
from pathlib import Path
import sys

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'computations'))
from frobenius_tensor import (
    exact_rank, flatten, insertion_columns, normalized, nullspace_sparse,
    orthogonal_windows, reconstructed_windows, rotate,
)
from check_finite_edge_completion_moment import (
    INDEX, SL3, commutator, companion_operator, unit,
)
from tensor_symmetrization import act_factor, encode


def normal_form_tensor(G, F, Q, P):
    """Construct w with star coordinate 0, using the stated normal form."""
    assert all(sp.trace(M) == 0 for triple in (G, F, Q, P) for M in triple)
    assert all(commutator(G[a], F[c])[b, d] + commutator(Q[b], P[d])[a, c] == 0
               for a, b, c, d in INDEX)
    tensor = {}

    def put(word, value):
        if value:
            index = sum(letter * 4 ** (3-i) for i, letter in enumerate(word))
            tensor[index] = Fraction(value)

    for b, d in product(range(3), repeat=2):
        put((0, b+1, 0, d+1), int(b == d))
    for a, c in product(range(3), repeat=2):
        put((a+1, 0, c+1, 0), int(a == c))
    for a, b, c in product(range(3), repeat=3):
        put((0, a+1, b+1, c+1), F[b][a, c])
        put((a+1, b+1, 0, c+1), G[a][b, c])
        put((a+1, 0, b+1, c+1), P[c][a, b])
        put((a+1, b+1, c+1, 0), Q[b][a, c])
    for a, b, c, d in INDEX:
        put((a+1, b+1, c+1, d+1), (G[a]*F[c])[b, d] + (Q[b]*P[d])[a, c])
    return tensor


def traceless_centralizer_dimension(triple):
    operator = sp.Matrix.hstack(*[
        sp.Matrix.vstack(*(commutator(H, M).reshape(9, 1) for M in triple))
        for H in SL3])
    return 8 - operator.rank()


def rotate_completion(G, F, Q, P):
    """Reading w from the next factor sends (G,F,Q,P) to (Q^T,P^T,F,G)."""
    return tuple(M.T for M in Q), tuple(M.T for M in P), F, G


def quartic_obstruction_sample():
    """Existing shape-112 antidiagonal sample, expressed in the marked chart.

    Source: verify_rectangle_antidiagonal_obstruction.py, via
    completed(112,t,b,c,A,B,C,D) at (1,1,-1,1,1,2,1).
    This is a new kernel description of an existing obstruction example.
    """
    G = (sp.Matrix([[5, 6, 0], [-6, -7, 0], [0, 0, 2]]) / 6,
         sp.Matrix([[0, 0, -1], [0, 0, 1], [-2, -2, 0]]) / 2,
         sp.Matrix([[0, 0, 0], [0, 0, -1], [-2, -4, 0]]) / 2)
    F = (-G[0]/2, -G[2], -G[1]+2*G[2])
    Q = (sp.Matrix([[0, 0, 2], [1, 0, 0], [0, 0, 0]]) / 2,
         sp.Matrix([[0, 2, -2], [1, 0, 0], [1, 0, 0]]) / 2,
         sp.Matrix([[2, 0, 0], [0, 5, -6], [0, 6, -7]]) / 6)
    P = (2*Q[0]+Q[1], 3*Q[0]+2*Q[1],
         sp.Matrix([[-2, 0, 0], [0, -1, -2], [0, -2, 3]]) / 4)
    return G, F, Q, P


def check_rectangle_nonfinite():
    """Two exact line fibers in edge1 of the existing quartic obstruction."""
    G, F, Q, P = quartic_obstruction_sample()
    windows = reconstructed_windows(normal_form_tensor(G, F, Q, P))
    u = sp.symbols('u')
    for sign in (1, -1):
        ell = sp.Matrix([[1, 1-sign*u, u]])
        z = sp.Matrix([1, sign, sp.Rational(sign, 2)])
        F_z = sum((z[c]*F[c] for c in range(3)), sp.zeros(3))
        Q_ell = sum((ell[b]*Q[b] for b in range(3)), sp.zeros(3))
        mu, lam = sp.Rational(1, 12), sign-u/6
        assert sp.simplify(ell*F_z-mu*ell) == sp.zeros(1, 3)
        assert sp.simplify(Q_ell*z-lam*z) == sp.zeros(3, 1)
        left, right = [-lam, *ell], [-mu, *z]
        assert all(sp.expand(sum(value*left[a]*right[b]
                                 for (a, b), value in relation.items())) == 0
                   for relation in windows[1])
    print('PASS existing quartic obstruction: two symbolic P1 fibers in edge1; '
          'it is not a four-finite example.', flush=True)


def check_rectangle_source():
    """Reuse the original input; store only the four rational basis changes."""
    from verify_parallel_invertible_rectangles import completed
    raw = completed(112, 1, 1, -1, 1, 1, 2, 1)
    tensor = {encode(word): Fraction(value) for word, value in raw.items() if value}
    # First rows are the selected four-cycle of points. Remaining rows include
    # opposite-Gram normalization and the unique trace-zero lift corrections.
    frames = (
        sp.Matrix([[6, -6, 0, 0], [5, 1, 0, 0], [0, 0, 6, 0], [0, 0, 0, 6]]) / 6,
        sp.Matrix([[0, 0, 6, 6], [6, 0, 0, 0], [0, 6, 0, 0], [0, 0, -1, 5]]) / 6,
        sp.Matrix([[-12, 12, 0, 0], [5, 1, 0, 0], [0, 0, 0, 12], [0, 0, 12, -24]]) / 12,
        sp.Matrix([[0, 0, 4, 4], [4, 8, 0, 0], [8, 12, 0, 0], [0, 0, -1, -3]]) / 4,
    )
    assert [frame.det() for frame in frames] == [1, 1, sp.Rational(1, 2), sp.Rational(1, 2)]
    for axis, frame in enumerate(frames):
        tensor = act_factor(tensor, frame, axis)
    assert tensor == normal_form_tensor(*quartic_obstruction_sample())
    print('PASS existing rectangle provenance: the four rational basis changes '
          'recover the marked normal-form tensor exactly.', flush=True)


def check_quintic_source():
    """Reuse tensor_at(0); retain only its four rational marking frames."""
    from verify_nonkoszul_boundary import tensor_at
    tensor = tensor_at(0)
    # First rows are the selected four-cycle; the other rows normalize the
    # opposite pairings and choose the unique trace-zero lifts.
    frames = (
        sp.Matrix([[0, 2, -2, 0], [2, 0, 0, 0], [0, 1, 1, 0], [0, 0, 0, 2]]) / 2,
        sp.Matrix([[0, -6, -6, 6], [6, 2, 2, -2], [0, -3, 3, 3], [0, 0, 0, 6]]) / 6,
        sp.Matrix([[0, -2, 2, 0], [1, 0, 0, 0], [-2, -1, -1, -6], [0, 0, 0, 2]]) / 2,
        sp.Matrix([[0, -12, -12, 12], [3, 1, 1, 2], [0, 12, -12, 0], [3, -5, 7, -4]]) / 12,
    )
    assert [frame.det() for frame in frames] == [-1, 1, -sp.Rational(1, 2), sp.Rational(1, 4)]
    for axis, frame in enumerate(frames):
        tensor = act_factor(tensor, frame, axis)

    def coefficient(a, b, c, d):
        return tensor.get(encode((a, b, c, d)), 0)

    G = tuple(sp.Matrix(3, 3, lambda b, d: coefficient(a+1, b+1, 0, d+1))
              for a in range(3))
    F = tuple(sp.Matrix(3, 3, lambda b, d: coefficient(0, b+1, c+1, d+1))
              for c in range(3))
    Q = tuple(sp.Matrix(3, 3, lambda a, c: coefficient(a+1, b+1, c+1, 0))
              for b in range(3))
    P = tuple(sp.Matrix(3, 3, lambda a, c: coefficient(a+1, 0, c+1, d+1))
              for d in range(3))
    completion = G, F, Q, P
    assert normal_form_tensor(*completion) == tensor
    assert sp.Matrix(4, 4, lambda b, d: coefficient(0, b, 0, d)).rank() == 3
    assert sp.Matrix(4, 4, lambda a, c: coefficient(a, 0, c, 0)).rank() == 3
    print('PASS existing quintic provenance: exact rational marking frames, '
          'opposite pairing ranks 3, and normal-form reconstruction.', flush=True)
    assert check_sample('existing quintic obstruction', completion, [4]*4) == (
        [1]*4, [35]*4)
    windows = reconstructed_windows(tensor)
    quintics = [1024-exact_rank(insertion_columns(windows, start, 5))
                for start in range(4)]
    assert quintics == [63, 56, 56, 56]
    print(f'PASS existing quintic obstruction: dim(A_5)={quintics}; '
          'the degree-five Koszul necessary value is 56 at every cut.', flush=True)

    assert F[2] == sp.zeros(3)
    assert all(M[0, 2] == M[1, 2] == 0 for M in Q)
    ell = sp.Matrix(sp.symbols('ell0:3'))
    eigenvalue = sum(ell[b]*Q[b][2, 2] for b in range(3))
    left, right = sp.Matrix([-eigenvalue, *ell]), sp.Matrix([0, 0, 0, 1])
    assert all(sp.expand(sum(value*left[a]*right[b] for (a, b), value in r.items())) == 0
               for r in windows[1])
    print('PASS scope control: the second edge contains the projective plane '
          '([-lambda(ell):ell],[0:e3]). This existing example does not lie '
          'in the four-finite-edge residual locus.', flush=True)


def check_sample(name, completion, expected_cubic):
    G, F, Q, P = completion
    tensor = normal_form_tensor(*completion)
    singles = [flatten(tensor, (i,)) for i in range(4)]
    adjacent = [flatten(tensor, (i, (i+1) % 4)) for i in range(4)]
    assert singles == [4]*4 and adjacent == [6]*4
    windows = reconstructed_windows(tensor)
    assert [len(window) for window in windows] == [6]*4
    # At the starred point pair, these are the six affine linear terms.
    # Full rank proves that each marked edge point is reduced and isolated;
    # this does not assert that the entire edge is finite.
    for window in windows:
        assert all(relation.get((0, 0), 0) == 0 for relation in window)
        point_jacobian = sp.Matrix([
            [r.get((a+1, 0), 0) for a in range(3)]
            + [r.get((0, b+1), 0) for b in range(3)] for r in window])
        assert point_jacobian.rank() == 6
    dual = orthogonal_windows(windows)
    centralizers = [traceless_centralizer_dimension(T) for T in (Q, F, P, G)]
    cubic = [len(nullspace_sparse(insertion_columns(dual, i, 3), 64))
             for i in range(4)]
    assert cubic == [4+c for c in centralizers] == expected_cubic
    print(f'PASS {name}: singleton ranks {singles}; adjacent ranks {adjacent}; '
          f'c_(Q,F,P,G)={centralizers}; cubic dimensions {cubic}.', flush=True)

    kernels, quartics = [], []
    rotated = completion
    for start in range(4):
        # This also checks the cyclic convention before computing K at each cut.
        rotated_tensor = normal_form_tensor(*rotated)
        assert normalized(rotated_tensor) == rotate(tensor, start)
        _, next_F, next_Q, _ = rotated
        kernel = 48 - companion_operator(next_F, next_Q).rank()
        quartic = 256 - exact_rank(insertion_columns(windows, start, 4))
        assert quartic == 34 + kernel, (name, start, quartic, kernel)
        kernels.append(kernel)
        quartics.append(quartic)
        if centralizers == [0]*4:
            top = nullspace_sparse(insertion_columns(dual, start, 4), 256)
            fifth = nullspace_sparse(insertion_columns(dual, start, 5), 1024)
            assert len(top) == 1 and not fifth
            assert normalized(top[0]) == rotate(tensor, start)
        rotated = rotate_completion(*rotated)
    print(f'PASS {name}: the general quartic identity at all four cuts; '
          f'dim(K)={kernels}; dim(A_4)={quartics}.', flush=True)
    if centralizers == [0]*4:
        print(f'PASS {name}: all four dual windows have dimensions 1,4,6,4,1,0 '
              'in degrees 0..5; the top tensor and pairing ranks agree.', flush=True)
    else:
        print(f'PASS {name}: the cubic dimensions exclude standard 14641 Frobenius type.',
              flush=True)
    return kernels, quartics


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', action='store_true',
                        help='also verify the original rectangle source (requires python-flint)')
    parser.add_argument('--quintic', action='store_true',
                        help='also mark the existing quintic obstruction and check its nonfinite fiber')
    args = parser.parse_args()
    J = (unit(1, 2)-unit(2, 1), unit(2, 0)-unit(0, 2), unit(0, 1)-unit(1, 0))
    assert check_sample('skew control', (J, J, J, tuple(-M for M in J)), [4]*4) == (
        [1]*4, [35]*4)
    H, zero = sp.diag(1, 1, -2), sp.zeros(3)
    boundary = (
        (H, zero, zero),
        (sp.diag(-1, 0, 1), unit(0, 1)+unit(1, 2), unit(2, 0)),
        (zero, sp.diag(1, -2, 1), H),
        (unit(0, 2), zero, -unit(0, 1)),
    )
    check_sample('nonfinite boundary', boundary, [6, 4, 6, 8])
    assert check_sample('existing quartic obstruction', quartic_obstruction_sample(), [4]*4) == (
        [2]*4, [36]*4)
    check_rectangle_nonfinite()
    if args.source:
        check_rectangle_source()
    if args.quintic:
        check_quintic_source()
    print('All computations use exact rational arithmetic. SCOPE: sampled tensor, '
          'intersection, pairing, and quotient ranks; no independent Tor computation, '
          'general theorem certification, exhaustive edge description, or positive '
          'Koszul/AS certification.')


if __name__ == '__main__':
    main()
