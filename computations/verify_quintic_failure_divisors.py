"""First-order quintic tests on four smooth finite windows modulo 1009."""

import numpy as np
from itertools import combinations, permutations
from verify_opposite_root_triple_octics import monomials
import verify_two_mark_dominance as two
from verify_two_mark_dominance import mat, ker, inv
from verify_finite_axis_forms import binary, sp
from verify_binary_component_crossing import reduced

from verify_axis_quartic_pencil import quartic_sample
from verify_trisecant_middle_simple_obstruction import common_quadric_data

p = 1009


def tangent(w):
    rows = []
    for i in range(2):
        perm = np.roll(np.arange(4), -i)
        a = w.transpose(perm).reshape(16, 16)
        b = np.kron(ker(a.T), ker(a)).T.reshape(-1, 4, 4, 4, 4)
        rows.extend(b.transpose([0] + list(1 + np.argsort(perm))).reshape(-1, 256))
    return ker(np.stack(rows)).T.reshape(-1, 4, 4, 4, 4)


def edge(w, t, i):
    rot = np.roll(np.arange(4), -i)
    m = w.transpose(rot).reshape(16, 16)
    assert mat(m).rank() == 6
    sel = []
    for j in range(16):
        if mat(m[:, sel + [j]]).rank() > len(sel):
            sel.append(j)
    r = np.vstack([m[None], t.transpose([0] + list(1 + rot)).reshape(-1, 16, 16)])[:, :, sel]
    return r.transpose(0, 2, 1).reshape(-1, 6, 4, 4)


def quintic(r):
    q, h = monomials(4), monomials(5)
    grad = np.zeros((4, 35, 56), int)
    for j, b in enumerate(h):
        for a in range(4):
            if a in b:
                k = list(b)
                k.remove(a)
                grad[a, q.index(tuple(k)), j] = b.count(a)
    # evaluate at a 35-element grid; interpolate the minors and their first variations
    pts = np.array([[1] + [v.count(i) for i in (1, 2, 3)] for v in q])
    back = inv(np.stack([pts[:, v].prod(1) for v in q], axis=1))
    line = np.einsum("drij,li->dlrj", r, pts) % p
    minors = []
    for a in combinations(range(6), 4):
        y = np.zeros((len(r), len(q)), int)
        for b in permutations(range(4)):
            sign = (-1) ** sum(b[i] > b[j] for i, j in combinations(range(4), 2))
            e = line[:, :, a, b]
            z = e[0].prod(-1)
            dz = sum(
                e[0, :, [j for j in range(4) if j != k]].prod(0) * e[1:, :, k] for k in range(4)
            )
            y[0] += sign * z
            y[1:] += sign * dz
        minors.append(y % p @ back.T % p)
    m = np.stack(minors, axis=-1)
    coeff = np.column_stack([grad.reshape(140, 56), np.kron(np.eye(4, dtype=int), m[0])])
    h = ker(coeff)
    assert mat(m[0]).rank() == 15
    if h.shape[1] == 0:
        return 0, None
    assert h.shape[1] == 1
    dif = (m[1:] @ h[56:].reshape(4, 15).T).transpose(0, 2, 1).reshape(len(r) - 1, 140)
    obs = dif % p @ ker(coeff.T) % p
    return 1, obs


def check(w, expected, fixed=None):
    w = reduced(w).reshape([4] * 4)
    v = tangent(w)
    assert len(v) == 76
    if fixed is not None:
        # Fixed-axis directions before restoring the two frames.
        assert np.array_equal(w, w.swapaxes(0, 2))
        pos = ker((v - v.swapaxes(1, 3)).reshape(76, -1).T)
        assert pos.shape[1] == 60
    obs = []
    for i in range(4):
        h, o = quintic(edge(w, v, i))
        assert h == int(i in expected)
        if o is not None:
            assert mat(o).rank() == 1
            obs.append(o)
    all_rows = np.hstack(obs)
    assert mat(all_rows).rank() == len(expected)
    if fixed is not None:
        assert mat(pos.T @ all_rows).rank() == fixed
    print("quintic slots", expected, "independent at tangent dimension 76, fixed-axis rank", fixed)


def main():
    two.p = p
    check(common_quadric_data()[0], [3])
    check(
        binary(
            sp.Matrix(
                6, 4, [2, 0, 7, 5, 1, 2, 11, 2, 4, -4, 2, 7, 3, 9, 1, 3, 0, 7, 4, 1, 0, -1, 0, 4]
            )
        ),
        [3],
        1,
    )
    check(quartic_sample()[0], [0, 2], 1)
    check(
        binary(
            sp.Matrix(
                6, 4, [2, 3, 0, 5, 1, -4, 0, 2, 4, 1, 2, 7, 3, 1, 1, 3, 0, -9, 4, 0, 0, 5, 3, 8]
            )
        ),
        [0, 2, 3],
        2,
    )


if __name__ == "__main__":
    main()
