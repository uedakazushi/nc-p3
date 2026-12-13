"""Single orthogonality. Lower bounds on spans of minors by exact evaluation."""

from math import comb
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess
import numpy as np
from verify_long_site_projections import third, e, f, s
from verify_long_site_three_open import compress

p = 101
ms = [e, e, e, f]


def inputs():
    v, o, Y = third(ms)
    assert len(v) == 15 and o[2].expand() == (o[1] - o[0]).expand()
    a = s.symbols("a:15")
    rename = dict(zip(v, a))
    return a, o[:2, :].xreplace(rename), compress(Y, v).xreplace(rename), v


def rank(M):
    return s.Matrix(M.tolist()).to_DM().convert_to(s.GF(p)).rank()


def sample(H, k, h, rg):
    # Find points on the two quadrics. Only membership, not uniformity, is needed.
    X = {}
    roots = np.full((p, 2), -1, dtype=np.int32)
    for i in range(p):
        roots[i * i % p, int(i > 50)] = i
    A0 = int(H[0, -1, -1])
    inv = pow(2 * A0, -1, p)
    for _ in range(1000):
        D = rg.integers(p, size=(50000, k), dtype=np.int32)
        D[:, -1] = 0
        W = D @ H[0]
        B = 2 * W[:, -1] % p
        C = (W * D).sum(axis=1) % p
        RT = roots[(B * B - 4 * A0 * C) % p]
        u, v = np.nonzero(RT >= 0)
        E = D[u]
        E[:, -1] = (RT[u, v] - B[u]) * inv % p
        F = E[((E @ H[1] * E).sum(axis=-1) % p == 0)]
        for x in F.tolist():
            if any(x):
                X[tuple(t * pow(next(i for i in x if i), -1, p) % p for t in x)] = 1
        if len(X) > h + 5:
            break
    X = np.array(list(X)[: h + 5], dtype=np.int64)
    assert len(X) == h + 5 and not np.any((X @ H * X).sum(axis=-1) % p)
    return X


def integral(M):
    assert all(v.is_Integer and abs(v) <= 1000 for v in M)
    return np.array(M.tolist(), dtype=np.int64)


def verify(exe, a, o, Y, r, k, defect, zero=()):
    rg = np.random.default_rng(222)
    A = rg.integers(p, size=(k, 15), dtype=np.int64)
    A[:, zero] = 0
    H = A @ np.stack([integral(s.hessian(z, a)) for z in o]) @ A.T % p
    assert rank(A) == k and rank(H[0]) >= 3 and rank(H.reshape(2, -1)) == 2
    b = r + 1
    h = sum(m * comb(b - i + k - 1, k - 1) for i, m in [(0, 1), (2, -2), (4, 1)])
    X = sample(H, k, h, rg)
    assert Y.shape == (16, 16) and Y.xreplace(dict.fromkeys(a, 0)).is_zero_matrix
    coeff = np.stack([integral(Y.diff(z)).reshape(-1) for z in a])
    M = (X @ A @ coeff) % p
    L = rg.integers(p, size=(16, 16))
    R = rg.integers(p, size=(16, 16))
    M = (L @ M.reshape(-1, 16, 16) @ R) % p
    data = (
        np.array([len(M), b, h], dtype=np.int32).tobytes()
        + M.astype(np.uint8).tobytes()
    )
    lower = int(subprocess.check_output([exe], input=data))
    print(
        "rank bound",
        r,
        "variables",
        k,
        "degree space",
        h,
        "independent minors",
        lower,
        flush=True,
    )
    assert lower >= h - defect


def compile_cpp(path):
    exe = Path(path) / "minors"
    subprocess.run(
        [
            "g++",
            "-std=c++17",
            "-march=native",
            "-O3",
            Path(__file__).with_name("long_site_minors.cpp"),
            "-o",
            exe,
        ],
        check=True,
    )
    return exe


if __name__ == "__main__":
    a, o, Y, _ = inputs()
    with TemporaryDirectory() as tmp:
        exe = compile_cpp(tmp)
        for r in range(12, 5, -1):
            verify(exe, a, o, Y, r, 16 - r, 8 if r == 10 else 0)
