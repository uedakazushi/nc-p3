"""The residual quadratic form on the proportional slice. Exact interpolation."""
from itertools import product
import numpy as np
import verify_two_mark_dominance as w

p = 101
I = np.eye(2, dtype=int)
A = np.array([[1, 2], [2, 7]])
B = np.array([[3, 2], [2, 14]])
E = np.diag([2, 3])


def verify():
    w.p = p
    assert all(w.mat(z).det() for z in (A, B, E, I-E, A@B-B@A))
    assert not np.any((E@A@B-B@A@E) % p)
    count = 0
    grid = range(1, 10)
    for t in range(2, 19):
        up = np.diag([t, 1])
        vp = w.inv(up)@(I-E) % p
        H = np.array([[0, 0, 0, t], [0, 40, 70*t, 0],
                      [0, 70*t, 61*t*t, 0], [t, 0, 0, 0]]) % p
        assert int(w.mat(H).det()) == 36*t**4 % p
        for b,c,z in product(grid, repeat=3):
            C = np.array([[1, b], [c, b*c+z]]) % p
            assert int(w.mat(C).det()) == z
            ci = w.inv(C)
            V = np.zeros((4,3,3,3), dtype=int)
            data = [(A, A, (up@A.T).T), (C, (I-E)@C, -ci@up@A.T@B.T),
                    (B, (-w.inv(A.T)@vp@C@C).T, -w.inv(A)@(I-E)@C@C),
                    (C, vp@C, -ci@A@B)]
            for part,(a,g,h) in zip(V,data):
                part[0,1:,1:],part[1:,0,1:],part[1:,1:,0] = a,g,h.T
            val = int(w.mat(w.odd(V % p)).det())
            q = int(C.ravel()@H@C.ravel()) % p
            assert val*t**8 % p == 88*(z*q*(t-1)**2)**4 % p
            count += 1
    print(f"PASS: {count} evaluations over F_{p}, residual determinant 36 t^4.")


if __name__ == "__main__":
    verify()
