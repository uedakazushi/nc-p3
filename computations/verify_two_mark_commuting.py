"""Commuting but nonproportional matrices, binary forms over F101."""
import numpy as np
from verify_two_mark_proportional import A, B, E, I, p, w


def verify():
    w.p = p
    U = np.array([[8, 5], [12, 1]])
    assert not np.any((E@A@B-B@A@E) % p)
    assert all(w.mat(z).det() for z in (A, B, E, I-E, A@B-B@A))
    for C,D,scalar in [(U,U+I,23), (U,I,-20), (I,U,-23)]:
        assert not np.any((C@D-D@C) % p)
        ci,di = w.inv(C),w.inv(D)
        for t in range(1,18):
            up = np.diag([t,1])
            vp = w.inv(up)@(I-E) % p
            data = [(A,A,(up@A.T).T), (C,(I-E)@C,-di@up@A.T@B.T),
                    (B,(-w.inv(A.T)@vp@D@C).T,-w.inv(A)@(I-E)@C@D),
                    (D,vp@D,-ci@A@B)]
            V = np.zeros((4,3,3,3), dtype=int)
            for part,(a,g,h) in zip(V,data):
                part[0,1:,1:],part[1:,0,1:],part[1:,1:,0] = a,g,h.T
            M = w.mat(w.odd(V % p))
            h = (t+10)*(t+34) if scalar==23 else t
            assert int(M.det())*t**8 % p == scalar*(t-1)**8*h**4 % p
            if t == 1:
                assert M.rank() == 28
    print("PASS: three commuting pencils over F101, rank 28 at the multiple root t=1.")


if __name__ == "__main__":
    verify()
