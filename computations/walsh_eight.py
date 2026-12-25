"""The hyperbolic plane exchange and two commuting changes of marking.

The columns of BASIS are (x,y,H,R) expressed in (e,P,Q,u).
Images on the discriminant are returned as ordered pairs of columns.
"""

from itertools import product

import sympy as sp

E, P, Q, U = [sp.eye(4)[:, i] for i in range(4)]
G = sp.Matrix([[-2, -1, -1, -4], [-1, 0, 2, 0],
               [-1, 2, 0, 0], [-4, 0, 0, 0]])
H = Q+2*E-P-U
R = 4*P-U-2*H
BASIS = sp.Matrix.hstack(E-P, P, H, R)
SWAP = sp.Matrix.hstack(E, Q, P, U)
LIFT = sp.Matrix.hstack(E-2*(P+Q)+3*U, P-U, Q-U, U)


def discriminant_action(a):
    mat = BASIS.inv()*a*BASIS
    cols = []
    for i, d in enumerate([4, 16]):
        w = mat[:, i+2]/d
        assert all(x.is_Integer for x in w[:2])
        pair = [w[2]*4, w[3]*16]
        assert all(x.is_Integer for x in pair)
        cols.append((int(pair[0] % 4), int(pair[1] % 16)))
    return tuple(cols)


def finite_group():
    points = list(product(range(4), range(16)))

    def dot(a, b):
        return 4*a[0]*b[0]-a[1]*b[1]
    return {(a, b) for a, b in product(points, repeat=2)
            if dot(a, a) % 32 == 4 and dot(b, b) % 32 == 31 and dot(a, b) % 16 == 0}


def normalized_lifts():
    # For each fixed parity of a dot b, count modulo four in two U blocks.
    counts = []
    for q0 in range(4):
        valid = []
        for a, b, c, d in product(range(4), repeat=4):
            if b == 1 and (2*a+d) % 4 == 1 and (q0+a*b+c*d) % 4 == 3:
                valid.append((a, b, c, d))
        counts.append(valid)
    return counts


def eigenforms(x, y):
    return [x**a*y**b-sp.I*(-1)**b*x**b*y**a
            for a in range(5) for b in range(a) if (a+b) % 2]


if __name__ == '__main__':
    print('Gram:', (BASIS.T*G*BASIS).tolist())
    print('Discriminant group of isometries:', len(finite_group()))
    print('Swap, lift and both:', *(discriminant_action(m) for m in (SWAP, LIFT, SWAP*LIFT)))
    print('Normalized classes, Brauer classes:', 4**18*4, 4**18*2)
