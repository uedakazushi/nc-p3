"""Two markings on the elliptic quartic K3 and the four mutated objects."""

import sympy as sp

from walsh_eight import BASIS, E, G, H, P, Q, R, U

X, Y = E-P, P
F, C = 2*H+R, 2*H-R
O = X+Y
OH = X+H+3*Y
MH = 4*O-OH


def pair(a, b):
    return (a.T*G*b)[0]


def twist(v):
    if pair(v, v) != -2:
        raise ValueError("not a root")
    return sp.eye(4)+v*v.T*G


def tensor(d):
    if pair(d, X) or pair(d, Y):
        raise ValueError("expected a class in the Picard lattice of the quartic")
    return sp.eye(4)-d*Y.T*G+Y*d.T*G-pair(d, d)/2*Y*Y.T*G


A = twist(O)*twist(OH)
T = tensor(R)
VERTICES = sp.Matrix.hstack(O, MH, -A*T*O, -A*T*MH)
SMALL = sp.Matrix.hstack(O, OH, -T*O, -T*OH)


if __name__ == '__main__':
    print('Quartic:', (BASIS.inv()*VERTICES).T.tolist())
    print('Twisted:', VERTICES.T.tolist())
    print('Other fiber:', (BASIS.inv()*A.inv()*(F-4*Y)).T.tolist())
    print('Rao:', [-2-pair(j*H-C, j*H-C)//2 for j in range(1, 4)])
