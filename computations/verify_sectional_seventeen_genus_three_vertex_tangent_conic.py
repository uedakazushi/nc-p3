"""Check the degree-five determinant and its Cremona conic at a rank-one linear jet."""

import sympy as sp


def check():
    u, v, t, x, y, z = sp.symbols('u v t x y z')
    a, b, c, h, i, j, m, n = sp.symbols('a b c h i j m n')
    lam, eta, theta, tau = sp.symbols('lam eta theta tau')
    w = a*u*v + t*(i*u+j*v)
    d = b*u*v + t*(m*u+n*v) + h*t**2
    # Arbitrary quadratic perturbations of the nonzero linear pivot do not
    # affect this coefficient; tau counts total order at the vertex.
    pivot = sp.Matrix([
        [tau*t+tau**2*lam, tau**2*eta, tau**2*theta],
        [tau**2*eta, tau**2*c*u*v, tau**2*w],
        [tau**2*theta, tau**2*w, tau**2*d],
    ])
    conic = c*x*(b*x+m*y+n*z) + c*h*y*z - (a*x+i*y+j*z)**2
    pulled = conic.subs({x: u*v, y: u*t, z: v*t}, simultaneous=True)
    assert sp.expand(pivot.det().coeff(tau, 5) - t*pulled) == 0
    vertices = [(1,0,0), (0,1,0), (0,0,1)]
    assert [conic.subs(dict(zip((x,y,z), p))) for p in vertices] == [c*b-a**2, -i**2, -j**2]
    # These allowed Schur coefficients alone give a smooth conic missing all
    # three vertices; the global contracted-fibre bound excludes this jet.
    example = conic.subs({a:0, b:1, c:1, h:1, i:1, j:1, m:0, n:0})
    assert sp.hessian(example, (x,y,z)).det() != 0
    assert all(example.subs(dict(zip((x,y,z), p))) != 0 for p in vertices)


def check_chain_weights():
    from itertools import combinations_with_replacement

    def balanced(chains, twos):
        return chains.count(2) == chains.count(0) == twos

    profiles = [tuple(reversed(seq)) for size in range(2, 9)
                for seq in combinations_with_replacement(range(3), size)]
    for seq in profiles:
        if balanced(seq, 2):
            for i in range(len(seq)-1):
                if seq[i] > seq[i+1]:
                    assert sum(b-1 for b in seq[:i+1]) == 2
        if balanced(seq, 1):
            assert seq[-2] - seq[-1] == (2 if len(seq) == 2 else 1)
    assert 6 + 2 + 11 < 20
    assert 4**2 - (2**2 + 6) - 4 == 2


if __name__ == '__main__':
    check()
    check_chain_weights()
    print('PASS: quintic initial form, three vertex values, excluded smooth-conic jet, fourfold vertex chain weights')
