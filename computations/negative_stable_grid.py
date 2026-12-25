"""Equations of the stable Enriques pairs and the collision bound.

Labels 0,1 mark I, labels 2,3 mark J and labels 4,5 mark K.
Weights below are doubled log coefficients at full boundary weight.
"""
from collections import Counter

from sympy import expand, symbols

A, B, U, V, s, u, v, a, b, c, d = symbols('A B U V s u v a b c d')


def quad(x, y):
    return (A**2+B**2+s*(U**2+V**2)-x*(A*V+B*U)
            - y*(A*U+B*V)+x*y*U*V)


def equations():
    f = quad(a, b)
    yield f.xreplace({A: u*v, B: s, U: u, V: v}) - (
        u**2-a*u+s)*(v**2-b*v+s)
    yield f.xreplace({A: B, B: A, U: V, V: U})-f
    yield f.xreplace({s: 0, B: 0})-(A-a*V)*(A-b*U)
    yield f.xreplace({s: 0, A: 0})-(B-a*U)*(B-b*V)
    yield (f*quad(c, d)-quad(a, d)*quad(c, b)
           + (U**2+V**2)*(a-c)*(b-d)*(A*B-s*U*V))
    yield f.xreplace({s: 0, A: 0, B: 0})-a*b*U*V


def matchings(labels):
    if not labels:
        yield ()
        return
    i = labels[0]
    for tail in matchings(labels[1:]):
        yield ((i,),)+tail
    for j in labels[1:]:
        for tail in matchings([k for k in labels[1:] if k != j]):
            yield ((i, j),)+tail


def line_weights(blocks):
    # One slot over each point on P for the log calculation along
    # the diagonal (two with identical weights at non-branch points).
    for block in blocks:
        e = 2 if (0, 1) not in blocks and min(block) < 2 else 1
        yield tuple(e*sum(i//2 == group for i in block) for group in (1, 2))


def verify():
    for eq in equations():
        assert expand(eq) == 0
    shapes = Counter()
    for blocks in matchings(list(range(6))):
        weights = list(line_weights(blocks))
        assert all(2+x+y <= 4 and max(x, y) <= 2 for x, y in weights)
        # Crossings away from the diagonal. On the two planes the
        # conductor and a full pair of lines have doubled weight 2+2.
        assert all(p[0]+q[1] <= 4 for p in weights for q in weights)
        shapes[6-len(blocks), (0, 1) in blocks] += 1
    return shapes


if __name__ == '__main__':
    results = verify()
    print('Polynomial identities:', len(list(equations())))
    print('Double roots, smooth quadric, two planes')
    for number in range(4):
        print(number, results[number, False], results[number, True])
