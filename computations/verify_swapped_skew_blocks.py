"""Independent checks for the four-slot restrictions and the two deck branches.

Works over the integers for the support table and a polynomial ring over QQ
for the entries. No numerical sampling of parameters.
"""
from itertools import product
import sympy as sp


def bit(word, i):
    period, place = divmod(i, 4)
    return word[place] ^ (period % 2)


def check_blocks():
    by_edge = [set() for _ in range(4)]
    for word in product(range(2), repeat=4):
        same = [i for i in range(4) if bit(word, i) == bit(word, i + 1)]
        assert len(same) in (1, 3)
        # Restrict the consecutive pair i,i+1. A surviving coefficient
        # has the opposite label at each neighbor outside that pair.
        if all(bit(word, i - 1) != bit(word, i) != bit(word, i + 2) for i in same):
            assert len(same) == 1
            by_edge[same[0]].add(''.join(map(str, word)))
    assert by_edge == [set(pair.split()) for pair in (
        '0010 1101', '1001 0110', '0100 1011', '1010 0101')]
    return by_edge


def check_equations(blocks):
    def mat(name):
        return sp.Matrix(2, 2, sp.symbols(name + '0:4'))

    def bilinear(i, j, label):
        return (p[i].T * mat(label) * p[j])[0]

    u, v, z, t = [sp.Matrix(sp.symbols(c + '0:2')) for c in 'uvzt']
    a, b = sp.symbols('a b')
    collected = {'10': 0, '01': 0}
    for i, pair in enumerate(blocks):
        if i == 2:
            continue
        for word in pair:
            p = [u if word[0] == '0' else v, a*v if word[1] == '0' else b*u, z, t]
            collected[word[2:]] += bilinear(i, (i+1) % 4, 'D'+str(i)+word[i]+'_') * bilinear(
                (i+2) % 4, (i+3) % 4, 'R'+str(i)+word[i]+'_')
    for last, du, dv, diag in [('10', '11', '30', '00'), ('01', '31', '10', '01')]:
        # In the cyclic ordering of factors 12 and 30, the latter has
        # the free variable on the left; transpose that matrix explicitly.
        def entry(name, x):
            d, r = mat('D'+name+'_'), mat('R'+name+'_')
            if name[0] == '1':
                return (x.T*d*z)[0] * (t.T*r*x)[0]
            return (t.T*d*x)[0] * (x.T*r*z)[0]
        cross = (u.T * mat('D00_') * v)[0]*a if diag == '00' else (v.T * mat('D01_') * u)[0]*b
        expected = b*entry(du, u) + a*entry(dv, v) + cross*(z.T * mat('R'+diag+'_') * t)[0]
        assert sp.expand(collected[last] - expected) == 0


def check_deck():
    s, t, h = sp.symbols('s t h')
    u, v = sp.Matrix([s, t]), sp.Matrix([s, -t])
    r = sp.Matrix([[0, 1], [1, 0]])
    assert v*v.T - u*u.T == -2*s*t*r
    assert (u.T * sp.Matrix([[0, h], [-h, 0]]) * v)[0] == -2*h*s*t


if __name__ == '__main__':
    check_equations(check_blocks())
    check_deck()
    print('PASS: eight restrictions, both polynomials, two deck branches')
