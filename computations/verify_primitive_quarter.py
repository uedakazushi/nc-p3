"""The Gaussian components G_lambda. Order-four planes and two open orbits."""
from itertools import product
import sympy as sp
from verify_external_open_orbit_component import certificate

I = sp.I
A, B, C, E, F = sp.symbols('A B C E F')
u, v, w, x, y, z = sp.symbols('u v w x y z')
p, m, n, k, f, g, h = sp.symbols('p m n k f g h')


def entries(alpha, j):
    weights = (alpha, alpha, j*alpha, -alpha)
    table = {}

    def orbit(word, value):
        row = {}
        for _ in range(4):
            if word in row and row[word] != value:
                return
            row[word] = value
            value *= -weights[int(word[-1])]
            word = word[-1]+word[:-1]
        assert not set(row) & table.keys()
        table.update(row)

    for word, value in zip('0000 0001 0011 0101 0111 1111'.split(), (u,v,w,x,y,z)):
        orbit(word, value)
    for word, value in zip('0223 0232 0322 2222 3333'.split(), (A,B,C,E,F)):
        orbit(word, value)
    for word, value in zip('0033 0133 1033 1133 0303 0313 1313'.split(), (m,n,p,k,f,g,h)):
        orbit(word, value)
    for indices in product(range(4), repeat=4):
        if sum(t == 1 for t in indices) and 2 in indices:
            continue  # the mixed vector has been aligned with the first basis vector
        if sp.prod(weights[t] for t in indices) != 1:
            continue
        word = ''.join(map(str, indices))
        mult = 1
        for _ in range(4):
            mult *= -weights[int(word[-1])]
            word = word[-1]+word[:-1]
            if word == ''.join(map(str, indices)):
                assert (word in table) == (mult == 1)
                break

    def cut(rows, cols=None):
        return sp.Matrix([[table.get(a+b, 0) for b in (cols or rows).split()]
                          for a in rows.split()])

    return (cut('00 01 10 11 33'), cut('03 13 30 31 22'),
            cut('02 20','23 32'), table)


def eq(left, right):
    assert sp.cancel(left-right) == 0, (left, right)


def schur(matrix, first):
    R = matrix[first:first+2, first:first+2]
    return (matrix*R.det()-matrix[:, first:first+2]*R.adjugate()
            * matrix[first:first+2, :]).applyfunc(sp.factor)


def check(alpha, j):
    M, N, V, table = entries(alpha, j)
    eq(V.det(), -alpha*j*(A*C-B**2))
    T = schur(M, 2)
    L = schur(N, 0)
    s = sp.Symbol('s')
    for target, old, lead in [('0011', w, 1-alpha), ('0101', x, 1+alpha**2)]:
        if alpha**2 == 1 and old == w or alpha**2 == -1 and old == x:
            continue
        value = sum(t*s**(a.count('1')-target.count('1'))
                    for a,t in table.items() if set(a) <= {'0','1'}
                    and all(b == '0' or b == c for b,c in zip(target,a)))
        eq(value.subs(z,0), old+lead*s*y)
    if alpha**2 == 1:
        eq(L[3,4], -alpha*C*k*g)
        if alpha == 1:
            eq(T[1,1], 2*w*y**2)
        else:
            eq(T[4,4].subs(k,0), -p**2*z)
            eq(T[1,1].subs(z,0), 2*(w-x)*y**2)
            eq(T[0,0].subs({w:0,x:0,z:0}), -u*y**2)
        normalized = T.subs({k:0,x:0,w:0,z:0})
        eq(normalized[0,4], -m*y**2)
        eq(normalized[1,4], -(n+alpha*p)*y**2)
        if alpha == 1:
            eq(normalized[4,4], -F*y**2)
            normalized = L.subs({k:0,m:0,n:-p})
            eq(normalized[2,3], g*(g**2-p**2))
            eq(normalized[2,4], g*(A*g+C*p))
    else:
        eq(T[0,1].subs(w,0), -2*v*y**2)
        eq(T[0,4].subs({w:0,v:0}), -m*y**2)
        eq(T[1,4].subs(w,0), -(n-alpha*p)*y**2)
        L = L.subs({n:alpha*p,m:0})
        det = f*h-g**2
        eq(L[3,4], -alpha*C*(p*h-k*g))
        eq(L[4,4], (E if alpha*j == -1 else 0)*det-C**2*h)
        L = L.subs(k,p*h/g)
        eq(L[2,3], alpha*det*(p**2+g**2)/g)
        eq(L[3,3], h*det*(p**2/g**2+alpha))
        eq(L[2,2], -f*(p**2-alpha*det))
        eq(L[2,4], alpha*A*det-C*p*g)


def family(j, t):
    R = sp.zeros(6,16)
    for row, terms in enumerate([
            {1:1,4:-1}, {2:1,8:-j}, {3:1,12:1}, {11:1,14:1},
            {5:1,15:-1,0:t}, {7:1,13:1,10:-1}]):
        for index,value in terms.items():
            R[row,index] = value
    return R.tolist()


if __name__ == '__main__':
    for j in (I,-I):
        for alpha in (1,-1,I,-I):
            check(alpha, j)
        result = certificate(dict(relations=family(j,0),
                                  comparison_relations=family(j,sp.Symbol('t'))))
        assert result['common_twisted_rotation_phases'] == ['-1','-1',str(j),'1']
        assert result['line_adjacent_pivot_determinants'] == [str(-j),'-1']
        assert result['external_parameter_scale'] == '1'
        X = sp.Symbol('X')
        eq(sp.sympify(result['ternary_cubic_rotation_characteristic_polynomial']),
           (X**2-1)*(X+j))
        pencil = sp.Matrix([[u,0,-v],[0,-j*v,w],[v,-j*w,u]])
        eq(pencil.det(), -j*(u**2*v-u*w**2+v**3))
        for key in ['common_twisted_rotation_phases', 'line_adjacent_pivot_determinants',
                    'external_parameter_scale', 'ternary_cubic_rotation_characteristic_polynomial']:
            print(j, key, result[key])
    print('PASS: polynomial block identities and both intrinsic orbit certificates')
