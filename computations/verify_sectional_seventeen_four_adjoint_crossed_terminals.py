"""Intersection numbers for the ordinary crossed-terminal exclusion."""
def dot(a, b):
    return a[0] * b[0] - sum(x*y for x, y in zip(a[1:], b[1:]))


def comb(*terms):
    return tuple(sum(n * c[i] for n, c in terms) for i in range(11))


basis = [tuple(int(i == j) for i in range(11)) for j in range(11)]
L, b1, e1, b2, e2, b3, e3, A, Ap, B, Bp = basis
pairs = [(b1, e1), (b2, e2), (b3, e3)]
P0 = comb((3,L), *((-1,c) for pair in pairs for c in pair))
L2 = comb((2,P0), (-1,L))
d0 = comb((1,L),(-1,b2),(-1,b3))
P = comb((1,P0),(1,d0),(-1,A))
H = comb((2,P0), *((-1,c) for c in [A,Ap,B,Bp]))
pencils = [comb((1,c),(-1,B)) for c in [L,L2]]
U = [[ep for _,ep in pairs],
     [comb((2,L),(-1,bi), *((-1,c) for p in pairs if p[0] != bi for c in p))
      for bi,_ in pairs]]
assert dot(*pencils) == 4
for j in range(2):
    for i in [1,2]:
        bi, ep = pairs[i]
        R = comb((1,bi),(-1,ep))
        u = U[j][i]
        w = comb((1,pencils[j]),(-1,u),(-1,R))
        assert [dot(c,u) for c in [H,P,pencils[j],pencils[1-j]]] == [2,1,0,2]
        assert [dot(c,w) for c in [H,pencils[1-j]]] == [3,2]
        assert dot(U[j][i],U[1-j][3-i]) == 1
print('opposite terminal incidence and both pencil degrees verified')
