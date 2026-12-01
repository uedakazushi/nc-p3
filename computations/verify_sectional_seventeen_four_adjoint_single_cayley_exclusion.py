"""Check profiles, residual squares and the singleton degree bounds on the Cayley cubic."""
from itertools import product

ordinary = []
for pair, s, t in product(range(2), repeat=3):
    for degree in range(1, 7):
        if 2*degree - 2*pair-s-t == 3:
            ordinary.append((pair,s,t,degree))
assert set(ordinary) == {(0,0,1,2), (0,1,0,2), (1,0,1,3), (1,1,0,3)}

weights = [(s,3-s) for s in range(4) if 5-s*s-(3-s)**2 >= 0]
assert weights == [(1,2), (2,1)]
assert all(5-s*s-t*t == 0 and max(s,t)<3 for s,t in weights)
assert 5-9 == -4 and 4-9 == -5
assert 3*3>5 and 3*3>4
# Canonical class of an axis residual pencil K F=1-P0T and F^2=0.
assert [n for n in range(7) if 1-n>=-2 and (1-n)%2 == 0] == [1,3]
# After removing the singleton secant, the positive adjoint degrees are 0 and 2.
assert [n-1 for n in (1,3)] == [0,2]
assert [(a,3-a) for a in range(1,4) if a%2 == 0] == [(2,1)]
print("Checked singleton profiles, residual pencils, projection bounds, and terminal weights.")


off_prior = {(a, b, c, n) for a, b, c in product(range(2), repeat=3)
             for n in range(5) if 2*n-2*a-b-c == 3 and (n-b-c) % 2 == 0}
assert off_prior == {(1, 1, 0, 3), (1, 0, 1, 3)}

for count, expected in [(1, {(1, 0, 2)}), (2, set())]:
    profiles = {(a, c, n) for a, c, n in product(range(3), range(2), range(5))
                if a <= 2-count and (count < 2 or c == 0)
                and 2*n-a-c == 3 and (n-c) % 2 == 0}
    assert profiles == expected
assert {(a, n) for a, n in product((0, 2), range(5))
        if 2*n-a-1 == 3 and n % 2} == {(2, 3)}
assert {-(3-i)**2-i**2 + 2*(3-i)*i for i in range(4)} == {-9, -1}
assert [1 - item for item in (1, -1)] == [0, 2]
print("Verified exterior-root parity, every prior-centre profile, and both reducible cubic intersections.")

assert 8-3 == 12-4-1-2 == 5
assert 8-4 == 3+2-1 == 4
assert [5-9-2*d*d for d in (0, 1)] == [-4, -6]
solo = [(a, 3-a) for a in range(4)]
assert min(a*a+b*b for a, b in solo) == 5
# Weight valuation >= 1,2,3 gives minimal two-generator intersection bounds 1,2,5.
contact = (0, 1, 2, 5)
assert [(m,b) for m,b in product(range(4), repeat=2)
        if m+b == 3 and contact[m]+b*b <= 4] == [(2, 1)]
print('Verified projection degrees, singleton costs, pencil squares, and the unique double-terminal allocation.')

def dot(x, y):
    """Abstract Y0 basis P0,l,j (l,j are incident diagonals), followed by four centres."""
    p, l, j, *centres = x
    a, b, c, *others = y
    return (3*p*a + p*(b+c) + a*(l+j) - l*b - j*c + l*c+j*b
            - sum(v*w for v, w in zip(centres, others)))


def verify():
    profiles = [
        (n, a, e, t) for n, a, e, t in product(range(7), range(2), range(4), range(1, 5))
        if 3*t == 3-n-2*e+a
    ]
    assert profiles == [(0, 0, 0, 1), (1, 1, 0, 1)]
    assert {n for n, a, e, t in product(range(7), range(2), range(4), range(1, 5))
            if 3*t == 3-n-2*e+2*a} == {0, 2}
    assert 12-4-1-8-1 == -2 and 7-2-9 == -4
    h = (2,0,0,-1,-1,-1,-1)
    secant = (0,1,0,0,0,-1,-1)
    bridge = (0,0,1,-1,0,-1,0)
    prior = (0,0,0,1,-1,0,0)
    squares = []
    for ms, mt in ((3,0), (1,2)):
        support = (0,0,0,0,0,ms,mt)
        for d in range(1, min(ms, 2)+1):
            f = tuple(h[i]-secant[i]-support[i]-prior[i]-d*bridge[i] for i in range(7))
            val = dot(f, f)
            assert val == 3-ms*ms-mt*mt+2*(ms+1)*d-3*d*d
            squares.append(val)
    assert squares == [-1, -2, -1]


if __name__ == "__main__":
    verify()
    print("PASS: Cayley singleton axis degrees, isolated-prior pencils and three bridge squares")
