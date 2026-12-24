"""Linear comparison on a split edge. See sections/edge_corner.tex.

Each edge consists of six sparse rows of length 16 over a field K = QQ[z]/q.
All matrix maps are row-major. In particular, an edge row is a tensor and is
acted on as g*r*h^t. In these functions the edge must already be known to be AS.
"""
from itertools import permutations, product
import shutil
import subprocess

from edge_field import I, ONE, ZERO, sparse
from homogeneous_transport import _coefficient


PAIRS = tuple(product(I, repeat=2))
ID = [ONE if i == j else ZERO for i, j in PAIRS]


def dense(r):
    return [r.get(j, ZERO) for j in range(16)]


def rows(a):
    return [a[4*i:4*i+4] for i in I]


def nonsingular(g, field):
    return len(field.echelon(map(sparse, rows(g)))) == 4


def reverse(edge):
    return [{4*(i % 4)+i//4: v for i, v in r.items()} for r in edge]


def multiply(a, b, field):
    return [sum((a[4*i+j]*b[4*j+k] for j in I), ZERO) % field.q for i, k in PAIRS]


def transpose(a):
    return [a[4*j+i] for i, j in PAIRS]


def constraints(source, target, field):
    """Sixty linear forms in h, depending linearly on g."""
    perp = field.kernel(map(dense, target), 16)
    return [(transpose(x), dense(r)) for x, r in product(perp, source)]


def equations(g, forms, field):
    return [multiply(multiply(a, g, field), b, field) for a, b in forms]


def partner(g, forms, field):
    """For a nonsingular g there is either no projective h, or a unique one."""
    if not nonsingular(g, field):
        return None
    line = field.kernel(equations(g, forms, field), 16)
    if not line:
        return None
    if len(line) != 1 or not nonsingular(line[0], field):
        raise ArithmeticError('Invalid one-sided kernel for AS edges')
    return line[0]


def _polynomial(terms):
    return '+'.join('('+_coefficient(c)+')*'+x for c, x in terms if c) or '0'


def _binary_equations(field, forms, left, right):
    # The coefficient of x(i)*y(j) is <A*g_i*B,h_j>.
    table = [equations(g, forms, field) for g in left]
    for k in range(len(forms)):
        yield _polynomial((sum((s*t for s, t in zip(table[i][k], h)), ZERO) % field.q,
                           f'x({i+1})*y({j+1})')
                          for i in range(len(left)) for j, h in enumerate(right))


def _map(name, variable, vectors):
    entries = [_polynomial((v[k], f'{variable}({i+1})') for i, v in enumerate(vectors))
               for k in range(16)]
    return f'matrix {name}[4][4]='+','.join(entries)+';'


def _eliminate(field, bilinear, left, right):
    """Geometric nonemptiness. Each projective factor admits a determinant-one lift."""
    binary = shutil.which('Singular')
    if not binary:
        raise RuntimeError('Add Singular to PATH for geometric edge comparison')
    base = '0' if field.degree == 1 else '(0,b)'
    program = [f'ring r={base},(x(1..{len(left)}),y(1..{len(right)})),dp;']
    if field.degree > 1:
        program.append('minpoly='+_coefficient(field.q)+';')
    program += [_map('g', 'x', left), _map('h', 'y', right),
                'ideal a='+','.join([*bilinear, 'det(g)-1', 'det(h)-1'])+';',
                'ideal gb=std(a);',
                'if(reduce(poly(1),gb)==0){"EMPTY";}else{"POINT";}', 'quit;']
    proc = subprocess.run([binary, '-q'], input='\n'.join(program), text=True, capture_output=True)
    lines = [s.strip() for s in proc.stdout.splitlines() if s.strip()]
    if (proc.returncode or not lines or proc.stderr.strip() or any(s.startswith('?') for s in lines)
            or lines[-1] not in ('EMPTY', 'POINT')):
        raise RuntimeError('Singular edge comparison failed: '+(proc.stderr+proc.stdout)[:500])
    return lines[-1] == 'POINT'


def compare(source, target, field, left, right):
    """Given two necessary intertwiner spaces, decide by one edge."""
    if not left or not right:
        return False
    if len(left) > len(right):
        left, right = right, left
        source, target = reverse(source), reverse(target)
    forms = constraints(source, target, field)
    if len(left) == 1:
        return partner(left[0], forms, field) is not None
    # This guess only supplies a positive certificate. No conclusion on failure.
    if partner([sum(col, ZERO) for col in zip(*left)], forms, field) is not None:
        return True
    if len(left) == 16:
        for p in permutations(I):
            g = [ONE if i == p[j] else ZERO for i, j in PAIRS]
            if partner(g, forms, field) is not None:
                return True
        # Scalar partial traces give no restriction. The diagonal torus
        # often contains a geometric solution with no rational representative.
        # The two restricted ideals can only certify a positive answer.
        diagonal = [[ONE if i == j == k else ZERO for i, j in PAIRS] for k in range(4)]
        for x, y in ((diagonal, right), (left, diagonal)):
            if _eliminate(field, _binary_equations(field, forms, x, y), x, y):
                return True
    return _eliminate(field, _binary_equations(field, forms, left, right), left, right)
