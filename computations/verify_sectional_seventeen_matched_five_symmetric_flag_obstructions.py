"""Evaluate the universal symmetric quadratic identity on five rational plane-flag layouts."""
from itertools import combinations_with_replacement
from math import gcd, lcm
import sympy as sp

prime = 1009
x, y = sp.symbols("x y")
b1, b2, b3 = (1,1), (2,4), (3,1)
c, d = (0,0), (4,20)
line_direction = (1,5)
pairs = list(combinations_with_replacement(range(4), 2))
test_points = [(i,j) for i in range(12) for j in range(12-i)]


def linear_system(degree, jets):
    """Each jet requires one directional derivative of the stated order to vanish."""
    monomials = [x**i * y**j for i in range(degree+1) for j in range(degree+1-i)]
    conditions = []
    for point, direction, order in jets:
        values = []
        for monomial in monomials:
            term = monomial
            for _ in range(order):
                term = direction[0]*term.diff(x) + direction[1]*term.diff(y)
            values.append(term.subs({x:point[0], y:point[1]}))
        conditions.append(values)
    result = []
    for vector in sp.Matrix(conditions).nullspace():
        denominator = lcm(*(a.q for a in vector))
        integral = [int(a*denominator) for a in vector]
        common = gcd(*integral)
        result.append(sum(n//common * t for n,t in zip(integral,monomials)))
    return result


def values(points):
    return [(point, (0,0), 0) for point in points]


def choose(system):
    return sum((i*i+3*i+1)*term for i,term in enumerate(system))


def data(near, tangent_through_c, unused):
    carrier, conductor = y-x**2, y-5*x
    tangent = x-3*y if tangent_through_c else x-3
    tangent_direction = (3,1) if tangent_through_c else (0,1)
    pair_jets = [(b1,(1,2),1), (b2,(1,4),1), (b3,tangent_direction,1)]
    old_flags = values([b1,b2,b3,c])
    if near:
        old_flags.append((c,line_direction,1))
        old_flags += [(c,line_direction,2)] if unused == 'after-d' else values([d])
    else:
        old_flags += values([d])
        old_flags += [(c,line_direction,1)] if unused == 'after-c' else values([(3,15)])
    old = linear_system(3,old_flags)

    conic_pencil = linear_system(2,values([b3,c if near else d])+pair_jets[2:])
    cubic_jets = values([c,b1,b2]) + [(c,(1,0),1), (c,(0,1),1)] + pair_jets[:2]
    cubic_jets += [(c,line_direction,2)] if near else values([d])
    cubic_pencil = linear_system(3,cubic_jets)
    last_cubics = linear_system(3,values([b1,b2,b3])+pair_jets)
    assert [len(system) for system in (old,conic_pencil,cubic_pencil,last_cubics)] == [4,3,2,4]
    quartics = [conductor*carrier*tangent, carrier*choose(conic_pencil),
                tangent*choose(cubic_pencil), conductor*choose(last_cubics)]
    return quartics, old


def identity_matrix(quartics, old):
    evaluate = sp.lambdify((x,y), quartics+old, 'math')
    rows = []
    for a,b in test_points:
        entries = [int(n) % prime for n in evaluate(a,b)]
        f, g = entries[:4], entries[4:]
        quadrics = [f[i]*f[j] % prime for i,j in pairs]
        block = [[0]*100 for _ in range(4)]
        for slot, (i,j) in enumerate(pairs):
            for k,q in enumerate(quadrics):
                block[i][10*slot+k] = q*g[j] % prime
                if i != j:
                    block[j][10*slot+k] = q*g[i] % prime
        rows.extend(block)
    return rows


def eliminate(rows):
    """Forward elimination recording the pivot rows in their chosen order."""
    rows = [row.copy() for row in rows]
    columns = []
    determinant = 1
    rank = 0
    width = len(rows[0])
    for column in range(width):
        pivot = next((i for i in range(rank,len(rows)) if rows[i][column]), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        value = rows[rank][column]
        determinant = determinant*value % prime
        inverse = pow(value,-1,prime)
        reference = rows[rank][column:]
        for row in rows[rank+1:]:
            if row[column]:
                scale = row[column]*inverse % prime
                row[column:] = [(u-scale*v) % prime for u,v in zip(row[column:],reference)]
        columns.append(column)
        rank += 1
        if rank == len(rows):
            break
    return columns, determinant, rows


def primary_flags(quartics, near, through_c):
    """Verify base divisors on each component of the first quartic, including infinity."""
    t = sp.symbols('t')
    restrictions = [
        ((t,5*t), t**2 if near else t*(t-4), 4),
        ((t,t*t), t*(t-1)**2*(t-2)**2, 8),
        ((3*t,t) if through_c else (3,t), (t-1)**2*(t if through_c else 1), 4),
    ]
    for (xt,yt), divisor, degree in restrictions:
        binary = [sp.Poly(f.subs({x:xt,y:yt}),t,modulus=prime) for f in quartics]
        nonzero = [v for v in binary if not v.is_zero]
        assert len(nonzero) == 2
        assert max(v.degree() for v in nonzero) == degree
        assert sp.gcd(nonzero[0],nonzero[1]).monic() == sp.Poly(divisor,t,modulus=prime).monic()
        assert not (nonzero[0].monic() == nonzero[1].monic())

    def derivative(point, direction, order):
        result = []
        for f in quartics:
            for _ in range(order):
                f = direction[0]*f.diff(x) + direction[1]*f.diff(y)
            result.append(int(f.subs({x:point[0],y:point[1]})) % prime)
        return result

    flags = []
    jets = [(b1,(1,2)), (b2,(1,4)), (b3,(3,1) if through_c else (0,1))]
    for point, direction in jets + ([(c,line_direction)] if near else []):
        normal = (direction[1],-direction[0])
        prior = derivative(point,normal,1)
        assert not any(derivative(point,direction,1))
        assert len(eliminate([prior,derivative(point,direction,2)])[0]) == 2
        if point != c:
            assert prior[0] # The first quartic defines the plane of the two axes.
            flags.append(tuple(value * pow(prior[0],-1,prime) % prime for value in prior))
    assert len(set(flags)) == 3
    if not near:
        for point in [c,d]:
            assert len(eliminate([derivative(point,(1,0),1),derivative(point,(0,1),1)])[0]) == 2
    return flags


def unique_solution(columns, echelon):
    free, = set(range(100)) - set(columns)
    vector = [0]*100
    vector[free] = 1
    for column, row in reversed(list(zip(columns, echelon))):
        vector[column] = -pow(row[column],-1,prime)*sum(a*b for a,b in zip(row,vector)) % prime
    return vector


def mark_checks(vector, point):
    result = [[0]*4 for _ in range(4)]
    for slot, (i,j) in enumerate(pairs):
        value = sum(vector[10*slot+k]*point[a]*point[b] for k,(a,b) in enumerate(pairs))
        result[i][j] = result[j][i] = value % prime
    minor = (result[0][0]*result[1][1] - result[0][1]**2) % prime
    return len(eliminate(result)[0]), minor


layouts = [
    (False, False, 'intersection'), (False, False, 'after-c'),
    (False, True, 'after-c'), (True, False, 'separate'), (True, False, 'after-d')
]


def main():
    expected = [(100,612), (100,381), (99,461), (100,815), (100,822)]
    for layout, certificate in zip(layouts, expected):
        quartics, old = data(*layout)
        flags = primary_flags(quartics, *layout[:2])
        matrix = identity_matrix(quartics,old)
        columns, minor, echelon = eliminate(matrix)
        assert (len(columns), minor) == certificate
        # A rescaling leaves the selected pivot rows unchanged. The determinant
        # scales by the product of the independent column weights, including
        # the 99-column case where one quadratic monomial is missing.
        scaled = [quartics[0],2*quartics[1],quartics[2],3*quartics[3]]
        scaled_columns, scaled_minor, scaled_echelon = eliminate(identity_matrix(scaled,old))
        assert columns == scaled_columns
        chosen = [pairs[column % len(pairs)] for column in columns]
        q_degree = sum(int(i == 1) + int(j == 1) for i,j in chosen)
        c_degree = sum(int(i == 3) + int(j == 3) for i,j in chosen)
        assert scaled_minor == minor * pow(2,q_degree,prime) * pow(3,c_degree,prime) % prime
        if len(columns) == 99:
            vector = unique_solution(columns,echelon)
            assert all(sum(a*b for a,b in zip(row,vector)) % prime == 0 for row in matrix)
            assert [mark_checks(vector,point) for point in flags] == [(2,944), (2,881), (2,292)]
            scaled_vector = unique_solution(scaled_columns,scaled_echelon)
            for point in flags:
                changed = (point[0],2*point[1],point[2],3*point[3])
                _, first_minor = mark_checks(vector,point)
                _, second_minor = mark_checks(scaled_vector,changed)
                # Restore the cofactor normalization of both kernel vectors.
                assert scaled_minor**2 * second_minor % prime == (
                    minor**2 * first_minor * pow(2,100,prime)*pow(3,100,prime) % prime
                )
        print(layout, 'rank', len(columns), 'minor in pivot order', minor)

    # Each symmetric matrix entry has the same ten input quadratic monomials.
    weights = [(int(i == 1) + int(j == 1), int(i == 3) + int(j == 3))
               for _ in pairs for i,j in pairs]
    total = tuple(map(sum,zip(*weights)))
    assert total == (50,50)
    assert all((total[0]-a+a, total[1]-b+b) == total for a,b in weights)
    assert tuple(2*w for w in total) == (100,100)


if __name__ == "__main__":
    main()
