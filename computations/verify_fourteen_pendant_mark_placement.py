#!/usr/bin/env python3
"""Check necessary four-extra-mark placements in the remaining pendant branches."""

from collections import Counter
from itertools import combinations_with_replacement

from sympy import Matrix, Rational, cancel, expand, symbols

from verify_fourteen_five_cycle_second_jet import excludes, second_jet_difference
from verify_fourteen_pendant_first_jet import (
    A, B, C, EDGES, LAMBDA, VERTICES, quotient_rows, square_images,
)
from verify_fourteen_pendant_quotient_gap import remaining_marked_orbits
from verify_fourteen_pendant_second_jet import local_square_images

COORDINATES = symbols("x1 y z w")
x1, y, z, w = COORDINATES
x = x1 - w
PLANES = (x, y, z, w-y, w-z)
FORMS = (x*y, x*z, x*w + (w-y)*(w-z), z*(w-y), y*(w-z))
BASIS = (1, 2, 4, 5)
# Each entry lists the counted planes and the nonzero mixed eigenforms.
# The simultaneous WY/WZ exception is impossible because the hub has one active column.
SLOTS = (
    ((), (0, 1, 2, 3, 4)), ((), (0, 1, 3, 4)),
    ((3,), (0, 1, 2, 4)), ((4,), (0, 1, 2, 3)),
    ((0,), (2, 3, 4)),
    ((1,), (1, 3)), ((1,), (1, 2, 3)), ((0, 1), (2, 3)),
    ((2,), (0, 4)), ((2,), (0, 2, 4)), ((0, 2), (2, 4)),
)


def plane_data(chart):
    points, images = chart
    basis_pairs = tuple(combinations_with_replacement(BASIS, 2))
    data = []
    for form in PLANES:
        normal = Matrix([[form.diff(c) for c in COORDINATES]])
        inside = {v for v in VERTICES if (normal * points[v])[0] == 0}
        assert len(inside) == 3
        # Exactly two used lines lie in each plane.
        outside_marks = tuple(q for q, edge in enumerate(EDGES) if not set(edge) <= inside)
        assert len(outside_marks) == 3
        scale = LAMBDA[min(set(VERTICES) - inside) - 1]
        preserve = set()
        saturated = {B[q] - scale for q in outside_marks}
        for i, j in combinations_with_replacement(sorted(inside), 2):
            preserve.update(expand(v) for v in normal * images[i, j])
        for i, j in basis_pairs:
            outer = (points[i]*points[j].T + points[j]*points[i].T) / 2
            saturated.update(expand(v) for v in normal * (images[i, j] - scale*outer))
        data.append((scale, sorted(preserve - {0}, key=str), sorted(saturated - {0}, key=str)))
    return data


def extra_support_needs(points, triple):
    needs = []
    for form in FORMS:
        contributions = 0
        for vertex, point in points.items():
            at_point = dict(zip(COORDINATES, point))
            order = 2 if all(form.diff(c).subs(at_point) == 0 for c in COORDINATES) else 1
            length = 3 if vertex == triple else 2
            contributions += max(0, length - order)
        # The eigenform has support length at least six and contributes on one used mark.
        needs.append(5 - contributions)
    return needs


def placements(hub, needs):
    cap = (2, 1 if hub == 1 else 2, 1 if hub == 2 else 2, 2, 2)
    slots = [i for i in range(len(SLOTS)) if (i != 2 or hub == 2) and (i != 3 or hub == 1)]
    keys = set()
    for choice in combinations_with_replacement(slots, 4):
        planes = Counter(p for i in choice for p in SLOTS[i][0])
        if any(n > cap[p] for p, n in planes.items()) or sum(n == 2 for n in planes.values()) > 1:
            continue
        if any(sum(q in SLOTS[i][1] for i in choice) < n for q, n in enumerate(needs)):
            continue
        saturated = next((p for p, n in planes.items() if n == 2), None)
        outside = () if saturated is None else tuple(sorted({
            q for i in choice if saturated not in SLOTS[i][0] for q in SLOTS[i][1]
        }))
        generic = sum(not SLOTS[i][0] for i in choice)
        keys.add((generic, tuple(sorted(planes.items())), outside))
    return sorted(keys)


def minimum_generic(pattern, triple, branch, chart, data):
    equations, units, values = branch
    if pattern in ((4, 0, 0, 2, 0), (4, 0, 0, 3, 1)):
        scale = values[B[2]]
        assert all(excludes(equations, units + [values[key] - scale])
                   for key in (LAMBDA[1], LAMBDA[3]))
        assert values[C[4]] == 0
        assert excludes(equations + [values[B[4]] - scale], units)
        assert excludes(equations + [values[C[2]]], units)
        # The Z-plane is unavailable. Saturating Y forces b34=scale,
        # while saturating X forces c15=0, so each admits at most one extra.
        return 2
    substituted = [
        (tuple(expand(eq.subs(values, simultaneous=True)) for eq in preserve),
         tuple(expand(eq.subs(values, simultaneous=True)) for eq in saturated),
         tuple(expand((b - scale).subs(values, simultaneous=True)) for b in B))
        for scale, preserve, saturated in data
    ]
    for generic, planes, outside in placements(pattern[0], extra_support_needs(chart[0], triple)):
        extra = []
        for plane, count in planes:
            preserve, saturated, equal_scales = substituted[plane]
            extra.extend(saturated if count == 2 else preserve)
            if count == 2:
                extra.extend(equal_scales[q] for q in outside)
        if not excludes(equations + extra, units):
            return generic
    return None


def exclude_40020_full_support(branch, chart):
    equations, units, values = branch
    scale = values[B[2]]
    equalities = [
        *(values[k] - scale for k in LAMBDA[:4]),
        values[LAMBDA[4]] - scale + 2*values[C[2]],
        values[B[1]] - scale, values[B[3]] - scale,
        values[B[0]]**2 - scale**2,
    ]
    assert all(excludes(equations, units + [term]) for term in equalities)
    assert excludes(equations + [values[B[4]]**2 - scale**2], units)

    a, c, t = symbols("a c t")
    source = Matrix([1+w, y, z, w])
    images = chart[1]
    for sign in (1, -1):
        normalized = dict(zip(LAMBDA + A + B + C, (
            1, 1, 1, 1, 1-2*c,
            0, 0, 0, 0, a,
            sign, 1, 1, 1, t,
            0, 0, c, 0, 0,
        )))
        denominator = 1 + (1 + 2*a - t)*(w/z - 1)
        rho = sign / denominator
        target_y, target_z = sign*y/rho, z/rho
        target_w = target_y + w-y
        target = Matrix([1+target_w, target_y, target_z, target_w])
        evaluated = sum((
            (1 if i == j else 2) * source[i] * source[j]
            * images[BASIS[i], BASIS[j]].subs(normalized, simultaneous=True)
            for i, j in combinations_with_replacement(range(4), 2)
        ), Matrix.zeros(4))
        difference = evaluated - rho * target * target.T
        if sign == -1:
            assert cancel(difference[0, 1] - difference[1, 1] - 2*y*(w-y)) == 0
        else:
            first = -z*difference[0, 1] / (y*(z-w))
            second = difference[2, 2] / (z-w)
            assert cancel(second - first - (t-1)*(y-z)) == 0
            assert cancel(first.subs(z, y) - (t-1)*y) == 0


def exclude_40031_full_support(branch):
    equations, units, values = branch
    scale = values[B[2]]
    assert all(excludes(equations, units + [values[k] - scale])
               for k in (LAMBDA[1], LAMBDA[3], B[1], B[3]))
    assert excludes(equations, units + [scale*values[LAMBDA[0]] - values[B[0]]**2])
    assert excludes(equations + [values[B[0]] - scale], units)

    b, s, rho = symbols("b s rho")
    target_y = s*y/rho
    target_w = target_y + w-y
    p2 = y*(y-1-w)
    pulled_back = b*p2 + (b-s)*y
    difference = rho*target_y*(target_y-1-target_w) - pulled_back
    assert expand(difference - (s-b)*y*(y-w)) == 0


def check_43030_contractions(branch, chart):
    equations, units, values = branch
    scale = values[B[2]]
    left, right = (values[B[j]] - scale for j in (0, 1))
    assert excludes(equations, units + [left, right])
    assert all(excludes(equations, units + [values[k] - scale])
               for k in (LAMBDA[1], LAMBDA[3], B[3], B[4]))
    assert excludes(equations, units + [values[LAMBDA[4]] + 2*values[C[2]] - scale])
    assert excludes(equations + [left, right, values[LAMBDA[0]] - scale], units)
    assert excludes(equations, units + [values[A[2]]])

    a, d, f, g, c, l, q = symbols("a d f g c l q")
    normalized = dict(zip(LAMBDA + A + B + C, (
        l, 1, q, 1, 1-2*c,
        a, d, 0, 0, f,
        1, 1, 1, 1, 1,
        0, 0, c, g, 0,
    )))
    points, images = chart
    normal = Matrix([[0, 1, -1, 0]])
    for i, j in combinations_with_replacement(BASIS, 2):
        outer = (points[i]*points[j].T + points[j]*points[i].T) / 2
        difference = normal * (images[i, j].subs(normalized, simultaneous=True) - outer)
        assert all(expand(entry) == 0 for entry in difference)


P2_P4_EXCLUSIONS = {
    ("12001", 3), ("12001", 5), ("13001", 3), ("13001", 5),
    ("42030", 2), ("42030", 4), ("42031", 2), ("42031", 4), ("42031", 5),
}


def check_outer_anchor_obstruction(branch):
    equations, units, values = branch
    tests = (
        (C[0], A[3], LAMBDA[1], B[3]),
        (C[1], C[4], LAMBDA[3], B[4]),
    )
    assert any(
        values[first] == values[second] == 0
        and excludes(equations, units + [values[diagonal] - values[edge]])
        for first, second, diagonal, edge in tests
    )
    assert excludes(equations + [values[B[0]] - values[B[1]]], units)


def check_outer_anchor_identity():
    b, s, t, rho = symbols("b s t rho")
    target_y = s*y/rho
    target_w = target_y + (b/t)*(w-y)
    p2 = y*(y-1-w)
    difference = rho*target_y*(target_y-1-target_w) - (b*p2 + (b-s)*y)
    assert cancel(difference - b*y*(w-y)*(1-s/t)) == 0


FIXED_SCALE_EXCLUSIONS = {
    ("11321", 2), ("11321", 4), ("11321", 5),
    ("11331", 2), ("11331", 4), ("11331", 5),
}
SCALAR_PLANE_EXCLUSIONS = {(label, i) for label in ("42020", "43031") for i in (2, 5)}


def check_fixed_scale_outer_row(branch):
    equations, units, values = branch
    scale = values[B[2]]
    identities = [
        *(values[k] - scale for k in (*B, LAMBDA[4])),
        values[C[2]], values[C[1]], values[LAMBDA[3]] + 2*values[C[4]] - scale,
    ]
    assert all(excludes(equations, units + [term]) for term in identities)
    assert excludes(equations + [values[C[4]]], units)


def check_scalar_plane_branch(branch, chart):
    equations, units, values = branch
    scale = values[B[2]]
    left, right = (values[B[j]] - scale for j in (0, 1))
    assert excludes(equations, units + [left, right])
    identities = [
        *(values[k] - scale for k in (LAMBDA[1], LAMBDA[3], B[3], B[4])),
        values[LAMBDA[4]] + 2*values[C[2]] - scale,
        *(values[k] for k in (C[0], C[1], A[3], C[4])),
    ]
    assert all(excludes(equations, units + [term]) for term in identities)
    assert excludes(equations + [values[A[4]]], units)
    assert excludes(equations + [values[C[2]]], units)

    a, d, f, g, c, l, q, k = symbols("a d f g c l q k")
    normalized = dict(zip(LAMBDA + A + B + C, (
        l, 1, q, 1, 1-2*c,
        a, d, k, 0, f,
        1, 1, 1, 1, 1,
        0, 0, c, g, 0,
    )))
    points, images = chart
    normal = Matrix([[0, 1, -1, 0]])
    for i, j in combinations_with_replacement(BASIS, 2):
        outer = (points[i]*points[j].T + points[j]*points[i].T) / 2
        difference = normal * (images[i, j].subs(normalized, simultaneous=True) - outer)
        assert all(expand(entry) == 0 for entry in difference)

    # The second jet at vertex 2 is compared before passing to the tangent quotient.
    square1 = points[1] * points[1].T
    square3 = points[3] * points[3].T
    expected = {
        1: a*square1,
        3: g*square3,
        5: (1 - 2*a - 2*k - l)*square1/2 + (2*f + q - 1)*square3/2,
    }
    for j, target in expected.items():
        outer = (points[2]*points[j].T + points[j]*points[2].T) / 2
        difference = images[tuple(sorted((2, j)))].subs(normalized, simultaneous=True) - outer - target
        assert all(expand(entry) == 0 for entry in difference)


def check_40001_sign_obstruction(rows, branch, chart):
    equations, units, values = branch
    assert excludes(equations, units + [values[LAMBDA[1]] - values[LAMBDA[3]]])
    k, t, l, a, b, c = symbols("k t l a b c")

    # On full support the outer rows and Q34 exclude the two unequal signs.
    eps, eta = symbols("epsilon eta")
    first = (k-eps*t)*y - (k-t)*z
    second = (k-eps*eta*t)*z - (k-eta*t)*y
    matrix = Matrix([[row.diff(y), row.diff(z)] for row in (first, second)])
    assert expand(matrix.det().subs({eps: -1, eta: 1})) == 4*k*t
    assert expand(first.subs({eps: 1, eta: -1}) - (k-t)*(y-z)) == 0
    assert expand(second.subs({eps: 1, eta: -1}) - (k+t)*(z-y)) == 0
    rho = symbols("rho")
    q34 = (1/rho - eps*t)*y + (eta*t - eps/rho)*z + (eps-eta)*t*w
    assert cancel(q34.subs({eps: 1, eta: -1, z: y}) - 2*t*(w-y)) == 0

    for sign in (1, -1):
        normalized = dict(zip(LAMBDA + A + B + C, (
            1/k, k, t*t/k, k, l,
            0, 0, a, 0, 0,
            1, sign, b, t, sign*t,
            0, 0, c, 0, 0,
        )))
        leaf = rows[5][:, 1:].subs(normalized, simultaneous=True)
        expected = (
            {(0, 1): (k-1)*(t-1)/4, (2, 5): t*(t-k)**2/(2*k)}
            if sign == 1 else
            {(0, 2): -k*(t+1)/2}
        )
        for pair, target in expected.items():
            assert cancel(leaf.extract(pair, [0, 1]).det() - target) == 0
        if sign == 1:
            # With k=t=1 the quotient by the pendant edge is scalar.
            points, images = chart
            for i, j in combinations_with_replacement(BASIS, 2):
                product = (points[i]*points[j].T + points[j]*points[i].T)/2
                image = images[i, j].subs(normalized, simultaneous=True).subs({k: 1, t: 1})
                assert all(expand(value) == 0 for value in (image-product)[1:3, 1:3])
        else:
            for value in (1, -1):
                term = first.subs({eps: -1, eta: -1, k: value, t: -1})
                assert expand(term - (-2*z if value == 1 else -2*y)) == 0

    # The surviving sign choice has t=-1. The contraction transports two planes.
    normalized = {
        key: value.subs(t, -1) if hasattr(value, "subs") else value
        for key, value in normalized.items()
    }
    points, images = chart
    h = Matrix([[0, 1-k, k+1, 0]])
    target_h = Matrix([[0, 1-k, -k-1, 0]])
    transfer = Matrix([[1, 0, 0, -2], [0, k, 0, -k-1], [0, 0, -k, k-1], [0, 0, 0, -1]])
    assert all(expand(value) == 0 for value in target_h*transfer-k*h)
    for i, j in combinations_with_replacement(BASIS, 2):
        outer = (points[i]*points[j].T + points[j]*points[i].T)/2
        contracted = target_h*images[i,j].subs(normalized, simultaneous=True)
        assert all(cancel(value) == 0 for value in contracted.T-transfer*(h*outer).T)

    # Off the source plane the image square must equal (GA)^2/k.
    source = Matrix(COORDINATES)
    evaluated = sum((
        (1 if i == j else 2) * source[i]*source[j]
        * images[BASIS[i], BASIS[j]].subs(normalized, simultaneous=True)
        for i, j in combinations_with_replacement(range(4), 2)
    ), Matrix.zeros(4))
    target = transfer*source
    difference = evaluated - target*target.T/k
    product = (w-y)*(w-z)
    assert cancel(difference[0,1] + (k+1)*(product-x*w)/k) == 0
    assert cancel(difference[1,1] + (k+1)**2*product/k) == 0



def check_10001_multiplier_branches(rows):
    s, t, p, m, c, l, a, b = symbols("s t p m c l a b")
    normalized = dict(zip(LAMBDA + A + B + C, (
        s**2, p**2/t**2, t**2, 1, l,
        0, 0, a, 0, 0,
        m, s, b, p, t,
        c, 0, 0, 0, 0,
    )))
    leaf = rows[5].extract((0, 1, 2, 4, 5), (1, 2)).subs(normalized, simultaneous=True)
    minors = {pair: leaf.extract(pair, (0, 1)).det()
              for pair in combinations_with_replacement(range(5), 2) if pair[0] != pair[1]}
    checks = (
        ((0, 1), {}, (m-t)*(s-1)/4),
        ((1, 4), {}, (s+t)*(t-1)**2/4),
        ((2, 4), {}, (p+t)*(t-1)**2/4),
        ((3, 4), {s: -t, p: -t}, c*(t-1)*(t+1)/2),
        ((0, 2), {s: 1, t: 1}, (m-1)*(p-1)/4),
        ((2, 3), {s: 1, t: 1}, -(p-1)*(2*c+p**2-1)/4),
        ((0, 3), {m: 1, t: 1}, -(s-1)*(2*c+p**2-1)/4),
    )
    for pair, substitution, expected in checks:
        assert cancel(minors[pair].subs(substitution, simultaneous=True) - expected) == 0

    # In the t=1, m=1, p²+2c=1 branch the third anchor and Q34 force l=p.
    third = (p-1)*(w-y) - (1-p/l)*y
    q34 = (p/l-1)*(y-z) + (p-1)*(w-y)
    assert cancel(q34-third - (1-p/l)*z) == 0
    # In the t=-1 branch use the third and fourth anchor rows in Q34.
    position_y = (m+1)*z/(2*m)
    position_w = (1-1/l)*z/2
    q34 = (-1/l-1)*position_y + (-1/m+1/(m*l))*z + (1+1/m)*position_w
    assert cancel(q34 + z*(l+m)/(l*m)) == 0
    assert cancel((position_y-position_w).subs(l, -m)) == 0


def check_10301_leaf_jet(rows, branch, chart):
    equations, units, values = branch
    scale = values[B[2]]
    equalities = [
        *(values[key]-scale for key in (B[0], B[1], B[4])),
        values[LAMBDA[0]]+values[A[2]]-scale,
    ]
    assert all(excludes(equations, units + [term]) for term in equalities)
    u, v, q, l, a, c, d, p = symbols("u v q l a c d p")
    normalized = dict(zip(LAMBDA + A + B + C, (
        u, v, q, 1/u, l,
        0, 0, 1-u, a, 0,
        1, 1, 1, p, 1,
        c, 0, 0, 0, d,
    )))
    leaf = rows[5].extract((0, 1, 2, 4, 5), (1, 2)).subs(normalized, simultaneous=True)
    assert cancel(leaf.extract((0, 2), (0, 1)).det()
                  + (p-1)*(2*d*u-u+1)/(4*u)) == 0
    assert cancel(leaf.extract((0, 4), (0, 1)).det()
                  + (q-1)*(d*u-u+1)/(2*u)) == 0
    first = a*(2*d*u-u+1) + c*(u-1) + d*u*(v-1)
    assert cancel(leaf.extract((0, 3), (0, 1)).det().subs(p, 1) + first/(2*u)) == 0

    # The affine rows force p=l=1; compare the second jet in the resulting chart.
    normalized = {
        key: value.subs({p: 1, l: 1}) if hasattr(value, "subs") else value
        for key, value in normalized.items()
    }
    matrix = rows[5].subs(normalized, simultaneous=True)
    tangent = (Rational(1, 2), 1, (2*d*u-u+1)/(2*d*u))
    assert matrix[0,2] == -d
    assert all(cancel(value) == 0 for value in matrix[3,:]-matrix[0,:]-Matrix([[1-u, (u-1)/2, 0]]))
    delta = second_jet_difference(local_square_images(5, normalized, chart), 1, tangent, check_first_jet=False)
    assert cancel(delta[0,1]) == 0
    assert cancel(2*d*u*delta[1,1] + 2*first - c*(u-1)) == 0


def main():
    check_outer_anchor_identity()
    rows, chart = quotient_rows(), square_images()
    data = plane_data(chart)
    counts = Counter()
    excluded = 0
    for pattern, triple, branch in remaining_marked_orbits(rows, chart):
        minimum = minimum_generic(pattern, triple, branch, chart, data)
        counts[minimum] += 1
        label = "".join(map(str, pattern))
        print(label, triple, minimum, flush=True)
        if label == "40020" and triple == 4:
            assert minimum == 2
            exclude_40020_full_support(branch, chart)
            excluded += 1
        if label == "40031":
            assert triple in (4, 5) and minimum == 2
            exclude_40031_full_support(branch)
            excluded += 1
        if label == "43030":
            assert triple in (2, 5) and minimum == 2
            check_43030_contractions(branch, chart)
            excluded += 1
        if (label, triple) in P2_P4_EXCLUSIONS:
            assert minimum == 1
            check_outer_anchor_obstruction(branch)
            excluded += 1
        if (label, triple) in FIXED_SCALE_EXCLUSIONS:
            assert minimum == 1
            check_fixed_scale_outer_row(branch)
            excluded += 1
        if (label, triple) in SCALAR_PLANE_EXCLUSIONS:
            assert minimum == 1
            check_scalar_plane_branch(branch, chart)
            excluded += 1
        if label == "40001":
            assert triple in (2, 3, 5) and minimum == 1
            check_40001_sign_obstruction(rows, branch, chart)
            excluded += 1
        if label == "10001":
            assert triple in (2, 3, 5) and minimum == 1
            check_10001_multiplier_branches(rows)
            excluded += 1
        if label == "10301":
            assert triple == 5 and minimum == 1
            check_10301_leaf_jet(rows, branch, chart)
            excluded += 1
    assert counts == {0: 67, 1: 26, 2: 5}
    print("placement lower bounds", sorted(counts.items()))
    assert excluded == 31
    print("remaining marked orbits", sum(counts.values()) - excluded)


if __name__ == "__main__":
    main()
