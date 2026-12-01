"""Check the two axis pencils on the eight-centre blowup in every coplanar profile."""
from itertools import product


def plane(degree, centres):
    """Coordinates in the plane-line and eight total-exceptional classes."""
    return (degree,) + tuple(-centres.count(i) for i in range(8))


def multiple(coefficient, divisor):
    return tuple(coefficient * entry for entry in divisor)


def add(*divisors):
    return tuple(map(sum, zip(*divisors)))


def intersection(left, right):
    return left[0] * right[0] - sum(a * b for a, b in zip(left[1:], right[1:]))


def exceptional(centre):
    return multiple(-1, plane(0, [centre]))


conductor_line = plane(1, [0, 1])
input_class = plane(4, list(range(8)))
prior = add(exceptional(0), multiple(-1, exceptional(1)))
zero = (0,) * 9
pencil_rows = {
    (2, (0,)*5 + (1,)*3),
    (3, (0,) + (1,)*7),
    (3, (0,)*2 + (1,)*5 + (2,)),
}


def pencil_row(divisor):
    return divisor[0], tuple(sorted(-value for value in divisor[1:]))


def layouts(near, three_tangents):
    """The first two centres lie on L. The other six form the three old/new pairs."""
    if three_tangents:
        shapes = [(1, [2,3]), (1, [4,5]), (1, [6,7])]
    else:
        shapes = [(2, [2,3,4,5]), (1, [6,7])]
    choices = [[(), (0,)] if near else [(), (0,), (1,)] for _ in shapes]
    if not three_tangents:
        choices[0] = [flags for flags in choices[0] if flags] + [(0,1)]

    chains = [[0,1]] if near else [[0], [1]]
    for flags in product(*choices):
        components = [
            (plane(degree, base + list(used)), 1)
            for (degree, base), used in zip(shapes, flags)
        ]
        for chain in chains:
            coefficient = sum(i in used for i in chain for used in flags)
            if coefficient:
                components.append((exceptional(chain[-1]), coefficient))

        prior_bound = sum(0 in used for used in flags) if near else 0
        for sides in product(range(2), repeat=len(components)):
            if sides[0] != 0:   # Fix the ordering of the two axes.
                continue
            fixed_parts = [
                add(zero, *(multiple(n, curve) for (curve,n), side
                            in zip(components,sides) if side == axis))
                for axis in (0,1)
            ]
            if any(intersection(input_class, part) != 3 for part in fixed_parts):
                continue

            for weights in product(range(prior_bound + 1), repeat=2):
                fixed = [add(part, multiple(n, prior)) for part,n in zip(fixed_parts,weights)]
                movable = [add(input_class, multiple(-1, part)) for part in fixed]
                if any(pencil_row(divisor) not in pencil_rows for divisor in movable):
                    continue
                curves = [curve for curve,_ in components] + [conductor_line]
                if near:
                    curves.append(prior)
                if any(intersection(divisor, curve) < 0 for divisor in movable for curve in curves):
                    continue
                yield flags, sides, weights, movable


for near in (False, True):
    assert not list(layouts(near, three_tangents=True))
    solutions = list(layouts(near, three_tangents=False))
    if near:
        expected = {(((0,), ()), (1,1))}
    else:
        expected = {(((j,), tail), (0,0)) for j in (0,1) for tail in ((), (j,))}
    assert {(flags, weights) for flags, _, weights, _ in solutions} == expected
    for flags, sides, _, (quad, cubic) in solutions:
        assert sides == (0,1,1)
        centre = flags[0][0]
        assert intersection(input_class, plane(2, [2,3,4,5,centre])) == 3
        assert cubic == plane(3, [2,3,4,5,centre,centre,1-centre])
        assert quad == plane(2, [6,7,centre if near else 1-centre])
        assert intersection(cubic, quad) == (4 if near else 5)

print('Three tangents excluded. All five ordered conic layouts and both pencil products verified.')
