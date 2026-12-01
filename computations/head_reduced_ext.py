"""Exact head quotients of the existing four-term CutExt complex.

2026-12-02 / v2. verify() establishes that every fixed-j head complex
has cohomology only at its last term. The paper proves this condition
necessary for first-Serre purity of any standard two-window cut. Head
concentration alone is not sufficient for first-Serre purity or AS regularity;
a Boolean control is checked in scripts/check_head_linear_resolutions.py.

The projection onto the a=0 summand modulo head boundaries is then a
natural quasi-isomorphism, using the finite filtration by j=a+p.
The induced tail maps are checked over Q on every raw basis vector.
The original quadratic-dual tail maps are also checked against the two
B-relation windows. Thus the reduced differential squares to zero for
every right B-module, without expanding large module-dependent products.
"""

from functools import lru_cache
from itertools import product

from two_window_ext import add_scaled, quotient_images
from verify_quartic_obstruction import exact_rank


class HeadReducedExt:
    def __init__(self, cut):
        self.cut = cut
        self.certified = False

    @lru_cache(maxsize=16)
    def head(self, endpoint, total):
        """Fixed j=total head complex; degrees p=0,...,j."""
        bases = []
        for p in range(total + 1):
            a = total - p
            bases.append(list(product(
                range(len(self.cut.frame('path', a, endpoint - a)[0])),
                range(len(self.cut.frame('dual', a, p)[0]))))
                if a <= endpoint else [])
        maps = []
        for p in range(total):
            a = total - p
            indices = {word: i for i, word in enumerate(bases[p + 1])}
            columns = []
            for u, v in bases[p]:
                column = {}
                for x in range(4):
                    for b, h in self.cut.extend(
                            'path', a, endpoint - a, 'left', u, x).items():
                        for z, k in self.cut.extend(
                                'dual', a, p, 'left', v, x).items():
                            add_scaled(column, {indices[b, z]: h * k}, 1)
                columns.append(column)
            maps.append(columns)
        return bases, maps

    @lru_cache(maxsize=16)
    def quotient(self, endpoint, p):
        """Last head quotient: dimension, projection columns, representatives."""
        bases, maps = self.head(endpoint, p)
        boundaries = maps[-1] if p else []
        dimension, images = quotient_images(len(bases[-1]), boundaries)
        representatives = []
        for q in range(dimension):
            representatives.append(next(i for i, image in enumerate(images)
                                        if image == {q: 1}))
        return dimension, images, representatives

    @lru_cache(maxsize=48)
    def projected_raw_tail(self, endpoint, p, letter):
        """Projection after the unsigned tail on all a=0 raw vectors."""
        source = self.head(endpoint, p)[0][-1]
        target = self.head(endpoint, p + 1)[0][-1]
        target_indices = {word: i for i, word in enumerate(target)}
        images = self.quotient(endpoint, p + 1)[1]
        columns = []
        for u, v in source:
            column = {}
            for z, value in self.cut.extend('dual', 0, p, 'right', v, letter).items():
                add_scaled(column, images[target_indices[u, z]], value)
            columns.append(column)
        return columns

    @lru_cache(maxsize=48)
    def arrow(self, endpoint, p, letter):
        """Unsigned induced tail on quotient bases; verify() checks descent."""
        raw_tail = self.projected_raw_tail(endpoint, p, letter)
        return [raw_tail[representative]
                for representative in self.quotient(endpoint, p)[2]]

    def verify(self):
        """Certify all head quotients and the induced operators exactly over Q."""
        records = []
        projection_checks = 0
        intertwining_checks = 0
        for endpoint in range(4):
            for total in range(4):
                bases, maps = self.head(endpoint, total)
                dimensions = list(map(len, bases))
                for first, second in zip(maps, maps[1:]):
                    for column in first:
                        result = {}
                        for index, value in column.items():
                            add_scaled(result, second[index], value)
                        assert not result, ('head square', endpoint, total)
                ranks = [exact_rank(matrix) for matrix in maps]
                cohomology = [dimensions[p] - ([0] + ranks)[p]
                              - (ranks + [0])[p] for p in range(total + 1)]
                assert all(value == 0 for value in cohomology[:-1]), (
                    'head is not concentrated at its last term', endpoint, total, cohomology)
                dimension, images, _ = self.quotient(endpoint, total)
                assert dimension == cohomology[-1]
                if total:
                    for boundary in maps[-1]:
                        result = {}
                        for index, value in boundary.items():
                            add_scaled(result, images[index], value)
                        assert not result, ('projection of boundary', endpoint, total)
                        projection_checks += 1
                records.append({'endpoint': endpoint, 'total': total,
                                'terms': dimensions, 'ranks': ranks,
                                'cohomology': cohomology})
            for p in range(3):
                projection = self.quotient(endpoint, p)[1]
                for letter in range(4):
                    raw_tail = self.projected_raw_tail(endpoint, p, letter)
                    induced = self.arrow(endpoint, p, letter)
                    for index, image in enumerate(projection):
                        result = {}
                        for q, value in image.items():
                            add_scaled(result, induced[q], value)
                        assert result == raw_tail[index], (
                            'tail does not descend', endpoint, p, letter, index)
                        intertwining_checks += 1

        # The raw quadratic-dual tail satisfies the B-relations. Together
        # with P T_x = A_x P above this certifies the reduced d^2=0 for
        # arbitrary B-module arrow matrices. Only spaces of dimension <=16
        # are used here.
        quadratic_checks = 0
        for p in range(2):
            relations = [{4 * x + y: value for (x, y), value in relation.items()}
                         for relation in self.cut.windows[p]]
            dimension, images = quotient_images(16, relations)
            assert dimension == 10
            source = self.cut.frame('dual', 0, p)[0]
            target = self.cut.frame('dual', 0, p + 2)[0]
            for q in range(len(source)):
                compositions = [{} for _ in target]
                for x, y in product(range(4), repeat=2):
                    for middle, left in self.cut.extend('dual', 0, p, 'right', q, x).items():
                        for end, right in self.cut.extend(
                                'dual', 0, p + 1, 'right', middle, y).items():
                            add_scaled(compositions[end], {4 * x + y: left * right}, 1)
                for vector in compositions:
                    result = {}
                    for index, value in vector.items():
                        add_scaled(result, images[index], value)
                    assert not result, ('quadratic tail identity', p, q)
                    quadratic_checks += 1
        self.certified = True
        return {'head_complexes': records, 'boundary_projections': projection_checks,
                'tail_intertwining': intertwining_checks,
                'quadratic_tail_identities': quadratic_checks}

    def complex(self, row, offset, endpoint):
        """The reduced Ext complex for M_a=row[offset+a].

        Requires verify() and, separately, that row with this offset is
        a right module for the cut. The caller must justify the latter.
        """
        if not self.certified:
            raise ValueError('verify the head reduction before evaluating it on a module')
        dimensions = [self.quotient(endpoint, p)[0] * row.dimension(offset + p)
                      for p in range(4)]
        maps = []
        for p in range(3):
            columns = []
            target_dimension = row.dimension(offset + p + 1)
            for q, b in product(range(self.quotient(endpoint, p)[0]),
                                range(row.dimension(offset + p))):
                column = {}
                for x in range(4):
                    for u, value in self.arrow(endpoint, p, x)[q].items():
                        for target, coefficient in row.arrows[offset + p][4 * b + x].items():
                            add_scaled(column, {u * target_dimension + target:
                                               value * coefficient}, (-1) ** (p + 1))
                columns.append(column)
            maps.append(columns)
        return dimensions, maps
