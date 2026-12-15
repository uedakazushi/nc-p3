"""Four partial matchings on nine vertices, with propagation across adjacent colors.

No field arithmetic. Bit i of a mask indicates the presence of color i.
The answer counts feasible multisets of masks, not isomorphism classes of graphs.
"""
from functools import lru_cache
from itertools import combinations_with_replacement


@lru_cache(None)
def matchings(vertices):
    """All perfect matchings, as sorted pairs with smaller endpoint first."""
    if not vertices:
        return ((),)
    return tuple(
        ((vertices[0], vertices[j]),) + tail
        for j in range(1, len(vertices))
        for tail in matchings(vertices[1:j] + vertices[j + 1:])
    )


def consistent(supports, partial):
    # Every path of colors j,i,j requires the opposite of i on its endpoints.
    for i, middle in partial.items():
        for j in ((i - 1) % 4, (i + 1) % 4):
            if j not in partial:
                continue
            outer = partial[j]
            opposite = (i + 2) % 4
            for a, b in middle.items():
                if a > b or a not in outer or b not in outer:
                    continue
                x, y = outer[a], outer[b]
                if x not in supports[opposite] or y not in supports[opposite]:
                    return False
                if opposite in partial:
                    if partial[opposite][x] != y:
                        return False
                elif any(m.get(x) == y for m in partial.values()):
                    return False
    return True


def feasible(masks):
    supports = [tuple(v for v, mask in enumerate(masks) if mask & (1 << i))
                for i in range(4)]
    if any(len(s) % 2 for s in supports):
        return False
    order = sorted(range(4), key=lambda i: len(supports[i]))

    def extend(partial):
        if len(partial) == 4:
            return True
        i = order[len(partial)]
        for pairs in matchings(supports[i]):
            if any(m.get(x) == y for m in partial.values() for x, y in pairs):
                continue
            new = {x: y for x, y in pairs}
            new.update({y: x for x, y in pairs})
            candidate = {**partial, i: new}
            if consistent(supports, candidate) and extend(candidate):
                return True
        return False

    return extend({})


if __name__ == "__main__":
    for n, count in enumerate((1, 1, 3, 15, 105)):
        assert len(matchings(tuple(range(2 * n)))) == count
    for m in range(2, 10):
        types = list(combinations_with_replacement((1, 2, 4, 8, 3, 6, 12, 9), 9 - m))
        hits = sum(feasible((15,) * m + rest) for rest in types)
        print(m, len(types), hits)
        assert hits == (4 if m == 2 else 0)

    # Separate test: isolated vertices and opposite pairs are now allowed.
    # Each color is used on at least six vertices and degree three is absent.
    # 4m + 2(9-m) >= 24 forces m >= 3.
    candidates = []
    for m in range(3, 10):
        for rest in combinations_with_replacement((0, 1, 2, 4, 8, 3, 5, 6, 9, 10, 12), 9 - m):
            masks = (15,) * m + rest
            if all(sum(t >> i & 1 for t in masks) in (6, 8) for i in range(4)):
                candidates.append(masks)
    assert len(candidates) == 131
    allowed = [masks for masks in candidates if feasible(masks)]
    assert allowed == [(15,) * 3 + (5,) * 3 + (10,) * 3, (15,) * 8 + (0,)]
    print("Dense supports with possible isolates:", len(candidates), allowed)
