#!/usr/bin/env python3
"""Enumerate dense side graphs and paired secant incidences for six double sites."""

from collections import Counter, defaultdict
from itertools import combinations, combinations_with_replacement, permutations

from verify_fourteen_five_anchor_secant_allocations import (
    distinct_fixed_matching_count, edge_cycle_signature, edge_cycles,
)


VERTICES = tuple(range(1, 7))
EDGES = tuple(combinations(VERTICES, 2))
INDEX = {edge: i for i, edge in enumerate(EDGES)}
TRIANGLES = tuple(sum(1 << INDEX[edge] for edge in combinations(triple, 2))
                  for triple in combinations(VERTICES, 3))


def edge_actions():
    for left, right in zip(VERTICES, VERTICES[1:]):
        image = dict(zip(VERTICES, VERTICES))
        image[left], image[right] = right, left
        yield tuple(INDEX[tuple(sorted((image[a], image[b])))] for a, b in EDGES)


def edge_masks(size, forbidden):
    for chosen in combinations(range(len(EDGES)), size):
        graph = sum(1 << i for i in chosen)
        if all(graph & mask != mask for mask in forbidden):
            yield graph



def graph_orbits(size, forbidden=TRIANGLES):
    actions = tuple(edge_actions())
    pending = set(edge_masks(size, forbidden))
    result = []
    while pending:
        representative = min(pending)
        orbit = {representative}
        frontier = [representative]
        while frontier:
            graph = frontier.pop()
            for action in actions:
                image = sum(1 << target for i, target in enumerate(action) if graph & (1 << i))
                if image not in orbit:
                    orbit.add(image)
                    frontier.append(image)
        assert orbit <= pending
        pending.difference_update(orbit)
        label = ",".join(f"{a}{b}" for i, (a, b) in enumerate(EDGES) if representative & (1 << i))
        result.append((label, len(orbit)))
    return result


def contains_k23(label):
    neighbors = {v: set() for v in VERTICES}
    for edge in label.split(","):
        left, right = map(int, edge)
        neighbors[left].add(right)
        neighbors[right].add(left)
    return any(len(neighbors[left] & neighbors[right]) >= 3
               for left, right in combinations(VERTICES, 2))


def k23_masks():
    for pair in combinations(VERTICES, 2):
        for triple in combinations((v for v in VERTICES if v not in pair), 3):
            yield sum(1 << INDEX[tuple(sorted((a, b)))] for a in pair for b in triple)


def triangle_count(graph):
    return sum(graph & triangle == triangle for triangle in TRIANGLES)


def conjugacy_representatives():
    representatives = {}
    multiplicities = Counter()
    for image in permutations(VERTICES):
        signature = tuple(sorted(map(len, edge_cycles(tuple(v-1 for v in image)))))
        multiplicities[signature] += 1
        if signature not in representatives:
            representatives[signature] = tuple(
                INDEX[tuple(sorted((image[a-1], image[b-1])))] for a, b in EDGES
            )
    return [(multiplicities[signature], action) for signature, action in representatives.items()]


def triangle_path_end_masks():
    for triangle in combinations(VERTICES, 3):
        outside = tuple(v for v in VERTICES if v not in triangle)
        for first, middle, last in permutations(outside):
            for left in triangle:
                for right in triangle:
                    edges = (*combinations(triangle, 2), (first, middle), (middle, last),
                             (first, left), (last, right))
                    yield sum(1 << INDEX[tuple(sorted(edge))] for edge in edges)


def paired_incidence_counts(forbidden):
    by_type = defaultdict(list)
    for size in range(1, 8):
        for graph in edge_masks(size, forbidden):
            by_type[size, triangle_count(graph)].append(graph)
    assert tuple(len(by_type.get((size, 0), ())) for size in range(1, 8)) == (
        15, 105, 435, 1125, 1773, 1500, 360,
    )
    print("graphs with one triangle by edge count",
          tuple(len(by_type.get((size, 1), ())) for size in range(1, 8)))
    totals = Counter()
    for multiplicity, action in conjugacy_representatives():
        cycles = edge_cycles(action)
        width = max(map(len, cycles))
        cycle_masks = tuple(sum(1 << edge for edge in cycle) for cycle in cycles)
        fixed = {}
        for key, edge_sets in by_type.items():
            fixed[key] = []
            for graph in edge_sets:
                present = tuple(graph & mask for mask in cycle_masks)
                if all(value in (0, mask) for value, mask in zip(present, cycle_masks)):
                    fixed[key].append(sum(1 << i for i, value in enumerate(present) if value))
        signatures = {mask: edge_cycle_signature(mask, cycles, width)
                      for masks in fixed.values() for mask in masks}
        for left_key, right_key in combinations_with_replacement(sorted(fixed), 2):
            left_size, _ = left_key
            right_size, _ = right_key
            overlap = left_size+right_size-8
            if overlap < 0:
                continue
            left, right = fixed[left_key], fixed[right_key]
            if overlap == 0:
                subtotal = len(left)*len(right)
            elif width == 1:
                # Group identity terms by their number of common edges.
                intersections = Counter((a & b).bit_count() for a in left for b in right)
                subtotal = sum(count*distinct_fixed_matching_count(
                    (left_size,), (right_size,), (common,), overlap
                ) for common, count in intersections.items())
            else:
                subtotal = sum(distinct_fixed_matching_count(
                    signatures[a], signatures[b],
                    edge_cycle_signature(a & b, cycles, width), overlap
                ) for a in left for b in right)
            totals[left_key, right_key] += multiplicity*subtotal
    assert not any(n % 720 for n in totals.values())
    return {pair: n//720 for pair, n in sorted(totals.items())}



def main():
    expected = {
        7: [
            ("13,14,15,16,23,24,25", 120),
            ("13,15,16,23,25,26,34", 180),
            ("14,15,16,23,25,26,34", 180),
            ("14,15,16,24,26,34,35", 180),
        ],
        8: [
            ("13,14,15,16,23,24,25,26", 15),
            ("14,15,16,24,25,26,34,35", 90),
        ],
    }
    for size, representatives in expected.items():
        actual = graph_orbits(size)
        assert actual == representatives
        if size == 7:
            assert [contains_k23(label) for label, _ in actual] == [True, True, False, False]
        else:
            assert all(contains_k23(label) for label, _ in actual)
        for edges, orbit_size in actual:
            print(size, edges, orbit_size)
    two_triangle_masks = tuple(sorted({a | b for a, b in combinations(TRIANGLES, 2)}))
    eight_edge_orbits = graph_orbits(8, two_triangle_masks)
    assert eight_edge_orbits == [
        ("13,14,15,16,23,24,25,26", 15),
        ("13,14,15,16,23,25,26,34", 360),
        ("14,15,16,23,24,26,34,35", 360),
        ("14,15,16,24,25,26,34,35", 90),
    ]
    print("eight-edge orbits with at most one triangle", eight_edge_orbits)
    forbidden = (*two_triangle_masks, *k23_masks(), *sorted(set(triangle_path_end_masks())))
    seven_edge_orbits = graph_orbits(7, forbidden)
    assert seven_edge_orbits == [
        ("12,14,15,16,23,25,34", 720),
        ("13,15,16,23,24,25,34", 720),
        ("14,15,16,23,25,26,34", 180),
        ("12,14,16,24,25,34,35", 360),
        ("14,15,16,24,26,34,35", 180),
    ]
    print("remaining seven-edge orbits", seven_edge_orbits)
    counts = paired_incidence_counts(forbidden)
    triangle_free = {(left_size, right_size): count
                     for ((left_size, left_triangles), (right_size, right_triangles)), count
                     in counts.items() if left_triangles == right_triangles == 0}
    assert triangle_free == {
        (1, 7): 13, (2, 6): 271, (2, 7): 720,
        (3, 5): 1226, (3, 6): 15557, (3, 7): 24114,
        (4, 4): 1977, (4, 5): 52591, (4, 6): 369057, (4, 7): 385171,
        (5, 5): 763555, (5, 6): 3611168, (5, 7): 2834713,
        (6, 6): 12843715, (6, 7): 8071643, (7, 7): 4232032,
    }
    ordered_totals = Counter()
    for (left, right), count in counts.items():
        ordered_totals[left[1] + right[1]] += count if left == right else 2*count
    assert ordered_totals == {0: 48_573_767, 1: 248_622_102, 2: 304_640_472}
    print("ordered incidence candidates by total triangle count", dict(sorted(ordered_totals.items())))
    print("ordered incidence candidates", sum(ordered_totals.values()))


if __name__ == "__main__":
    main()
