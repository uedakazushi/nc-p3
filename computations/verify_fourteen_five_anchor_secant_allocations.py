"""Enumerate the remaining incidence allocations in the fourteen-site five-anchor case.

Vertex 0 is the triple site. Vertices 1--4 are the double sites.
The sides stay ordered. A pair of edges records evaluation at the same simple
mark, not necessarily secants with the same endpoints in the two sides.
The output is a catalogue of incidence candidates, without a realization test.
"""

from __future__ import annotations

from argparse import ArgumentParser
from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations, product
from math import comb, factorial

EDGES = tuple(combinations(range(5), 2))
EDGE_INDEX = {edge: index for index, edge in enumerate(EDGES)}
SIDE_SIZES = tuple(range(3, 7))
PROFILES = tuple((left, right) for left in SIDE_SIZES for right in SIDE_SIZES if left + right >= 9)
ANCHOR_ACTION = tuple(
    tuple(EDGE_INDEX[tuple(sorted((vertices[i], vertices[j])))] for i, j in EDGES)
    for vertices in ((0, *permutation) for permutation in permutations(range(1, 5)))
)


def is_four_clique(edges: tuple[int, ...]) -> bool:
    return len(edges) == 6 and len({vertex for edge in edges for vertex in EDGES[edge]}) == 4


def has_triangle(edges: tuple[int, ...]) -> bool:
    edge_set = set(edges)
    return any(
        {EDGE_INDEX[a, b], EDGE_INDEX[a, c], EDGE_INDEX[b, c]} <= edge_set
        for a, b, c in combinations(range(5), 3)
    )


def is_five_cycle(edges: tuple[int, ...]) -> bool:
    return len(edges) == 5 and all(sum(v in EDGES[e] for e in edges) == 2 for v in range(5))


def side_graphs(
    size: int, exclude_clique: bool, triangle_free: bool = False,
    *, exclude_triple_hub: bool = False, exclude_five_cycle: bool = False
) -> tuple[tuple[int, ...], ...]:
    return tuple(
        edges for edges in combinations(range(len(EDGES)), size)
        if (not exclude_clique or not is_four_clique(edges))
        and (not triangle_free or not has_triangle(edges))
        and (not exclude_five_cycle or not is_five_cycle(edges))
        and (not exclude_triple_hub or size != 5 or sum(0 in EDGES[e] for e in edges) != 3)
    )


def move_edges(edges: tuple[int, ...], action: tuple[int, ...]) -> tuple[int, ...]:
    return tuple(sorted(action[edge] for edge in edges))


def side_representatives(
    size: int, exclude_clique: bool, triangle_free: bool = False,
    *, exclude_triple_hub: bool = False, exclude_five_cycle: bool = False
):
    for edges in side_graphs(
        size, exclude_clique, triangle_free,
        exclude_triple_hub=exclude_triple_hub, exclude_five_cycle=exclude_five_cycle,
    ):
        if all(edges <= move_edges(edges, action) for action in ANCHOR_ACTION):
            yield edges


def orbit_representatives(
    left_size: int, right_size: int, exclude_clique: bool, triangle_free: bool = False,
    *, exclude_triple_hub: bool = False, exclude_five_cycle: bool = False,
    distinct_matched_edges: bool = False,
):
    """Yield the ordered edge sets and their partial matching, once per orbit."""
    overlap = left_size + right_size - 9
    right_graphs = side_graphs(
        right_size, exclude_clique, triangle_free,
        exclude_triple_hub=exclude_triple_hub, exclude_five_cycle=exclude_five_cycle,
    )
    for left in side_representatives(
        left_size, exclude_clique, triangle_free,
        exclude_triple_hub=exclude_triple_hub, exclude_five_cycle=exclude_five_cycle,
    ):
        stabilizer = [action for action in ANCHOR_ACTION if move_edges(left, action) == left]
        for right in right_graphs:
            right_images = [move_edges(right, action) for action in stabilizer]
            if right != min(right_images):
                continue
            joint_stabilizer = [
                action for action, image in zip(stabilizer, right_images)
                if image == right
            ]
            for matched_left in combinations(left, overlap):
                for matched_right in permutations(right, overlap):
                    matching = tuple(zip(matched_left, matched_right))
                    if distinct_matched_edges and any(i == j for i, j in matching):
                        continue
                    if len(joint_stabilizer) == 1 or all(
                        matching <= tuple(sorted((action[i], action[j]) for i, j in matching))
                        for action in joint_stabilizer
                    ):
                        yield left, right, matching


def edge_cycles(action: tuple[int, ...]) -> tuple[tuple[int, ...], ...]:
    remaining = set(range(len(action)))
    cycles = []
    while remaining:
        start = min(remaining)
        cycle = []
        edge = start
        while edge in remaining:
            remaining.remove(edge)
            cycle.append(edge)
            edge = action[edge]
        cycles.append(tuple(cycle))
    return tuple(cycles)


def fixed_matching_count(left: tuple[int, ...], right: tuple[int, ...], overlap: int) -> int:
    """Count matchings of invariant edge sets with the indicated cycle counts."""
    count = 0
    ranges = (range(min(a, b) + 1) for a, b in zip(left, right))
    for choices in product(*ranges):
        if sum(length * selected for length, selected in enumerate(choices, 1)) == overlap:
            count += matching_choices(left, right, choices)
    return count


def matching_choices(left: tuple[int, ...], right: tuple[int, ...], choices: tuple[int, ...]) -> int:
    count = 1
    for length, (a, b, selected) in enumerate(zip(left, right, choices), 1):
        count *= comb(a, selected) * comb(b, selected) * factorial(selected) * length**selected
    return count


@lru_cache(maxsize=None)
def distinct_fixed_matching_count(
    left: tuple[int, ...], right: tuple[int, ...], common: tuple[int, ...], overlap: int
) -> int:
    """Use inclusion-exclusion on common cycles matched by the identity."""
    count = 0
    for forced in product(*(range(c + 1) for c in common)):
        forced_size = sum(length * n for length, n in enumerate(forced, 1))
        if forced_size > overlap:
            continue
        multiplicity = (-1) ** sum(forced)
        for available, chosen in zip(common, forced):
            multiplicity *= comb(available, chosen)
        remaining_left = tuple(l - n for l, n in zip(left, forced))
        remaining_right = tuple(r - n for r, n in zip(right, forced))
        count += multiplicity * fixed_matching_count(remaining_left, remaining_right, overlap - forced_size)
    return count


def edge_cycle_signature(mask: int, cycles: tuple[tuple[int, ...], ...], max_length: int) -> tuple[int, ...]:
    counts = [0] * max_length
    for index, cycle in enumerate(cycles):
        if mask & (1 << index):
            counts[len(cycle) - 1] += 1
    return tuple(counts)


def burnside_counts(
    exclude_clique: bool, triangle_free: bool = False,
    *, exclude_triple_hub: bool = False, exclude_five_cycle: bool = False,
    distinct_matched_edges: bool = False,
) -> dict[tuple[int, int], int]:
    fixed_totals = Counter()
    graphs = {
        size: side_graphs(
            size, exclude_clique, triangle_free,
            exclude_triple_hub=exclude_triple_hub, exclude_five_cycle=exclude_five_cycle,
        )
        for size in SIDE_SIZES
    }
    for action in ANCHOR_ACTION:
        cycles = edge_cycles(action)
        max_length = max(map(len, cycles))
        fixed_masks = {
            size: tuple(
                sum(1 << i for i, cycle in enumerate(cycles) if cycle[0] in edges)
                for edges in edge_sets if move_edges(edges, action) == edges
            )
            for size, edge_sets in graphs.items()
        }

        @lru_cache(maxsize=None)
        def signature(mask):
            return edge_cycle_signature(mask, cycles, max_length)

        cycle_counts = {
            size: Counter(signature(mask) for mask in masks)
            for size, masks in fixed_masks.items()
        }
        for left_size, right_size in PROFILES:
            overlap = left_size + right_size - 9
            if distinct_matched_edges and overlap:
                fixed_totals[left_size, right_size] += sum(
                    distinct_fixed_matching_count(signature(left), signature(right), signature(left & right), overlap)
                    for left in fixed_masks[left_size] for right in fixed_masks[right_size]
                )
            else:
                fixed_totals[left_size, right_size] += sum(
                    left_count * right_count * fixed_matching_count(left, right, overlap)
                    for left, left_count in cycle_counts[left_size].items()
                    for right, right_count in cycle_counts[right_size].items()
                )
    assert all(value % len(ANCHOR_ACTION) == 0 for value in fixed_totals.values())
    return {profile: fixed_totals[profile] // len(ANCHOR_ACTION) for profile in PROFILES}


def describe(edges: tuple[int, ...]) -> str:
    return ",".join("".join(map(str, EDGES[edge])) for edge in edges)


def triple_role(edges: tuple[int, ...]) -> str:
    if len(edges) == 4:
        return "four"
    degrees = [sum(vertex in EDGES[e] for e in edges) for vertex in range(5)]
    hub = degrees.index(3)
    if degrees[0] == 1:
        return "leaf"
    return "near" if EDGE_INDEX[0, hub] in edges else "far"


def main() -> None:
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--pair", type=int, nargs=2, metavar=("LEFT", "RIGHT"))
    parser.add_argument("--list", action="store_true", help="stream one selected profile in TSV")
    parser.add_argument("--check-orbits", action="store_true", help="check counts by generation")
    parser.add_argument("--graphs", type=int, choices=SIDE_SIZES, help="list one-side graph representatives")
    parser.add_argument("--include-clique", action="store_true", help="retain the excluded K4")
    parser.add_argument("--triangle-free", action="store_true", help="apply the triangle exclusion")
    parser.add_argument("--max-five", action="store_true", help="apply the six-secant exclusion")
    parser.add_argument(
        "--exclude-triple-hub", action="store_true", help="exclude a triple anchor at a five-edge hub"
    )
    parser.add_argument("--exclude-five-cycle", action="store_true", help="apply the five-cycle exclusion")
    parser.add_argument("--pendant-roles", action="store_true", help="count by triple-site role")
    parser.add_argument(
        "--distinct-matched-edges", action="store_true", help="exclude matching a shared mark to the same edge"
    )
    args = parser.parse_args()
    if args.pendant_roles and (
        args.graphs or args.list or not (
            args.triangle_free and args.max_five and args.exclude_triple_hub and args.exclude_five_cycle
        )
    ):
        parser.error("--pendant-roles requires the triangle, six-edge, triple-hub and five-cycle exclusions")
    if args.exclude_triple_hub and not args.triangle_free:
        parser.error("--exclude-triple-hub requires --triangle-free")
    allowed_profiles = tuple(profile for profile in PROFILES if not args.max_five or max(profile) <= 5)
    pair = tuple(args.pair) if args.pair else None
    if pair is not None and pair not in PROFILES:
        parser.error("require side sizes 3--6 with sum at least nine")
    if pair is not None and pair not in allowed_profiles:
        parser.error("--max-five requires both sides to have at most five edges")
    if args.list and pair is None:
        parser.error("--list requires --pair")
    exclude_clique = not args.include_clique
    if args.graphs is not None:
        if args.max_five and args.graphs > 5:
            parser.error("--max-five excludes six-edge graphs")
        if args.pair or args.list or args.check_orbits:
            parser.error("--graphs lists one side without matching profiles")
        for graph in side_representatives(
            args.graphs, exclude_clique, args.triangle_free,
            exclude_triple_hub=args.exclude_triple_hub, exclude_five_cycle=args.exclude_five_cycle,
        ):
            print(describe(graph))
        return
    counts = burnside_counts(
        exclude_clique, args.triangle_free,
        exclude_triple_hub=args.exclude_triple_hub, exclude_five_cycle=args.exclude_five_cycle,
        distinct_matched_edges=args.distinct_matched_edges,
    )
    profiles = (pair,) if pair else allowed_profiles
    if args.list:
        print("left\tright\tshared_edge_pairs")
    for profile in profiles:
        if args.list or args.check_orbits or args.pendant_roles:
            observed = 0
            roles = Counter()
            for left, right, matching in orbit_representatives(
                *profile, exclude_clique, args.triangle_free,
                exclude_triple_hub=args.exclude_triple_hub, exclude_five_cycle=args.exclude_five_cycle,
                distinct_matched_edges=args.distinct_matched_edges,
            ):
                observed += 1
                if args.pendant_roles:
                    roles[triple_role(left), triple_role(right)] += 1
                if args.list:
                    shared = ";".join(
                        f"{describe((i,))}={describe((j,))}" for i, j in matching
                    )
                    print(f"{describe(left)}\t{describe(right)}\t{shared}")
            assert observed == counts[profile], (profile, observed, counts[profile])
            for (left_role, right_role), count in sorted(roles.items()):
                print(left_role, right_role, count, sep="\t")
        if not args.list:
            print(*profile, counts[profile], sep="\t")
    if not args.list and pair is None:
        print("total", sum(counts[profile] for profile in profiles), sep="\t")


if __name__ == "__main__":
    main()
