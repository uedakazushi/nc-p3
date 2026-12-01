"""Check the collinear overlap alternatives, including all marked chain lengths."""
from itertools import product


def marked_chains(old, tail, upper=(5, 3)):
    if (old, tail) == (0, 0):
        yield ()
        return
    for a in range(old + 1):
        for t in range(tail + 1):
            if (0, 0) < (a, t) <= upper:
                for rest in marked_chains(old - a, tail - t, (a, t)):
                    yield ((a, t),) + rest


def check_component_case(chains):
    old = [a for a, _ in chains]
    tails = [t for _, t in chains]
    surplus = sum(max(t - a, 0) for a, t in chains)
    if not surplus:
        return set()
    cases = set()
    for y in product(*(range(a + t + 1) for a, t in chains)):
        degree = 4 - sum(y)
        if degree < 0 or sum(min(v, a) for v, a in zip(y, old)) > 3:
            continue
        c = [v + t - a for v, (a, t) in zip(y, chains)]
        if min(c) < 0:
            continue
        assert surplus == 1 and degree in (0, 1)
        j, = (i for i, (a, t) in enumerate(chains) if t > a)
        assert sum(c) == 2 - degree and c[j] == sum(c)
        assert sum(min(v, a) for v, a in zip(y, old)) == 3
        if degree:
            assert y[j] == 0
        else:
            assert (old[j], tails[j], y[j]) == (0, 1, 1)
        cases.add(degree)
    return cases


def check_no_component(chains):
    if not any(a and t for a, t in chains):
        return False
    found = False
    for r, (a_r, t_r) in enumerate(chains):
        if not a_r:
            continue
        costs = [min(a, t) + int(i == r) for i, (a, t) in enumerate(chains)]
        if t_r == 0:  # smooth Q cannot exceed the available input jet
            costs[r] = max(2, costs[r])
        if sum(costs) > 2:
            continue
        assert min(a_r, t_r) == 1
        assert all(not a or not t for i, (a, t) in enumerate(chains) if i != r)
        assert sum(t + int(i == r) for i, (_, t) in enumerate(chains)) == 4
        found = True
    return found


def main():
    cases = set()
    no_component = 0
    for chains in marked_chains(5, 3):
        cases |= check_component_case(chains)
        no_component += check_no_component(chains)
    assert cases == {0, 1} and no_component > 0
    print("Verified both nonmatched line-factor cases and the unique overlap in the other fork.")


if __name__ == "__main__":
    main()
