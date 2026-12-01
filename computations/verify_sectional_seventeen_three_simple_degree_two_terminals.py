"""Enumerate the paired old/input chains for a fundamental cycle of input degree two."""
from itertools import product


def local_choices(a, t, is_unused_support):
    epsilon = a - t
    assert 0 <= epsilon <= 2
    # w is the number of common centres used. u records use of the final unused one.
    for w in range(a + 1):
        for u in range(1 + is_unused_support):
            if w + u != epsilon + is_unused_support:
                continue
            if u and w < a:
                continue
            for x in range(w, a + t + 1):
                if w < a and x != w:
                    continue
                if x < w or (u and x > a):
                    continue
                yield x, u


def partitions(t, omitted, lower=(0, 0)):
    if not t and not omitted:
        yield []
        return
    for new in range(t + 1):
        for extra in range(omitted + 1):
            if (new, extra) >= lower and new + extra:
                for tail in partitions(t-new, omitted-extra, (new, extra)):
                    yield [(new, extra)] + tail


types = set()
for clusters in partitions(3, 2):
    for b0 in range(len(clusters) + 1):
        chain_data = clusters + ([(0,0)] if b0 == len(clusters) else [])
        choices = [local_choices(t + e, t, b == b0) for b,(t,e) in enumerate(chain_data)]
        for selected in product(*choices):
            x = sum(pair[0] for pair in selected)
            used = selected[b0][1]
            d = [pair[0] - e for pair, (t,e) in zip(selected,chain_data)]
            assert all(v == 0 for b,v in enumerate(d) if b != b0)
            assert d[b0] == x - 2 and 2 <= x <= 4
            assert bool(used) == (x == 2)
            if x == 4:
                t,e = chain_data[b0]
                assert t == 1 and selected[b0][0] == 2*t + e
            types.add(x)
assert types == {2,3,4}
print("All paired free-chain profiles force one terminal support and the three listed cases.")
