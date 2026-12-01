"""Check the chain counts of the degree-three fundamental-cycle residual."""
from itertools import product


def partitions(n, floor=1):
    if not n:
        yield ()
    for k in range(floor, n + 1):
        for tail in partitions(n-k, k):
            yield (k, *tail)


line_cases = terminal_cases = 0
for lengths in partitions(8):
    for old in product(*(range(n+1) for n in lengths)):
        if sum(old) != 5:
            continue
        new = tuple(n-a for n, a in zip(lengths, old))
        for support in [None, *range(len(lengths))]:
            used = tuple(t + (c == support) for c, t in enumerate(new))
            if any(n > size for n, size in zip(used, lengths)):
                continue
            line_degree = 4 - sum(used)
            terminal_weight = sum(n - t for n, t in zip(used, new))
            assert line_degree + terminal_weight == 1
            if support is not None:
                assert line_degree == 0 and sum(used) == 4
                terminal_cases += 1
                continue
            for kernel_only in (0, 1):
                old_degree = 3 - sum(min(a,n) for a,n in zip(old,used)) - kernel_only
                if old_degree:
                    continue
                unmatched = sum(max(t-a, 0) for a,t in zip(old,new))
                assert line_degree == 1 and unmatched == kernel_only
                if not kernel_only:
                    assert all(t <= a for a,t in zip(old,new))
                line_cases += 1
assert line_cases and terminal_cases
print('Verified marked partitions:', line_cases, 'residual lines and', terminal_cases, 'terminal choices.')
