"""Check the cyclic equations in thm:graded-order-eight-bound over Z[r,i].
Optional --atlas PATH checks the exact fixed as4 CSV (use - for stdin).
No external tables are needed for the polynomial identities.
"""
import argparse
from collections import Counter
import csv
import hashlib
import io
import sys

import sympy as sp


def check_top(letters, relations, signs):
    # Words are tensor coordinates, not residues modulo the relations.
    signs = dict(zip(letters + "t", signs + (1,), strict=True))
    top = Counter()
    for x, relation in zip(letters, relations, strict=True):
        for word, coeff in relation.items():
            for comm, factor in (("t" + x, 1), (x + "t", -1)):
                top[comm + word] += factor * coeff
                top[word + comm] += signs[x] * factor * coeff
    assert top["t" + letters[0] + letters[1] + letters[2 if letters == "xyz" else 1]] == 1
    for word in top:
        assert sp.expand(top[word] + signs[word[0]] * top[word[1:] + word[0]]) == 0
    print(letters, "nonzero words", sum(bool(sp.expand(c)) for c in top.values()))


def check_atlas(data):
    blob = b"blob %d\0" % len(data) + data
    assert hashlib.sha1(blob).hexdigest() == "e7936f57142f77f52b7d4fdd8619c95d42ecc6bb"
    counts = Counter()
    seen = set()
    for row in csv.DictReader(io.StringIO(data.decode())):
        n = int(row["order"])
        spec = tuple(map(int, row["exponents"].split()))
        assert len(spec) == 4 and all(0 <= a < n for a in spec)
        assert spec == tuple(sorted(spec)) and (n, spec) not in seen
        seen.add((n, spec))
        assert n == 1 or any(a % 2 for a in spec)
        assert (row["operation"] == "opposite") == (
            n == 4 and spec in {(1, 3, 3, 3), (3, 3, 3, 3)})
        counts[n, tuple(sorted(Counter(spec).values()))] += 1
    assert counts == {
        (1, (4,)): 1,
        (2, (4,)): 1, (2, (2, 2)): 1, (2, (1, 3)): 2,
        (4, (1, 1, 2)): 8, (4, (1, 1, 1, 1)): 1, (4, (2, 2)): 1,
        (4, (1, 3)): 2, (4, (4,)): 2,
        (8, (1, 1, 2)): 6, (8, (1, 3)): 2, (8, (1, 1, 1, 1)): 1, (8, (2, 2)): 2,
        (16, (1, 1, 1, 1)): 2, (16, (1, 1, 2)): 6}
    print("verified fixed atlas rows", len(seen))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--atlas")
    args = parser.parse_args()
    r, i = sp.symbols("r i")
    check_top("xyz", ({"yz": 1, "zy": -r, "tt": -1},
                      {"zx": 1, "xz": -r},
                      {"xy": 1, "yx": -r, "zz": i}), (1, 1, 1))
    check_top("ubc", ({"bb": 1, "cc": 1}, {"bu": 1, "ub": -1},
                      {"cu": 1, "uc": 1, "tt": -1}), (1, -1, 1))
    if args.atlas == "-":
        check_atlas(sys.stdin.buffer.read())
    elif args.atlas:
        with open(args.atlas, "rb") as source:
            check_atlas(source.read())
