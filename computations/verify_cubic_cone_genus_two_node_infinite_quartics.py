#!/usr/bin/env python3
"""Uniform lower bounds for quartics on nodal simple-infinity closed strata.

2026-12-03 / v1.  All input operators are rebuilt from the original five
sections over regular integral parameter rings. Exact generic kernel
identities imply a generic rank upper bound. Every larger minor is then
identically zero in that parameter ring, so the same rank upper bound
holds at EVERY specialization. The chosen generic kernel frame itself
need not remain independent there. In particular r+tau and r^6-1 are
never inverted in the parameter base. This distinction is essential.
"""
from __future__ import annotations
import argparse
from itertools import combinations_with_replacement
import json
from pathlib import Path
import sympy as sp
import cubic_cone_genus_two_nontriangular_infinite_source as source
from cubic_cone_genus_two_prescribed_kernel import prescribed_kernel

PIVOT_PAIRS = {'line': [[4, 0],
          [3, 1],
          [50, 3],
          [9, 2],
          [2, 5],
          [1, 15],
          [0, 35],
          [26, 65],
          [5, 37],
          [18, 51],
          [11, 42],
          [8, 6],
          [15, 4],
          [64, 12],
          [57, 10],
          [35, 66],
          [6, 17],
          [7, 7],
          [14, 8],
          [76, 31],
          [56, 11],
          [77, 69],
          [27, 52],
          [43, 67],
          [63, 13],
          [70, 28],
          [62, 14],
          [12, 22],
          [73, 34],
          [13, 18],
          [51, 68],
          [19, 43],
          [78, 64],
          [81, 61],
          [85, 48],
          [36, 53],
          [44, 54],
          [21, 21],
          [20, 23],
          [68, 30],
          [29, 24],
          [75, 32],
          [74, 33],
          [69, 29],
          [28, 44],
          [80, 62],
          [84, 49],
          [79, 63],
          [37, 50],
          [23, 9],
          [22, 25],
          [30, 27],
          [72, 60],
          [67, 57],
          [40, 26],
          [39, 55],
          [89, 38],
          [55, 58],
          [88, 41],
          [83, 59],
          [92, 40],
          [61, 47],
          [47, 19]],
 'two_lines': [[4, 0],
               [3, 1],
               [50, 3],
               [9, 2],
               [2, 5],
               [1, 15],
               [0, 35],
               [26, 65],
               [5, 37],
               [18, 51],
               [11, 42],
               [8, 6],
               [15, 4],
               [64, 12],
               [57, 10],
               [35, 66],
               [6, 17],
               [7, 7],
               [14, 8],
               [76, 31],
               [56, 11],
               [77, 69],
               [27, 52],
               [43, 67],
               [63, 13],
               [70, 28],
               [62, 14],
               [12, 22],
               [73, 34],
               [13, 18],
               [51, 68],
               [19, 43],
               [78, 64],
               [81, 61],
               [85, 48],
               [36, 53],
               [44, 54],
               [21, 21],
               [20, 23],
               [68, 30],
               [29, 24],
               [75, 32],
               [74, 33],
               [69, 29],
               [28, 44],
               [80, 62],
               [84, 49],
               [79, 63],
               [37, 50],
               [23, 9],
               [22, 25],
               [30, 27],
               [72, 60],
               [67, 57],
               [40, 26],
               [39, 55],
               [89, 38],
               [55, 58],
               [88, 20],
               [83, 59],
               [92, 40]],
 'conic': [[4, 0],
           [3, 1],
           [50, 3],
           [9, 2],
           [2, 5],
           [1, 15],
           [0, 35],
           [26, 65],
           [5, 37],
           [18, 51],
           [11, 42],
           [8, 6],
           [15, 4],
           [64, 12],
           [57, 10],
           [35, 66],
           [6, 17],
           [7, 7],
           [14, 8],
           [76, 31],
           [56, 11],
           [77, 69],
           [27, 52],
           [43, 67],
           [63, 13],
           [70, 28],
           [62, 14],
           [12, 22],
           [73, 34],
           [13, 18],
           [51, 68],
           [19, 43],
           [78, 64],
           [81, 61],
           [85, 48],
           [36, 53],
           [44, 54],
           [21, 21],
           [20, 23],
           [68, 30],
           [29, 24],
           [75, 32],
           [74, 33],
           [69, 29],
           [28, 44],
           [80, 62],
           [84, 49],
           [79, 63],
           [37, 50],
           [23, 9],
           [22, 25],
           [30, 27],
           [72, 60],
           [38, 57],
           [46, 26],
           [54, 56],
           [89, 38],
           [88, 20],
           [47, 59],
           [39, 58],
           [91, 40]],
 'conic_line': [[4, 0],
                [3, 1],
                [50, 3],
                [9, 2],
                [2, 5],
                [1, 15],
                [0, 35],
                [26, 65],
                [5, 37],
                [18, 51],
                [11, 42],
                [8, 6],
                [15, 4],
                [64, 12],
                [57, 10],
                [35, 66],
                [6, 17],
                [7, 7],
                [14, 8],
                [76, 31],
                [56, 11],
                [77, 69],
                [27, 52],
                [43, 67],
                [63, 13],
                [70, 28],
                [62, 14],
                [12, 22],
                [73, 34],
                [13, 18],
                [51, 68],
                [19, 43],
                [78, 64],
                [81, 61],
                [85, 48],
                [89, 38],
                [36, 53],
                [44, 54],
                [20, 23],
                [21, 21],
                [68, 30],
                [29, 24],
                [75, 32],
                [74, 33],
                [69, 29],
                [28, 44],
                [80, 62],
                [84, 49],
                [79, 63],
                [37, 50],
                [23, 9],
                [22, 25],
                [30, 27],
                [45, 60],
                [38, 57],
                [40, 26],
                [39, 55],
                [54, 59],
                [55, 58]]}

H, x, Z = sp.symbols("H x Z")
BRANCHES = ("line", "two_lines", "conic", "conic_line")
EXPECTED_LOWER_BOUNDS = dict(line=7, two_lines=9, conic=9, conic_line=11)


def stratum_data(branch):
    raw = source.model("node")
    r, tau, h, u, w = source.r, source.tau, source.h, source.u, source.w
    zstar = (r-tau)*(1-r**6)/(2*tau*r**3)
    change = {
        "line": {h:tau*H, u:H+1/x, w:r*x/tau-H},
        "two_lines": {h:tau*H, u:H-r**3, w:-1/(r**2*tau)-H},
        "conic": {u:Z-r**3, w:Z-1/(r**2*tau), h:tau*(tau+r)*Z/(r-tau)},
        "conic_line": {u:zstar-r**3, w:zstar-1/(r**2*tau),
                       h:tau*(tau+r)*zstar/(r-tau)},
    }[branch]
    inputs = [sp.factor(f.subs(change, simultaneous=True)) for f in raw["inputs"]]
    parameters = tuple(sorted(set().union(*(f.free_symbols for f in inputs)) -
                              set(raw["source_variables"]), key=sp.default_sort_key))
    return dict(raw, inputs=inputs, parameters=parameters, branch=branch)


def base_unit(expression, branch):
    allowed = (source.r, source.tau, source.r-source.tau)
    if branch == "line":
        allowed += (x,)
    numerator, denominator = sp.fraction(sp.factor(expression))
    for part in (numerator, denominator):
        if part == 0:
            return False
        for factor, _ in sp.factor_list(part)[1]:
            if not any(sp.simplify(factor/f).is_number for f in allowed):
                return False
    return True


def quartic_operator(data):
    variables = data["source_variables"]
    ring = sp.QQ.poly_ring(*data["parameters"])
    input_polynomials = [sp.Poly(f, *variables) for f in data["inputs"]]
    denominator = sp.lcm([sp.denom(c) for f in input_polynomials for c in f.coeffs()])
    assert base_unit(denominator, data["branch"])
    inputs = [sp.Poly(sp.expand(f*denominator), *variables, domain=ring)
              for f in data["inputs"]]
    powers = list(combinations_with_replacement(range(5), 4))
    products = []
    monomials = set()
    for power in powers:
        product = sp.Poly(1, *variables, domain=ring)
        for index in power:
            product *= inputs[index]
        products.append(product.as_dict())
        monomials.update(product.monoms())
    monomials = sorted(monomials)
    operator = sp.Matrix([[f.get(mon, 0) for f in products] for mon in monomials])
    return operator, powers, denominator


def verify(branch):
    data = stratum_data(branch)
    operator, powers, denominator = quartic_operator(data)
    assert operator.shape == (97, 70)
    frame, certificate = prescribed_kernel(operator, data["parameters"], PIVOT_PAIRS[branch])
    expected = EXPECTED_LOWER_BOUNDS[branch]
    assert frame.rows == expected
    assert certificate["rank"] == 70-expected
    free = certificate["free_columns"]
    diagonal = certificate["free_coordinates"]
    assert frame[:, free] == sp.diag(*diagonal)
    assert all(value != 0 for value in diagonal)
    r, tau = source.r, source.tau
    expected_minors = {
        "line": 16*r**25*tau**28*x**25*(r+tau)**5,
        "two_lines": 16*r**81*tau**49*(r+tau)**5,
        "conic": r**74*tau**46*(r+tau)**8,
        "conic_line": 2**52*r**154*tau**80*(r+tau)**3,
    }
    minor = sp.factor(sp.prod(diagonal))
    assert sp.expand(minor-expected_minors[branch]) == 0
    # This identity is in the ORIGINAL polynomial coefficient ring.
    # Nonzero free coordinates prove independence over its fraction field;
    # no assertion that these coordinates remain nonzero is used below.
    ring = sp.QQ.poly_ring(*data["parameters"])
    assert (operator.to_DM().convert_to(ring)*frame.T.to_DM().convert_to(ring)).is_zero_matrix
    return dict(branch=branch, original_operator_shape=list(operator.shape),
                parameters=[str(p) for p in data["parameters"]],
                input_denominator=str(sp.factor(denominator)),
                input_denominator_is_a_unit_on_entire_stratum=True,
                exact_generic_rank=certificate["rank"],
                uniform_quartic_dimension_lower_bound=expected,
                original_polynomial_kernel_identity_verified=True,
                generic_independent_free_columns=free,
                generic_free_coordinates=[str(sp.factor(v)) for v in diagonal],
                generic_coefficient_minor=str(minor),
                universal_lower_bound_uses="larger minors vanish identically in the integral parameter ring",
                specialized_kernel_frame_independence_claimed=False,
                specialized_exact_dimension_claimed=False,
                r_plus_tau_inverted=False, r_sixth_power_minus_one_inverted=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--branch", choices=(*BRANCHES, "all"), default="all")
    parser.add_argument("--json", type=Path)
    args = parser.parse_args()
    results = []
    for branch in BRANCHES if args.branch == "all" else (args.branch,):
        result = verify(branch)
        results.append(result)
        print("PASS:", branch, "uniform quartic dimension >=",
              result["uniform_quartic_dimension_lower_bound"],
              "by exact generic rank and specialization of polynomial minors", flush=True)
    record = dict(date="2026-12-03", version=1, status="PASS",
                  scope="node, one finite root h plus simple infinity, g12=1, r*tau*(r-tau)!=0",
                  line_parameter_x_nonzero=True,
                  arithmetic="exact polynomial operators and rational-function-field kernels; no numerical samples",
                  results=results, full_AS_classification_claimed=False)
    if args.json:
        args.json.write_text(json.dumps(record, ensure_ascii=False, indent=2)+"\n")


if __name__ == "__main__":
    main()
