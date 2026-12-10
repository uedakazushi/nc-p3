#!/usr/bin/env python3
"""Reduce complex generators by exact elementary operations on a fixed open set.

Each step replaces one generator g by (g-q*h)/u, keeping h, where u is a
verified unit in Q(i)[parameters,unit_polynomials^-1]. Singular supplies
single-polynomial quotients; rational FLINT pairs independently verify every
identity. Zero or equal generators are removed. Only decreasing degree/term
scores are accepted. A bounded number of sweeps asserts no Groebner basis.
Input/output use the verify_external_complex_ideal.py convention. No external
coefficient data is embedded. The supplied target is carried unchanged.
"""
import argparse, json, re, subprocess, tempfile
from pathlib import Path
from flint import fmpq_mpoly, fmpq_mpoly_ctx

def prepare(data):
    names = data['parameters']
    assert names and len(names) == len(set(names))
    assert all((re.fullmatch('[A-Za-z][A-Za-z0-9_]*', name) for name in names))
    ctx = fmpq_mpoly_ctx.get(names)
    one = ctx.constant(1)
    zero = ctx.constant(0)
    sctx = fmpq_mpoly_ctx.get(['v' + str(i) for i in range(len(names))] + ['ci'])

    def poly(t):
        assert isinstance(t, str) and '.' not in t
        return fmpq_mpoly(t, ctx)

    def parse(t):
        parts = [{}, {}]
        for e, c in fmpq_mpoly(t, sctx).to_dict().items():
            d, k = (e[-1], e[:-1])
            parts[d % 2][k] = parts[d % 2].get(k, 0) + (-1) ** (d // 2) * c
        return tuple((ctx.from_dict({k: v for k, v in a.items() if v}) for a in parts))

    def add(x, y):
        return (x[0] + y[0], x[1] + y[1])

    def mul(x, y):
        return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])

    def sub(x, y):
        return (x[0] - y[0], x[1] - y[1])

    def si(q):
        terms = []
        for e, c in q.to_dict().items():
            t = '(' + str(c) + ')'
            for i, n in enumerate(e):
                if n:
                    t += '*v' + str(i) + '^' + str(n)
            terms.append(t)
        return '+'.join(terms) or '0'

    def cs(q):
        return '(' + si(q[0]) + ')+ci*(' + si(q[1]) + ')'
    allowed = []
    for t in data['unit_polynomials']:
        assert poly(t)
        for f, n in poly(t).factor()[1]:
            f /= f.leading_coefficient()
            if f not in allowed:
                allowed.append(f)

    def norm(q):
        a, b = q
        factor = one
        if not (a or b):
            return (q, (one, zero))
        for f in allowed:
            while True:
                qa, ra = divmod(a, f)
                qb, rb = divmod(b, f)
                if ra or rb:
                    break
                a, b, factor = (qa, qb, factor * f)
        da, db = (a.to_dict(), b.to_dict())
        e = max(set(da) | set(db))
        ca, cb = (da.get(e, 0), db.get(e, 0))
        den = ca * ca + cb * cb
        a, b = ((a * ca + b * cb) / den, (b * ca - a * cb) / den)
        factor = (factor * ca, factor * cb)
        assert mul((a, b), factor) == q
        return ((a, b), factor)

    def score(q):
        return (max(q[0].total_degree(), q[1].total_degree()), len(q[0]) + len(q[1]))

    def unit(q):
        if not q:
            return False
        for f in allowed:
            while not q.is_constant():
                quotient, remainder = divmod(q, f)
                if remainder:
                    break
                q = quotient
        return q.is_constant()
    assert data['unit_polynomials']
    gens = []
    initial = []
    for a, b, d in data['generators']:
        assert unit(poly(d)), 'Nonunit input denominator'
        q, f = norm((poly(a), poly(b)))
        assert unit(f[0] * f[0] + f[1] * f[1])
        initial.append(dict(original=[a, b, d], factor=[str(t) for t in f], normalized=[str(t) for t in q]))
        if any(q) and q not in gens:
            gens.append(q)
    assert gens
    history = []
    maximum = data.get('max_sweeps', 8)
    assert isinstance(maximum, int) and 1 <= maximum <= 8
    for sweep in range(maximum):
        gens.sort(key=score)
        changed = False
        for anchor in range(len(gens)):
            if not any(gens[anchor]):
                continue
            s = 'ring r=(0,ci),(' + ','.join(('v' + str(i) for i in reversed(range(len(names))))) + '),dp;minpoly=ci^2+1;short=0;\n'
            s += 'ideal G=' + ','.join((cs(q) for q in gens)) + ';ideal B=std(ideal(G[' + str(anchor + 1) + ']));\n'
            s += 'poly R;matrix W;int j;for(j=1;j<=size(G);j++){if(j!=' + str(anchor + 1) + '){R=reduce(G[j],B);W=lift(ideal(G[' + str(anchor + 1) + ']),ideal(G[j]-R));print("R "+string(j)+" "+string(R));print("Q "+string(j)+" "+string(W[1,1]));}}exit;\n'
            with tempfile.TemporaryDirectory() as td:
                f = Path(td) / 'r.sing'
                f.write_text(s)
                r = subprocess.run(['Singular', '-q', str(f)], capture_output=True, text=True, check=True)
            assert '?' not in r.stdout, r.stdout
            lines = r.stdout.splitlines()
            records = {}
            for line in lines:
                if line.startswith(('R ', 'Q ')):
                    typ, j, t = line.split(' ', 2)
                    records.setdefault(int(j) - 1, {})[typ] = parse(t)
            for j, rec in records.items():
                assert sub(gens[j], mul(rec['Q'], gens[anchor])) == rec['R']
                q, f = norm(rec['R'])
                assert unit(f[0] * f[0] + f[1] * f[1])
                if score(q) < score(gens[j]):
                    history.append(dict(anchor=[str(t) for t in gens[anchor]], old=[str(t) for t in gens[j]], quotient=[str(t) for t in rec['Q']], factor=[str(t) for t in f], new=[str(t) for t in q]))
                    gens[j] = q
                    changed = True
        unique = []
        for q in gens:
            if any(q) and q not in unique:
                unique.append(q)
        gens = unique
        if not changed:
            break
    out = {key: data[key] for key in ['parameters', 'unit_polynomials']}
    out['generators'] = [[str(a), str(b), '1'] for a, b in gens]
    for key in ['complex_target', 'max_power', 'target_power']:
        if key in data:
            out[key] = data[key]
    return dict(initial_normalizations=initial, steps=history, output=out, localized_ideal_equalities='PASS', sweeps=sweep + 1, limits='An equivalent ideal on the supplied open set only; no Groebner completeness, target membership or AS assertion.')
if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', required=True)
    parser.add_argument('--output', required=True)
    args = parser.parse_args()
    answer = prepare(json.loads(Path(args.input).read_text()))
    Path(args.output).write_text(json.dumps(answer))
    print('PREPARED_EQUIVALENT_LOCALIZED_IDEAL', len(answer['output']['generators']), len(answer['steps']))
