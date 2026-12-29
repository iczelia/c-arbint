#!/usr/bin/env python3
#  Copyright (C) 2026 Kamila Szewczyk
#
#  This program is free software: you can redistribute it and/or modify
#  it under the terms of the GNU Affero General Public License as published
#  by the Free Software Foundation, either version 3 of the License, or
#  (at your option) any later version.
#
#  This program is distributed in the hope that it will be useful,
#  but WITHOUT ANY WARRANTY; without even the implied warranty of
#  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
#  GNU Affero General Public License for more details.
#
#  You should have received a copy of the GNU Affero General Public License
#  along with this program.  If not, see <https://www.gnu.org/licenses/>.

"""Compare arbc with Python on random programs.

    python3 tests/fuzz_cc.py ARBC [COUNT] [SEED]"""

import math, random, subprocess, sys, tempfile, os

MODES = [[], ['-O0'], ['--tiers=1'], ['--hot=1'], ['--hot=3', '--no-spec'], ['--hot=2', '-O0']]
EDGE = [0, 1, -1, 2, 3, 7, 10, 255, 2**31 - 1, 2**31, 2**32, 2**62, 2**63 - 1, -2**63, 2**63, 2**64 - 1,
        2**64, -2**64, 10**20, -10**19, 3**40]


class Gen:
    def __init__(self, rng):
        self.r = rng

    def const(self):
        r = self.r
        k = r.random()
        if k < 0.5:
            return r.randint(-20, 20)
        if k < 0.85:
            return r.choice(EDGE) * r.choice([1, -1])
        return r.randint(-10**30, 10**30)

    def lit(self, v):
        return ('(%d)' % v if v < 0 else str(v)), ('(%d)' % v)

    def expr(self, vs, d, funcs):
        r = self.r
        if d <= 0 or r.random() < 0.25:
            if vs and r.random() < 0.65:
                v = r.choice(vs)
                return v, v
            return self.lit(self.const())
        k = r.randrange(29)
        a, pa = self.expr(vs, d - 1, funcs)
        b, pb = self.expr(vs, d - 1, funcs)
        if k < 3:
            return '(%s + %s)' % (a, b), '(%s + %s)' % (pa, pb)
        if k < 5:
            return '(%s - %s)' % (a, b), '(%s - %s)' % (pa, pb)
        if k < 7:
            return '(%s * %s)' % (a, b), '(%s * %s)' % (pa, pb)
        if k == 7:
            return '(%s // (%s | 1))' % (a, b), '(%s // (%s | 1))' % (pa, pb)
        if k == 8:
            return '(%s %% (%s | 1))' % (a, b), '(%s %% (%s | 1))' % (pa, pb)
        if k == 9:
            c = r.randint(1, 1 << r.randint(1, 70))
            return '(%s // %d)' % (a, c), '(%s // %d)' % (pa, c)
        if k == 10:
            c = r.randint(1, 1 << r.randint(1, 70))
            return '(%s %% %d)' % (a, c), '(%s %% %d)' % (pa, c)
        if k == 11:
            e = r.randint(0, 5)
            return '(%s ** %d)' % (a, e), '(%s ** %d)' % (pa, e)
        if k == 12:
            return '(%s << (%s & 31))' % (a, b), '(%s << (%s & 31))' % (pa, pb)
        if k == 13:
            return '(%s >> (%s & 127))' % (a, b), '(%s >> (%s & 127))' % (pa, pb)
        if k == 14:
            op = r.choice(['&', '|', '^'])
            return '(%s %s %s)' % (a, op, b), '(%s %s %s)' % (pa, op, pb)
        if k == 15:
            op = r.choice(['<', '<=', '>', '>=', '==', '!='])
            return '(%s %s %s)' % (a, op, b), 'int(%s %s %s)' % (pa, op, pb)
        if k == 16:
            op = r.choice(['&&', '||'])
            pop = 'and' if op == '&&' else 'or'
            return '(%s %s %s)' % (a, op, b), 'int(bool(%s) %s bool(%s))' % (pa, pop, pb)
        if k == 17:
            u = r.choice(['-', '~', '!'])
            if u == '!':
                return '(!%s)' % a, 'int(not %s)' % pa
            return '(%s%s)' % (u, a), '(%s%s)' % (u, pa)
        if k == 18:
            f = r.choice(['gcd', 'min', 'max'])
            pf = {'gcd': 'math.gcd', 'min': 'min', 'max': 'max'}[f]
            return '%s(%s, %s)' % (f, a, b), '%s(%s, %s)' % (pf, pa, pb)
        if k == 19:
            f = r.choice(['abs', 'bits', 'popcount', 'sgn', 'isqrt'])
            if f == 'isqrt':
                return 'isqrt(abs(%s))' % a, 'math.isqrt(abs(%s))' % pa
            pf = {'abs': 'abs(%s)', 'bits': '(%s).bit_length()', 'popcount': 'bin(abs(%s)).count("1")',
                  'sgn': 'sgnp(%s)'}[f]
            return '%s(%s)' % (f, a), pf.replace('%s', pa)
        if k == 20:
            c, pc = self.expr(vs, d - 1, funcs)
            return 'powm(%s, %s & 15, %s | 1)' % (a, b, c), 'pow(%s, %s & 15, %s | 1)' % (pa, pb, pc)
        if k == 21:
            f = r.choice(['fac', 'fib', 'bin'])
            if f == 'fac':
                return 'fac(%s & 15)' % a, 'math.factorial(%s & 15)' % pa
            if f == 'fib':
                return 'fib(%s & 63)' % a, 'fibp(%s & 63)' % pa
            return 'bin(%s & 31, %s & 31)' % (a, b), 'math.comb(%s & 31, %s & 31)' % (pa, pb)
        if k == 22 and funcs:
            name, n = r.choice(funcs)
            args = [self.expr(vs, d - 1, funcs) for _ in range(n)]
            return '%s(%s)' % (name, ', '.join(x for x, _ in args)), '%s(%s)' % (name, ', '.join(y for _, y in args))
        if k == 23:
            return '((%s * %s) %% (%s | 1))' % (a, b, a), '((%s * %s) %% (%s | 1))' % (pa, pb, pa)
        if k == 24:
            op = r.choice(['//', '%'])
            pop = op
            m = r.choice(['', ' - 1', ' + %d' % r.randint(1, 99)])
            return ('((%s * %s * %s * %s%s) %s ((%s * %s) | 1))' % (a, a, b, 3**40, m, op, b, a),
                    '((%s * %s * %s * %s%s) %s ((%s * %s) | 1))' % (pa, pa, pb, 3**40, m, pop, pb, pa))
        if k == 25:
            return '(%s / (%s | 1))' % (a, b), 'qd(%s, (%s | 1))' % (pa, pb)
        if k == 26:
            f = r.choice(['num', 'den', 'floor', 'ceil'])
            pf = {'num': 'nump', 'den': 'denp', 'floor': 'math.floor', 'ceil': 'math.ceil'}[f]
            return '%s(%s / (%s | 1))' % (f, a, b), '%s(qd(%s, (%s | 1)))' % (pf, pa, pb)
        return '(%s + %s * %s)' % (a, b, a), '(%s + %s * %s)' % (pa, pb, pa)

    def block(self, vs, depth, funcs, ind, loopvars, inloop):
        r = self.r
        out, pout = [], []
        for _ in range(r.randint(1, 5)):
            s, p = self.stmt(vs, depth, funcs, ind, loopvars, inloop)
            out += s
            pout += p
        return out, pout

    def stmt(self, vs, depth, funcs, ind, loopvars, inloop):
        r = self.r
        I = '  ' * ind
        k = r.random()
        targets = [v for v in vs if v not in loopvars]
        if k < 0.45 or depth <= 0:
            v = r.choice(targets)
            e, pe = self.expr(vs, r.randint(1, 3), funcs)
            if r.random() < 0.25:
                op = r.choice(['+', '-', '*', '^', '&', '|', '/'])
                if op == '/':
                    return ['%s%s /= %s;' % (I, v, e)], ['%s%s = qd(%s, %s)' % (I, v, v, pe)]
                return ['%s%s %s= %s;' % (I, v, op, e)], ['%s%s %s= %s' % (I, v, op, pe)]
            return ['%s%s = %s;' % (I, v, e)], ['%s%s = %s' % (I, v, pe)]
        if k < 0.6:
            es = [self.expr(vs, 2, funcs) for _ in range(r.randint(1, 3))]
            return ['%sprint %s;' % (I, ', '.join(e for e, _ in es))], ['%sprint(%s)' % (I, ', '.join(p for _, p in es))]
        if k < 0.72:
            c, pc = self.expr(vs, 2, funcs)
            a, pa = self.block(vs, depth - 1, funcs, ind + 1, loopvars, inloop)
            s, p = ['%sif %s {' % (I, c)] + a, ['%sif %s:' % (I, pc)] + pa + ['%s  pass' % I]
            if r.random() < 0.5:
                b, pb = self.block(vs, depth - 1, funcs, ind + 1, loopvars, inloop)
                s += ['%s} else {' % I] + b
                p += ['%selse:' % I] + pb + ['%s  pass' % I]
            s += ['%s}' % I]
            return s, p
        if k < 0.86:
            free = [v for v in targets]
            if len(free) < 2:
                return ['%sprint 0;' % I], ['%sprint(0)' % I]
            i = r.choice(free)
            lo, hi = r.randint(-3, 3), r.randint(-3, 12)
            if r.random() < 0.3:
                lo, hi = 2**63 - 4 + r.randint(-3, 3), 2**63 + r.randint(-3, 3)
            a, pa = self.block(vs, depth - 1, funcs, ind + 1, loopvars + [i], True)
            if r.random() < 0.2:
                c, pc = self.expr(vs, 1, funcs)
                a += ['%s  if %s { break; }' % (I, c)]
                pa += ['%s  if %s: break' % (I, pc)]
            s = ['%sfor %s in %d..%d {' % (I, i, lo, hi)] + a + ['%s}' % I]
            p = ['%s%s = %d' % (I, i, lo), '%swhile %s < %d:' % (I, i, hi)] + pa + ['%s  %s += 1' % (I, i)]
            return s, p
        if k < 0.9 and len(targets) >= 2:
            t, i = r.sample(targets, 2)
            lo = r.choice([0, 1, 2, -2, 3000000000])
            hi = lo + r.randint(0, 300)
            fs = [r.choice(['%s', '(%s + 3)', '(%s %% 5)', '7', '((%s & 7) + 1)', '(%s - 1)']) for _ in range(r.randint(1, 2))]
            body = ['%s  %s *= %s;' % (I, t, f.replace('%s', i)) for f in fs]
            pbody = ['%s  %s *= %s' % (I, t, f.replace('%s', i)) for f in fs]
            if r.random() < 0.3:
                m = r.randint(lo, hi)
                body.insert(1, '%s  if %s == %d { break; }' % (I, i, m))
                pbody.insert(1, '%s  if %s == %d: break' % (I, i, m))
            s = ['%s%s = %d;' % (I, t, r.choice([1, -3, 5])), '%sfor %s in %d..%d {' % (I, i, lo, hi)] + body + ['%s}' % I]
            p = ['%s%s = %d' % (I, t, int(s[0].split('= ')[1].rstrip(';'))), '%s%s = %d' % (I, i, lo), '%swhile %s < %d:' % (I, i, hi)] + pbody + ['%s  %s += 1' % (I, i)]
            return s, p
        free = [v for v in targets]
        if len(free) < 2:
            return ['%sprint 1;' % I], ['%sprint(1)' % I]
        c = r.choice(free)
        n = r.randint(0, 9)
        a, pa = self.block(vs, depth - 1, funcs, ind + 1, loopvars + [c], True)
        s = ['%s%s = 0;' % (I, c), '%swhile %s < %d {' % (I, c, n)] + a + ['%s  %s += 1;' % (I, c), '%s}' % I]
        p = ['%s%s = 0' % (I, c), '%swhile %s < %d:' % (I, c, n)] + pa + ['%s  %s += 1' % (I, c)]
        return s, p

    def program(self):
        r = self.r
        src, py = [], ['import math, sys', 'from fractions import Fraction', 'sys.setrecursionlimit(100000)',
                       'def qd(a, b):', '  x = Fraction(a) / b', '  return x.numerator if x.denominator == 1 else x',
                       'def nump(x): return Fraction(x).numerator', 'def denp(x): return Fraction(x).denominator',
                       'def fibp(n):', '  a, b = 0, 1', '  for _ in range(n): a, b = b, a + b', '  return a',
                       'def sgnp(x): return (x > 0) - (x < 0)']
        funcs = []
        for fi in range(r.randint(0, 3)):
            n = r.randint(1, 3)
            ps = ['p%d' % i for i in range(n)]
            ls = ps + ['l%d' % i for i in range(r.randint(1, 3))]
            name = 'f%d' % fi
            body, pbody = self.block(ls, 2, funcs, 1, [], False)
            e, pe = self.expr(ls, 2, funcs)
            src += ['fn %s(%s) {' % (name, ', '.join(ps))] + ['  %s = 0;' % l for l in ls if l not in ps] + body + ['  return %s;' % e, '}']
            py += ['def %s(%s):' % (name, ', '.join(ps))] + ['  %s = 0' % l for l in ls if l not in ps] + pbody + ['  return %s' % pe]
            funcs.append((name, n))
        vs = ['v%d' % i for i in range(r.randint(2, 6))]
        body, pbody = self.block(vs, 3, funcs, 0, [], False)
        src += ['%s = 0;' % v for v in vs] + body
        for v in vs:
            src.append('print %s;' % v)
        py += ['def main():'] + ['  %s = 0' % v for v in vs] + ['  ' + l for l in pbody] + ['  print(%s)' % v for v in vs]
        py += ['main()']
        return '\n'.join(src) + '\n', '\n'.join(py) + '\n'


def main():
    arbc = sys.argv[1]
    count = int(sys.argv[2]) if len(sys.argv) > 2 else 100
    seed = int(sys.argv[3]) if len(sys.argv) > 3 else random.randrange(1 << 30)
    bad = 0
    d = tempfile.mkdtemp()
    for it in range(count):
        rng = random.Random(seed + it)
        src, py = Gen(rng).program()
        sp, pp = os.path.join(d, 'p.arb'), os.path.join(d, 'p.py')
        open(sp, 'w').write(src)
        open(pp, 'w').write(py)
        try:
            want = subprocess.run([sys.executable, '-I', pp], capture_output=True, text=True, timeout=60)
        except subprocess.TimeoutExpired:
            continue
        if want.returncode != 0:
            continue
        for m in MODES:
            try:
                got = subprocess.run([arbc] + m + [sp], capture_output=True, text=True, timeout=60)
            except subprocess.TimeoutExpired:
                got = None
            if got is None or got.returncode != 0 or got.stdout != want.stdout:
                bad += 1
                keep = os.path.join(d, 'fail%d.arb' % it)
                open(keep, 'w').write(src)
                open(keep[:-4] + '.py', 'w').write(py)
                print('seed %d mode %s: mismatch (%s)' % (seed + it, ' '.join(m) or 'default',
                      'timeout' if got is None else 'exit %d: %s' % (got.returncode, got.stderr.strip()[:200])))
                print('  kept as', keep)
                break
    print('fuzz_cc: %d programs, %d failed, seed %d' % (count, bad, seed))
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())
