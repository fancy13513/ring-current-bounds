"""Independent left-eigenvector and integer trace checks for the winding current.
All exact proofs use integers and fractions. Run without options to verify files.
"""
from csv import DictReader
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from math import comb, prod
from pathlib import Path
from random import Random
import json
import sys

DATA = Path(__file__).resolve().parent / 'data'


def require(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def left_solve(f, w, b, total):
    """Solve p Q = b with given mass. J_i = J_{i-1} - b_i."""
    n = len(f)
    z = f[0]*0
    # Use the closure p_n=p_0. Express p_i = a_i p_0 + h_i J_{n-1} + d_i.
    a, h, d = z+1, z, z
    tail = z
    rows = []
    for i in reversed(range(n)):
        a, h, d = a*w[i]/f[i], (1+h*w[i])/f[i], (tail+d*w[i])/f[i]
        tail += b[i]
        rows.append((a, h, d))
    A, H, K = map(sum, zip(*rows))
    det = (1-a)*H+h*A
    p0 = (d*H+h*(total-K))/det
    J = ((1-a)*(total-K)-A*d)/det
    return [aa*p0+hh*J+dd for aa, hh, dd in reversed(rows)]


def step_cumulants(f, w, order=3):
    """Tilt ALL steps by exp(+/- k). Normalize the left eigenvector to sum 1."""
    n = len(f)
    z = f[0]*0
    p = [left_solve(f, w, [z]*n, z+1)]
    c = [z]
    for k in range(1, order+1):
        v = [z]*n
        for j in range(1, k+1):
            u = p[k-j]
            for i in range(n):
                v[i] += comb(k, j)*(u[i-1]*f[i-1]+(-1)**j*u[(i+1)%n]*w[i])
                if j < k:
                    v[i] -= comb(k, j)*c[j]*u[i]
        c.append(sum(v))
        if k < order:
            p.append(left_solve(f, w, [c[k]*a-b for a, b in zip(p[0], v)], z))
    return tuple(c[j]/n**j for j in range(1, order+1))


def traces(f, w):
    """d1,d2,d3 of det(sI-Q) from Newton sums, for integer rates."""
    n = len(f)
    power = [[int(i == j) for j in range(n)] for i in range(n)]
    coeff, tr = [1], [0]
    for k in range(1, n+1):
        power = [[f[i]*(power[(i+1)%n][j]-power[i][j])
                  + w[i-1]*(power[i-1][j]-power[i][j])
                  for j in range(n)] for i in range(n)]
        tr.append(sum(row[i] for i, row in enumerate(power)))
        ck, rem = divmod(-sum(tr[i]*coeff[k-i] for i in range(1, k+1)), k)
        require(rem == 0, "nonintegral Newton coefficient")
        coeff.append(ck)
    require(coeff[-1] == 0, "row generator lost the zero eigenvalue")
    return coeff[-2:-5:-1]


def at_seven(f, w, scale):
    """Change f[0] only. Bound exp(7) and enclose the ratio by rational operations."""
    g, h = [[int(x*scale) for x in v] for v in (f, w)]
    require(all(y*scale == x for x, y in zip(g+h, f+w)), "rate conversion")
    # In scaled time f0 is the sole variable. Every d_j is affine by row linearity.
    d0 = traces([0]+g[1:], h)
    d1 = traces([1]+g[1:], h)
    term = lo = F(1)
    for k in range(1, 101):
        term *= F(7, k)
        lo += term
    hi = lo + term*F(7, 101)/(1-F(7, 102))
    V, R = prod(h), prod(g[1:])
    fl, fu = lo*V/R, hi*V/R
    a, b, c = [sorted([x+(y-x)*t for t in (fl, fu)]) for x, y in zip(d0, d1)]
    require(min(fl, a[0], b[0], c[0], lo-1) > 0, "invalid interval")
    jl, ju = (lo-1)*V/a[1], (hi-1)*V/a[0]
    ml, mu = (V*(lo+1)-2*b[1]*ju**2)/a[1], (V*(hi+1)-2*b[0]*jl**2)/a[0]
    require(ml > 0, "C2 interval crosses zero")
    sl = 1-6*(b[1]*mu+c[1]*ju**2)/a[0]
    su = 1-6*(b[0]*ml+c[0]*jl**2)/a[1]
    require(F(-551, 10**6) < sl < su < F(-550, 10**6), "exact A=7 sign")
    require(fl > g[0] or fu < g[0], "rounded and corrected f0 not separated")
    require(max(abs(t/g[0]-1) for t in (fl, fu)) < F(1, 10**22), "correction too large")
    # Store short outward rational endpoints. Use no decimal rounding for proof.
    def enclosure(l, r):
        unit = 10**40
        return [str(F((unit*l)//1, unit)), str(F(-((-unit*r)//1), unit))]
    return dict(exp7=enclosure(lo, hi), corrected_f0=enclosure(fl/scale, fu/scale),
                S=enclosure(sl, su), formula="f0 = exp(7) * product(w) / product(f[1:])")


def read(name):
    with (DATA/name).open(encoding='ascii') as file:
        return list(DictReader(file))


def witnesses():
    from verify import determinant, direct
    # A 40-state C3 has a denominator with over 4300 digits.
    if hasattr(sys, "get_int_max_str_digits") and 0 < sys.get_int_max_str_digits() < 12000:
        sys.set_int_max_str_digits(12000)
    rows = read('witness40.csv')
    require([int(row['edge']) for row in rows] == list(range(40)), "edge order")
    result = {}
    for n, f, w in [(7, [F(1)]+[F(6)]*6, [F(1, 1000)]*7),
                    (40, *[[F(row[k]) for row in rows] for k in ('forward', 'reverse')])]:
        c = step_cumulants(f, w)
        require(c == direct(f, w) == determinant(f, w), "exact witness disagreement")
        J, C2, C3 = c
        S = C3/J
        require(J > 0 and C3 < 0 and min(f+w) > 0, "witness failed")
        result[str(n)] = {k:str(t) for k, t in zip(
            ('C1', 'C2', 'C3', 'S', 'exp_A'), (*c, S, prod(f)/prod(w)))}
        print(n, "states, exact S < 0, decimal", format(D(S.numerator)/S.denominator, ".18f"))
        if n == 40:
            result['40_at_exact_A7'] = at_seven(f, w, 10**24)
    print("Exact A=7 after correcting f0:", result['40_at_exact_A7']['S'])
    return json.dumps(result, sort_keys=True, indent=2)+'\n'


def coefficient_table():
    from certificate import certificate
    coeff = certificate()
    rows = ['power_s,power_t,coefficient']
    for j, col in enumerate(coeff):
        for i, x in enumerate(col):
            require(x > 0 and x.denominator == 1, "bad coefficient")
            rows.append(f'{i},{j},{x}')
    return '\n'.join(rows)+'\n'


def checks():
    from verify import determinant, direct, floor_ratio, asymptotic, triangle
    rng = Random(20261229)
    for n in range(3, 13):
        for trial in range(12):
            f = [F(rng.randrange(1, 40), rng.randrange(1, 25)) for _ in range(n)]
            w = [F(rng.randrange(1, 40), rng.randrange(1, 25)) for _ in range(n)]
            if trial == 0:
                w = [F(0)]*n
            elif trial == 1:
                w[-1] = F(0)
            elif trial == 2:
                w = f[:]
            c = step_cumulants(f, w, 4)
            require(c[:3] == determinant(f, w) == direct(f, w), "raw generator")
            if prod(f) == prod(w):
                require(c[0] == c[2] == 0 and c[3]/c[1] >= F(1, n*n), "equilibrium")
            else:
                require(floor_ratio(n) <= c[2]/c[0] < 1, "size bound")
            if min(w):
                rev = step_cumulants(w[::-1], f[::-1], 4)
                require(rev == tuple((-1)**(j+1)*v for j, v in enumerate(c)), "orientation")
    print("120 extra exact generator cases including equilibrium and one-way edges.")
    with localcontext() as ctx:
        ctx.prec = 130
        for name in ('triangle.csv', 'fixed_affinity.csv'):
            rows = read(name)
            require(len(rows) == (96 if name == 'triangle.csv' else 70), "sample count")
            worst = D(0)
            for row in rows:
                if 'N' in row:
                    f, w = (list(map(D, row[key].split())) for key in ('forward_rates','reverse_rates'))
                    target, A = D(row['S_optimal']), D(row['A'])
                else:
                    f, w = [[D(row[k+str(i)]) for i in range(3)] for k in 'fw']
                    target, A = D(row['S_direct']), D(row['affinity'])
                J, V, C = step_cumulants(f, w)
                require(min(f+w)>0 and abs((prod(f)/prod(w)).ln()-A)<D('1e-14'), "table affinity")
                worst = max(worst, abs(C/J-target))
                if 'N' in row:
                    require(abs(V/J-D(row['Fano'])) < D('1e-14'), "Fano")
            require(worst < D('1e-14'), "rounded table")
            print(name, "max |S error|", format(worst, '.3e'))
        for row in read('large_drive.csv'):
            n, delta = int(row['N']), D(row['delta'])
            f, w = asymptotic(n, delta, rates=True)
            J, _, C = step_cumulants(f, w)
            g = floor_ratio(n)
            ratio = (C/J-D(g.numerator)/g.denominator)/D(row['leading_term'])
            require(abs(ratio-D(row['ratio']))<D('1e-15'), "strong drive")
        _, _, _, f, w = triangle(D(60))
        J, _, C = step_cumulants(f, w)
        require(abs((C/J-D(7)/64)*D(30).exp()-D(3)/16)<D('1e-9'), "triangle asymptotics")
        print("All 45 large-drive trials and the separate N=3 coefficient checked.")


def transitions():
    """Probe both sides of the change of optimizer. The proof is in Appendix B."""
    from branch import optimum
    from math import acosh, cos, pi
    with localcontext() as ctx:
        ctx.prec = 150
        for n in (3, 4, 5, 6, 7, 8, 10, 16):
            critical = 2*n*acosh(1/cos(pi/n))
            require(critical > 2*pi, "critical value")
            for A in (2*pi, critical-0.001, critical+0.001):
                S, fano, f, w = optimum(n, A)
                J, V, C = step_cumulants(f, w)
                require(abs(C/J-S)<D('1e-46') and abs(V/J-fano)<D('1e-46'), "generator check")
                require(abs((prod(f)/prod(w)).ln()-D(A))<D('1e-48'), "affinity check")
                gap = D(1)/(n*n)-C/J
                require((abs(gap)<D('1e-46') if A<critical else gap>D('1e-18')),
                        "transition probe")
    print("24 transition probes from the original generator OK.")

if __name__ == '__main__':
    files = {'exact_witnesses.json':witnesses(), 'coefficients.csv':coefficient_table()}
    checks()
    transitions()
    for name, content in files.items():
        if sys.argv[1:] == ['--export']:
            with (DATA/name).open('x', encoding='ascii', newline='') as out:
                out.write(content)
        elif len(sys.argv) == 1:
            require((DATA/name).read_text(encoding='ascii') == content, name+' mismatch')
        else:
            raise SystemExit("Use no arguments to verify or --export to create new files.")
    print("Exact witness and coefficient files OK.")
