"""Optional symbolic audit. Requires SymPy 1.14.0. Run from any directory."""
from csv import DictReader
from pathlib import Path
from sympy import Poly, cancel, diff, symbols, expand


def zero(expr):
    if cancel(expr) != 0:
        raise ArithmeticError(str(expr))


a, z, u, gap, h, s, t = symbols('a z u gap h s t')
b = 2-a
x, m = 1-1/b, 1/(1-a)
r, T2 = (1-u)/(1+u), 4*u/(1+u)**2
p, M, L = x+(1-x)*z**2, x+(1-x)*z, x*(1-z)
q = M**3+m*L**3-gap
v = (1-p)/(1-r)
S = 1-3*v+T2*(3*v**2-(1-3*p+2*q)/(1-r)**2)
g = (-1+6/m-1/m**2)/16
E = a**4/16-a/2+3*b*z**2/2
F = (z-a/2)**2*(3*z**2+a*z+a**2/4)
G = F-(1-u)*E
zero(S-g-G/(u*b**2)-2*gap/u)
zero(E.subs(z, a/2)+a*b**3/16)
zero(b**2*(x*x-g)-a**4/16)
zero(diff(G, z)-3*z*(4*z**2-2*a*z-b*(1-u)))
# The homogeneous equation with h = tanh(B/2), y = x coth(Bx).
y = (2*(1-x)*z**2-(1-2*x)+h*h)/(2*h)
dz_dB = (x*x-y*y-diff(y, h)*(1-h*h)/2)/diff(y, z)
P = 3*b*z*z-a
rhs = (1-z*z)*(2*z*z-a)-u*P
zero(4*z*h*b*dz_dB-rhs.subs(u, h*h))
zero(rhs-((1-u)*P-2*z*z*(z*z+2-2*a)))
zero(E-F-(1-z)*(6*z*z*(1+z)-a*(1+z+4*z*z))/2)
bound = 6*z*z*(1+z)/(1+z+4*z*z)
zero((24*z-3)/10-bound-3*(3*z-1)*(2*z-1)**2/(10*(1+z+4*z*z)))
# Derive D from the total derivative, eliminating u only after differentiation.
derivative = 4*u*(1-u)*b*E**2*diff(G, u)+E**2*diff(G, z)*rhs/z
D = cancel(derivative.subs(u, 1-F/E))
zero(D-4*b*(E-F)*F*E-(6*z*(2*z-a)*E-3*b*F)*(F*P-2*z*z*(z*z+2-2*a)*E))
poly = Poly(4096*D, a, z, domain='ZZ')
if (poly.total_degree(), poly.degree(z)) != (14, 8):
    raise ArithmeticError("unexpected polynomial degree")
V, W = 2+2*s, 24*(1+t)
Z = 10*(1+2*s)+(3+24*t)*V
raw = sum(c*(1+2*s)**i*Z**j*V**(14-i-j)*W**(8-j) for (i, j), c in poly.terms())
terms = Poly(expand(raw), s, t, domain='ZZ').as_dict()
with (Path(__file__).parent/'data'/'coefficients.csv').open(encoding='ascii') as src:
    table = {(int(row['power_s']), int(row['power_t'])):int(row['coefficient'])
             for row in DictReader(src)}
if len(terms) != 120 or terms != table or min(terms.values()) <= 0:
    raise ArithmeticError("certificate mismatch")
C = symbols('C')
z0 = 1/(2*C-1)
zero(4*z0**2-z0-3/(1+4*C**3-3*C)-z0**2*(2-C)*(2*C+1)/(C+1))
print("Symbolic identities (8)-(11), triangle transition and 120 coefficients OK.")
