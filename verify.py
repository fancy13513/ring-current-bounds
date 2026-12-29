"""Reproduce the tests and tabulated predictions using only the Python standard library.
Run with python -B verify.py. Pass --export NEW_DIRECTORY to save the tables.
"""
from decimal import Decimal as D, getcontext
from fractions import Fraction as Q
from math import comb, prod
from pathlib import Path
from random import Random
import sys

from certificate import certificate, check

getcontext().prec = 80


def solve(a, b):
    """Dense Gaussian elimination, preserving the input scalar field."""
    m = [row[:] + [v] for row,v in zip(a,b)]
    n = len(m)
    for i in range(n):
        k = max(range(i,n), key=lambda j: abs(m[j][i]))
        m[i], m[k] = m[k], m[i]
        pivot = m[i][i]
        check(pivot != 0, "singular linear solve")
        m[i] = [v/pivot for v in m[i]]
        for k in range(n):
            if k != i and m[k][i]:
                r = m[k][i]
                m[k] = [v-r*u for v,u in zip(m[k],m[i])]
    return [row[-1] for row in m]


def direct(f,w):
    """Differentiate the right eigenvector equation, counting edge 0 only."""
    n = len(f)
    one = f[0]*0+1
    zero = one*0
    L = [[zero]*n for _ in range(n)]
    for i in range(n):
        j = (i+1) % n
        L[i][j] = f[i]
        L[j][i] = w[i]
        L[i][i] = -f[i]-w[i-1]
    mat = [[-v for v in row[1:]]+[one] for row in L]
    vec = [[one]*n]
    C = [zero]
    for k in (1,2,3):
        rhs = [zero]*n
        for j in range(1,k+1):
            h = vec[k-j]
            rhs[0] += comb(k,j)*f[0]*h[1]
            rhs[1] += comb(k,j)*(-1)**j*w[0]*h[0]
            if j < k:
                rhs = [v-comb(k,j)*C[j]*u for v,u in zip(rhs,h)]
        sol = solve(mat,rhs)
        C.append(sol[-1])
        vec.append([zero]+sol[:-1])
    return tuple(C[1:])


def determinant(f,w):
    """d1,d2,d3 via matchings of the ring. Oriented cycles affect d0 only."""
    n = len(f)
    def path(start, stop):
        p = [0]*4
        q = [1,0,0,0]
        for i in range(start,stop):
            r = f[i]+w[i-1]
            h = f[i-1]*w[i-1]
            p,q = q,[r*q[j]+(q[j-1] if j else 0)-h*p[j] for j in range(4)]
        return q
    full, inside = path(0,n),path(1,n-1)
    a,b,c = (full[j]-f[-1]*w[-1]*inside[j] for j in (1,2,3))
    U,V = prod(f),prod(w)
    J = (U-V)/a
    C2 = (U+V-2*b*J**2)/a
    C3 = (U-V-6*b*J*C2-6*c*J**3)/a
    return J,C2,C3


def floor_ratio(n):
    return Q(8*n-8-n*n,16*(n-1)**2)


def dec(q):
    return D(q.numerator)/q.denominator


def exact_tests():
    r = Random(20261228)
    count = 0
    for n in range(3,13):
        m = n-1
        for j in range(60):
            f = [Q(r.randint(1,50)) for _ in range(n)]
            w = [Q(r.randint(1,50)) for _ in range(n)]
            if prod(f)==prod(w):
                f[0] += 1
            if j == 0:   # rational, very small affinity
                f = [Q(1)]*n
                w = [Q(1)]*n
                f[0] += Q(1,10**18)
            c = direct(f,w)
            check(c == determinant(f,w), "independent exact cumulants disagree")
            check(floor_ratio(n)<c[2]/c[0]<1, "global bound failure")
            count += 1
        for t in [Q(1),Q(4,3),Q(n,2),Q(m)]:
            f = [t,m/t]+[Q(m)]*(n-2)
            w = [n-t-m/t]+[Q(0)]*(n-1)
            c = direct(f,w)
            check(c == determinant(f,w) and c[2]/c[0] == floor_ratio(n),
                  "boundary equality failure")
        c = direct([Q(4)]*n,[Q(3)]*n)
        check(c[2]/c[0] == Q(1,n*n), "uniform example failure")
    print(f"Exact generator vs determinant: {count} bidirectional, 40 boundary, 10 uniform.")
    f, w = [Q(1)]+[Q(6)]*6, [Q(1,1000)]*7
    c = direct(f,w)
    check(c[2]/c[0] < 0, "seven-state witness failed")
    print("Seven-state witness: S =", format(dec(c[2]/c[0]),'.14f'))


def cosh(x):
    return (x.exp()+(-x).exp())/2


def acosh(x):
    return (x+(x*x-1).sqrt()).ln()


def relaxed(n,A):
    """Return the lower envelope, the optimizer z, and homogeneous z."""
    x = D(1)/n
    a = D(n-2)/(n-1)
    b = 2-a
    B = A/2
    t = (2*B).exp()
    T = (t-1)/(t+1)
    h = (A/n).exp()
    r = 1/cosh(B)
    u = (1-r)/(1+r)
    z0 = ((r+(T*x*(h+1)/(h-1)-x)/(1-x))/(1+r)).sqrt()
    z = max(z0,(a+(a*a+4*b*(1-u)).sqrt())/4)
    E = a**4/16-a/2+3*b*z*z/2
    F = (z-a/2)**2*(3*z*z+a*z+a*a/4)
    return dec(floor_ratio(n))+(F-(1-u)*E)/(u*b*b),z,z0


def inverse_ring(diag,edges,A):
    """Build positive Markov rates by a diagonal similarity at the Perron root."""
    n = len(diag)
    tilt = (A/(2*n)).exp()
    M = [[D(0)]*n for _ in range(n)]
    for i in range(n):
        j = (i+1)%n
        M[i][i] = diag[i]
        M[i][j],M[j][i] = -edges[i]*tilt,-edges[i]/tilt
    v = [D(1)]+solve([row[1:] for row in M[1:]],[-row[0] for row in M[1:]])
    check(min(v)>0,"Perron vector not positive")
    f = [edges[i]*tilt*v[(i+1)%n]/v[i] for i in range(n)]
    w = [edges[i]/tilt*v[i]/v[(i+1)%n] for i in range(n)]
    check(max(abs(f[i]+w[i-1]-diag[i]) for i in range(n)) < D('1e-54'),
          "reconstruction residual")
    check(abs((prod(f)/prod(w)).ln()-A)<D('1e-54'), "reconstructed affinity")
    c = direct(f,w)
    check(max(abs(h-k) for h,k in zip(c,determinant(f,w))) < D('1e-54'),
          "decimal generator vs recurrence")
    return c[2]/c[0],f,w


def triangle(A):
    value,z,z0 = relaxed(3,A)
    ell = (1-z)/(1+2*z)
    beta = 1-ell
    target = ell/(2*(cosh(A/2)-1)*beta**3)
    if z == z0:
        y = D(1)/3
    else:
        lo,hi = D(0),D(1)/3
        for _ in range(260):
            y = (lo+hi)/2
            if y*y*(1-2*y) < target:
                lo = y
            else:
                hi = y
    p = [y,y,1-2*y]
    diag = [1-beta*v for v in p]
    edges = [beta*(p[i]*p[(i+1)%3]).sqrt() for i in range(3)]
    S,f,w = inverse_ring(diag,edges,A)
    check(abs(S-value)<D('1e-52'),"triangle optimum failure")
    return S,z,z0,f,w


def asymptotic(n,delta,rates=False):
    m = n-1
    c = D(1)/m
    d = 1-c
    diag = [1-d/2]*2+[D(1)]*(n-2)
    edges = [d/2,D(2).sqrt()*delta]+[delta]*(n-3)+[D(2).sqrt()*delta]
    def path(i0,i1):
        v,h = D(0),D(1)
        for i in range(i0,i1):
            v,h = h,diag[i]*h-edges[i-1]**2*v
            check(h>0, "leading minor sign")
        return h
    det = path(0,n)-edges[-1]**2*path(1,n-1)-2*prod(edges)
    check(det>0,"trial matrix is not positive definite")
    A = 2*acosh(1+det/(2*prod(edges)))
    S,f,w = inverse_ring(diag,edges,A)
    if rates:
        return f,w
    gap = S-dec(floor_ratio(n))
    predicted = 3*D(m-1)**(1-D(2)/m)/(4*m*m)*(-A/m).exp()
    check(gap>0,"upper construction below theorem")
    return A,S,gap,predicted,gap/predicted


def data():
    tri = ['affinity,z_hom,z_opt,S_direct,f0,f1,f2,w0,w1,w2']
    for i in range(1,97):
        A = D(i)/4
        S,z,z0,f,w = triangle(A)
        tri.append(','.join(format(v,'.20f') for v in [A,z0,z,S]+f+w))
    print("Triangle: 96 positive-rate reconstructions. A_c =",format(6*acosh(D(2)),'.12f'))
    print("A=12:",tri[48])
    asym = ['N,delta,A,S_direct,gap,leading_term,ratio']
    for n in (4,5,7,10,16):
        for j in (50,100,200,500,1000,2000,5000,10000,100000):
            delta = D(1)/j
            items = asymptotic(n,delta)
            asym.append(str(n)+','+','.join(format(v,'.18g') for v in (delta,)+items))
        print(f"N={n}: last trial gap / leading term = {items[-1]:.12f}")
        check(abs(items[-1]-1)<D('0.001'),"asymptotic trial family")
    return {'triangle.csv':'\n'.join(tri)+'\n','large_drive.csv':'\n'.join(asym)+'\n'}


if __name__ == '__main__':
    certificate()
    exact_tests()
    tables = data()
    if len(sys.argv) == 3 and sys.argv[1] == '--export':
        root = Path(sys.argv[2])
        root.mkdir(exist_ok=False)
        for name,content in tables.items():
            with (root/name).open('x',encoding='ascii',newline='') as out:
                out.write(content)
        print("Wrote new tables to",root)
    elif len(sys.argv) == 1:
        root = Path(__file__).parent/'data'
        if root.is_dir():
            for name,content in tables.items():
                check((root/name).read_text(encoding='ascii')==content, name+" changed")
            print("Stored CSVs agree with regeneration.")
    else:
        raise SystemExit("Usage: python -B verify.py [--export NEW_DIRECTORY]")
