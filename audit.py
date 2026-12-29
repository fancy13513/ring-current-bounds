"""Independent integer expansion and conditional-bound stress test, Python standard library."""
from certificate import certificate, check
from verify import D, Random, cosh, dec, determinant, floor_ratio, prod, relaxed


class Poly(dict):
    """Sparse integer polynomials in two formal variables."""
    def __init__(self, c):
        super().__init__(c if isinstance(c,dict) else {(0,0):c})

    def __add__(self, other):
        p = Poly(self)
        for i,c in Poly(other).items():
            p[i] = p.get(i,0)+c
            if not p[i]:
                del p[i]
        return p

    __radd__ = __add__

    def __neg__(self):
        return self*(-1)

    def __sub__(self, q):
        return self+(-q)

    def __rsub__(self, q):
        return (-self)+q

    def __mul__(self, other):
        p = {}
        for (i,j),u in self.items():
            for (k,l),v in Poly(other).items():
                ij = (i+k,j+l)
                p[ij] = p.get(ij,0)+u*v
        return Poly({k:v for k,v in p.items() if v})

    __rmul__ = __mul__

    def __pow__(self, n):
        check(n>=0,"invalid degree")
        p = Poly(1)
        for _ in range(n):
            p = p*self
        return p


def direct_expansion():
    a,z = Poly({(1,0):1}),Poly({(0,1):1})
    b = 2-a
    # E and F below are 16 times the functions in the paper.
    E = a**4-8*a+24*b*z**2
    F = a**4-32*a*z**3+48*z**4
    P = 3*b*z**2-a
    poly = (4*b*(E-F)*F*E+16*(6*z*(2*z-a)*E-3*b*F)
            *(F*P-2*z**2*(z**2+2-2*a)*E))
    check(max(i+j for i,j in poly)==14 and max(j for i,j in poly)==8, "degree")
    s,t = a,z
    v = 2+2*s
    numerator = 1+2*s
    Z = 10*numerator+(3+24*t)*v
    W = 24*(1+t)
    expanded = sum(c*numerator**i*Z**j*v**(14-i-j)*W**(8-j)
                   for (i,j),c in poly.items())
    check(len(expanded)==120 and min(expanded.values())>0,"positivity")
    columns = certificate()
    check(all(c==columns[j][i] for (i,j),c in expanded.items()),"expansion")
    print("Integer monomial expansion agrees with every interpolated coefficient.")


def stress_test():
    rng = Random(777)
    num = 0
    for n in (3,4,5,6,7,8,10,12,16,24,50):
        x = D(1)/n
        b = 1/(1-x)
        a = 2-b
        for _ in range(200):
            f = [D(rng.randrange(1,1001))*D(10)**rng.randint(-2,2) for _ in range(n)]
            w = [D(rng.randrange(1,1001))*D(10)**rng.randint(-2,2) for _ in range(n)]
            A = (prod(f)/prod(w)).ln().copy_abs()
            if not A:
                continue
            J,C2,C3 = determinant(f,w)
            fano = C2/abs(J)
            r = 1/cosh(A/2)
            T = ((1-r)*(1+r)).sqrt()
            u = (1-r)/(1+r)
            p = (r+fano*T)/(1+r)
            z = ((p-x)*b).sqrt()
            E = a**4/16-a/2+3*b*z*z/2
            F = (z-a/2)**2*(3*z*z+a*z+a*a/4)
            low = dec(floor_ratio(n))+(F-(1-u)*E)/(u*b*b)
            opt,_,z0 = relaxed(n,A)
            check(z>=z0 and 1>C3/J>=low>=opt>dec(floor_ratio(n)), "conditional inequality")
            num += 1
    print("Conditional-bound checks passed:",num)


if __name__=='__main__':
    direct_expansion()
    stress_test()
