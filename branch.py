"""Optimize at fixed affinity by the first critical-value branch (Appendix B).
ODE continuation supplies initial guesses. Decimal refinement and inverse
Jacobi reconstruction provide independent checks. Only the standard library.
"""
import sys
from math import cos, pi, sinh, cosh as ch, tanh, acosh as ach
from pathlib import Path
from verify import D, inverse_ring, prod, solve, check, relaxed, dec, floor_ratio
from verify import determinant, Q
from decimal import localcontext


def initial(n,A):
    """RK4 continuation in the Fano factor until Fano equals the first node."""
    h = A/(2*n)
    B = A/2
    C = 1/tanh(B)
    v = 1/(n*tanh(h))
    tail = [sinh(h)/(n*(ch(h)-cos(i*pi/n))) for i in range(2,n)]
    def first(v,t):
        return C-v-sum(t)
    def flow(v,t):
        top = first(v,t)
        return [y/(2*(y-top)) for y in t]
    def step(v,t,h):
        def shift(k,a):
            return [y+a*d for y,d in zip(t,k)]
        k1 = flow(v,t)
        k2 = flow(v+h/2,shift(k1,h/2))
        k3 = flow(v+h/2,shift(k2,h/2))
        k4 = flow(v+h,shift(k3,h))
        return [y+h*(a+2*b+2*c+d)/6 for y,a,b,c,d in zip(t,k1,k2,k3,k4)]
    for _ in range(100000):
        h = min((C-v)/512, (first(v,tail)-tail[0])**2/(20*tail[0]))
        trial = step(v,tail,h)
        if first(v+h,trial)<=v+h:
            left,right = 0,h
            for _ in range(42):
                mid = (left+right)/2
                if first(v+mid,step(v,tail,mid))>v+mid:
                    left = mid
                else:
                    right = mid
            return step(v,tail,mid)
        v,tail = v+h,trial
    raise ArithmeticError("root not bracketed")


def derivative_poly(t):
    p = [D(1)]
    for v in t:
        p = [a+v*b for a,b in zip(p+[D(0)],[D(0)]+p)]
    return p


def integral(p,x,offset=1):
    y = D(0)
    for i in range(len(p)-1,-1,-1):
        y = y*x+p[i]/(i+offset)
    return y*x**offset


def optimum(n,A):
    """For moderate n and driving. The uniform side requires no root solve."""
    if A <= 2*n*ach(1/cos(pi/n)):
        h = (D(A)/(2*n)).exp()
        return D(1)/(n*n),(h+1/h)/(n*(h-1/h)),[h]*n,[1/h]*n
    tail = [D(str(v)) for v in initial(n,A)]
    A = D(A)
    W = (A/2).exp()
    C,R = (W+1/W)/(W-1/W),2/(W-1/W)
    for _ in range(12):
        t = [(C-sum(tail))/2]+tail
        roots = [-1/v for v in t]
        p = derivative_poly(t)
        crit = [C+integral(p,r) for r in roots]
        err = [crit[i]-(-1)**(i+1)*R for i in range(1,n-1)]
        if max(map(abs,err))<D('1e-66'):
            break
        parts = [derivative_poly(t[:j]+t[j+1:]) for j in range(n-1)]
        jac = [[integral(poly,r,2)-integral(parts[0],r,2)/2
                for poly in parts[1:]] for r in roots[1:]]
        tail = [x-dx for x,dx in zip(tail,solve(jac,err))]
    else:
        raise ArithmeticError("closed critical heights did not converge")
    check(all(x>y for x,y in zip(t,t[1:])) and t[-1]>0 and crit[0]<-R,
          "invalid critical nodes or heights")

    # Jacobi reconstruction by the finite spectral measure, Appendix B.
    scale = n/prod(t)
    product_h = R*scale/2
    weights = []
    for j,r in enumerate(roots):
        slope = prod(r-y for i,y in enumerate(roots) if i!=j)
        mass = -scale*crit[j]/slope
        if j==0:
            mass = (mass+(mass*mass-4*(product_h/slope)**2).sqrt())/2
        else:
            mass = mass/2
        weights.append(mass)
    g = sum(weights).sqrt()
    current = [w.sqrt()/g for w in weights]
    previous = [D(0)]*(n-1)
    off = D(0)
    diag = [-sum(roots)/(n-1)]
    edges = [g]
    for j in range(n-1):
        center = sum(r*v*v for r,v in zip(roots,current))
        diag.append(-center)
        if j==n-2:
            break
        nxt = [(r-center)*v-off*u for r,v,u in zip(roots,current,previous)]
        off = sum(v*v for v in nxt).sqrt()
        edges.append(off)
        previous,current = current,[z/off for z in nxt]
    edges.append(product_h/prod(edges))
    S,f,w = inverse_ring(diag,edges,A)
    target = 1-3*sum(t)*t[0]-2*p[2]
    check(abs(S-target)<D("1e-47"),"physical and polynomial optima differ")
    check(S<D(1)/(n*n),"nonuniform optimum must improve the uniform value")
    return S,t[0],f,w


def witness():
    with localcontext() as ctx:
        ctx.prec = 160
        s,_,f,w = optimum(40,7)
        rows = [(format(x,'.24f'),format(y,'.24f')) for x,y in zip(f,w)]
        forward = [Q(x) for x,y in rows]
        reverse = [Q(y) for x,y in rows]
        J,_,C3 = determinant(forward,reverse)
        check(J>0 and C3<0 and min(forward+reverse)>0,"rounded witness sign")
        measured = dec(prod(forward)/prod(reverse)).ln()
        check(abs(measured-7)<D("1e-22") and abs(dec(C3/J)-s)<D("1e-22"),
              "rounded witness accuracy")
        print(f"Rounded 40-state witness: exact S < 0, S={dec(C3/J):.14f}, A={measured:.12f}")
        return "edge,forward,reverse\n"+''.join(f"{i},{x},{y}\n" for i,(x,y) in enumerate(rows))


def table():
    out = ['N,A,A_critical,Fano,S_optimal,S_uniform,S_relaxed,g_N,forward_rates,reverse_rates']
    for n in (3,4,5,6,7,8,10):
        crit = 2*n*ach(1/cos(pi/n))
        for A in (5,7,8,10,12,16,20,30,40,60):
            S,v,f,w = optimum(n,A)
            env = relaxed(n,D(A))[0]
            if n==3:
                check(abs(S-env)<D("1e-47"), "triangle cross-check")
            else:
                check(S>env, "relaxed envelope should be strict")
            rates = [' '.join(format(r,'.18g') for r in a) for a in (f,w)]
            out.append(f"{n},{A},{crit:.13f},"+','.join(format(r,'.18g') for r in
                       [v,S,D(1)/(n*n),env,dec(floor_ratio(n))])+','+','.join(rates))
        print(f"N={n:2}, A_c={crit:.9f}, at A=60 S={S:.13f}")
    return '\n'.join(out)+'\n'


if __name__=='__main__' and len(sys.argv)>=2 and sys.argv[1]=='--witness':
    content = witness()
    if len(sys.argv)==3:
        with Path(sys.argv[2]).open('x',encoding='ascii',newline='') as dst:
            dst.write(content)
    else:
        saved = Path(__file__).parent/'data'/'witness40.csv'
        check(saved.read_text(encoding='ascii')==content,'witness mismatch')
elif __name__=='__main__':
    content = table()
    if len(sys.argv)==2:
        with Path(sys.argv[1]).open('x',encoding='ascii',newline='') as dst:
            dst.write(content)
    else:
        saved = Path(__file__).parent/'data'/'fixed_affinity.csv'
        if saved.exists():
            check(saved.read_text(encoding='ascii')==content,'table mismatch')
            print("Fixed-affinity table regenerated successfully.")
