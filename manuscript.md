# Sharp bounds on the third current cumulant of a bidirectional Markov ring

**Research manuscript · 29 December 2026 · unrefereed**

This is an AI-assisted research draft. No claim of priority or independent peer review is made.

### Abstract

Consider the net number of turns of a continuous-time Markov chain on a ring with $N\ge3$ states and arbitrary positive nearest-neighbour rates. Write $C_j$ for the long-time cumulant per unit time and $S=C_3/C_1$ for the normalized third cumulant. We prove that the sharp lower endpoint at nonzero driving is $g_N=-(N^2-8N+8)/[16(N-1)^2]$. This extends the proposed finite-size bound to bidirectional rings. A negative value requires at least seven states and is attainable with seven. At fixed affinity $A$ we show that the homogeneous minimum ends at $2N\operatorname{arcosh}(\sec(\pi/N))$. Allowing the number of states to vary, negative skewness is possible precisely when $A>2\pi$. We give an elementary formula for the full three-state minimum. For every fixed $N$ we obtain the first correction to $g_N$ at high affinity, including its coefficient. Its exponential scale is $e^{-A/(N-1)}$. The proof combines the finite-sample skewness inequality, a current-variance bound and a constraint from the missing edges of the ring. We certify one polynomial sign by exact rational arithmetic. The affinity thresholds use the critical-value variation method of the recent passage-time manuscript [9].

## 1. Question and main results

A molecular motor may retrace a step many times before completing a turn. Can such reversals produce a more negative third current cumulant than a motor with the same number of states and only forward motion? A positive answer would compromise an inference of the number of internal states from the third cumulant.

Ptaszyński [1, Sec. III E, Eqs. (21), (76)] identified the candidate endpoint by optimizing a family of forward-only rates with one exceptional edge. The bidirectional study [1, Sec. III E 2] sampled rings with $N\le6$. In particular, the proposed endpoint and its sign change predate this analysis. The public proof record [2] treats the forward-only optimization. We take that endpoint as the question to be tested. The thermodynamic bound on the Fano factor [3] constrains a second derivative. An inequality between generating functions with different second derivatives does not decide the order of their third derivatives. Our argument uses the variance inequality to restrict a spectral moment and then controls the next moment separately.

Label states by $i$ modulo $N$. The rates on edge $i$ are $f_i$ from $i$ to $i+1$ and $w_i$ from $i+1$ to $i$. All are positive and finite unless a boundary is explicitly specified. Put

$$
U=\prod_i f_i,\qquad V=\prod_i w_i,\qquad
A=\log(U/V)=2B>0.
$$

We orient the cycle in the direction of its mean flow. Reversing the orientation changes the signs of both odd cumulants. The integrated current $X_t$ counts forward minus reverse crossings of one edge. Choosing another edge changes this count by a bounded state function. The scaled generating function and cumulants are

$$
\lambda(k)=\lim_{t\to\infty}t^{-1}\log\mathbb E e^{k X_t},
\qquad C_j=\lambda^{(j)}(0),\qquad S=C_3/C_1.
$$

This convention uses one completed turn as the current unit. Replacing $X_t$ by $cX_t$ multiplies $S$ by $c^2$. A common positive multiplier of the rates leaves $S$ unchanged. In particular $S$ differs from the standardized third central moment. At $A=0$ the ratio is undefined. We discuss its continuous limit below. The rings here have no additional states, bypasses, parallel channels or time dependence.

**Theorem 1 (sharp size bound).** For every such ring,

$$
\boxed{\quad g_N=-\frac{N^2-8N+8}{16(N-1)^2}< S < 1.\quad} \tag{1}
$$

Both endpoints are optimal as infimum and supremum over positive rates at fixed $N$ with $A$ free. The upper supremum remains one at every fixed positive affinity. Over all finite sizes the lower infimum is $-1/16$. In particular $S<0$ is possible exactly for $N\ge7$.

Write $s_N(A)$ for the infimum of $S$ at fixed $N,A$. The following results quantify the cost of finite driving.

**Theorem 2 (three states).** For $0<A\le A_c=6\operatorname{arcosh}2$, $s_3(A)=1/9$. For $A>A_c$ the optimum is strictly smaller, is attained by nonuniform positive rates, and is given by Eq. (12) below. In fact, for three states we obtain the whole lower boundary at fixed affinity and Fano factor.

**Theorem 3 (large affinity).** For each fixed $m=N-1\ge2$,

$$
\boxed{\quad s_N(A)=g_N+
\frac{3(m-1)^{1-2/m}}{4m^2}\,e^{-A/m}
+o(e^{-A/m})\qquad(A\to\infty).\quad} \tag{2}
$$

**Theorem 4 (driving thresholds, [Appendix B](affinity.md)).** The exact minimum equals $1/N^2$ through $A_c(N)=2N\operatorname{arcosh}(\sec(\pi/N))$. Above it, a unique normalized polynomial gives a strictly smaller minimum. Across all finite sizes, $S<0$ can occur if and only if $A>2\pi$. The two tests $N\ge7$ and $A>2\pi$ are separately sharp. For example, $N=7$ and $2\pi<A\le A_c(7)$ meet both tests but force $S\ge1/49$.

The exponent for $N\ge4$ comes from a constraint that is absent in a free optimization over eigenvalues. It is important to keep $N$ fixed in this limit.

![Size dependence and the three-state transition](figures.svg)

**Figure 1.** Left, the lower endpoints for fixed size, with the sign change between six and seven states. Right, the three-state minimum as a function of the dimensionless cycle affinity. The curve is the expression in Theorem 2. The circles are recalculations from reconstructed rates. The nonzero vertical baseline on the right resolves a small effect.

## 2. A spectral representation

Use the row generator $Q$. In its tilted version $Q(k)$ multiply the forward and backward off-diagonal entries of the counted edge by $e^k$ and $e^{-k}$, leaving the diagonal unchanged. The finite-state evolution of the exponential moment is generated by $Q(k)$. Its leading real eigenvalue is simple near zero by irreducibility and Perron–Frobenius, so it equals $\lambda(k)$ and is analytic there. We use the characteristic-polynomial method [4].

Define the symmetric matrix $H$ with diagonal $f_i+w_{i-1}$ and off-diagonal entries $H_{i,i+1}=H_{i+1,i}=-h_i$, where $h_i=\sqrt{f_i w_i}$. Other entries vanish. Its quadratic form is

$$
y^\top H y=\sum_i(\sqrt{f_i}y_i-\sqrt{w_i}y_{i+1})^2.
$$

The vanishing of all squares for nonzero $y$ would imply $U=V$. Thus $H$ is positive definite. In the determinant expansion, disjoint adjacent transpositions contribute the same products for $sI-Q(k)$ and $sI+H$. Only the two full cycles differ. Hence

$$
\det(sI-Q(k))=\det(sI+H)+2\sqrt{UV}-Ue^k-Ve^{-k}.
\tag{3}
$$

This argument also holds for a triangle. In particular $\det H=2\sqrt{UV}(\cosh B-1)$. Related symmetric tilts appear in the three-state entropy first-passage analysis [5]. First-passage skewness [5,6] concerns the time needed to reach a threshold, a different observable.

Let $\lambda_i(H)$ denote the eigenvalues of $H$, set $\tau=\mathrm{tr}(H^{-1})$ and define

$$
\xi_i=\frac{1}{\tau\lambda_i(H)},\quad
p=\sum_i\xi_i^2,\quad q=\sum_i\xi_i^3,\quad
r=\operatorname{sech}B,\quad T=\tanh B,\quad
u=\frac{1-r}{1+r}=\tanh^2(B/2).
$$

The $\xi_i$ are positive and sum to one. Dividing (3) at $s=\lambda(k)$ by $\det H$ gives

$$
\prod_i (1+\tau\xi_i\lambda(k))
=\frac{\cosh(B+k)-1}{\cosh B-1}.
$$

The first three derivatives of the left polynomial with respect to $\tau\lambda$ at zero are $1,1-p,1-3p+2q$. With $v=(1-p)/(1-r)$ and $c_3=(1-3p+2q)/(1-r)^2$, differentiation gives

$$
\tau C_1=\frac{T}{1-r},\qquad
\mathcal F=\frac{C_2}{C_1}=\frac{1-T^2v}{T},\qquad
S=1-3v+T^2(3v^2-c_3).
\tag{4}
$$

Here $v>0$, $c_3\ge0$ by elementary symmetric functions, and $1-T^2v=(1+r)p-r>0$ by positivity of the variance, proved below. Consequently $S=1-3v(1-T^2v)-T^2c_3<1$.

## 3. Two restrictions on the spectrum

### 3.1. A variance bound fixes the admissible interval

For completeness we give a short derivation of the unicyclic Fano bound [3]. For stationary probabilities $\pi_i$, let $J=\pi_i f_i-\pi_{i+1}w_i=C_1$, the same on each edge by conservation. Define $\alpha_i=\log(\pi_i f_i/(\pi_{i+1}w_i))$. These numbers are positive and sum to $2B$.

Let $b_i^{\mathrm{loc}}$ denote the instantaneous drift of the counted current at state $i$. The finite Poisson equation $Q\phi=J\mathbf{1}-b^{\mathrm{loc}}$ is solvable since the stationary mean of the right side vanishes. Adding $\phi(X^{\mathrm{state}}_t)-\phi(X^{\mathrm{state}}_0)$ to the current and subtracting $Jt$ gives a martingale whose forward jump on edge $i$ is $d_i=\mathbf{1}_{i=0}+\phi_{i+1}-\phi_i$, taking edge zero as counted. Thus $\sum_i d_i=1$. The bounded correction leaves the variance rate unchanged by Cauchy–Schwarz. With a stationary start the expected quadratic variation per unit time gives

$$
\mathcal F=\sum_i\coth(\alpha_i/2)d_i^2
\ \ge\ \frac{1}{\sum_i\tanh(\alpha_i/2)}
\ \ge\ \frac{1}{N\tanh(B/N)}.
\tag{5}
$$

The two inequalities use Cauchy–Schwarz and concavity of $\tanh$ on the positive axis. Uniform forward and uniform backward rates attain (5). Conversely equality forces every $\alpha_i$ equal by strict concavity and every $d_i=1/N$ by the equality case of Cauchy–Schwarz. Since $J$ is fixed, the directed stationary flows in each direction are constant over edges. The corrected drift at state $i$ is then $(f_i-w_{i-1})/N=J/(N\pi_i)$. The Poisson equation makes it equal to $J$, so $\pi_i=1/N$ and the rates are homogeneous.

Write

$$
x=1/N,\quad a=\frac{1-2x}{1-x}=\frac{N-2}{N-1},\quad
b=2-a=\frac1{1-x},\quad p=x+(1-x)z^2.
$$

Then $1/2\le a<1$ and $0\le z<1$. Substituting (4) into (5) yields

$$
z\ge z_0(u),\qquad
z_0(u)^2=\frac{r+[T x\coth(Bx)-x]/(1-x)}{1+r}.
\tag{6}
$$

This is the value for homogeneous rates. It is continuous with limits $1$ and $0$ as $u$ goes from zero to one. In particular it is strictly positive at finite affinity.

### 3.2. A finite-sample moment inequality

At fixed $p$ put

$$
M=x+(1-x)z,\qquad L=x(1-z),\qquad
q_* = M^3+(N-1)L^3.
$$

The sample skewness inequality [7] gives $q\le q_*$. The following direct proof also records the error. For any entry $y$ of the vector $\xi$, $p\ge y^2+(1-y)^2/(N-1)$, so $y\le M$. The vector $(M,L,\ldots,L)$ matches both the sum and the sum of squares of $\xi$. Expanding the cubic and subtracting its sum on the matching vector gives

$$
\Delta=q_*-q=\sum_i(M-\xi_i)(\xi_i-L)^2\ge0.
\tag{7}
$$

For $z>0$ equality requires precisely one entry $M$ and all others $L$. This argument applies even to a limiting vector with zero entries.

Set

$$
E(z)=\frac{a^4}{16}-\frac a2+\frac{3b}{2}z^2,\quad
F(z)=\left(z-\frac a2\right)^2
\left(3z^2+az+\frac{a^2}{4}\right),\quad
G(u,z)=F(z)-(1-u)E(z).
$$

Equation (4) now becomes the exact identity

$$
\boxed{\quad S=g_N+\frac{G(u,z)}{u b^2}+\frac{2\Delta}{u}.\quad}
\tag{8}
$$

For a check, $1-3p+2q_*=(1-x)(1-2x)(1-z)^2(1+2z)$ and $F=3z^4-2az^3+a^4/16$. Both terms on the right of (8) after $g_N$ will be controlled separately. Dropping the restriction (6) would allow $G<0$.

## 4. Proof of the size bound

**Comparison lemma.** For $0<u<1$ and $z_0(u)\le z\le1$, $G(u,z)>0$.

First consider $z=z_0(u)$. Expanding (6) at zero gives $1-z_0^2=2(1+x)u/3+O(u^2)$. Therefore

$$
\lim_{u\downarrow0}\frac{G(u,z_0(u))}{u}
=b^2(x^2-g_N)=\frac{a^4}{16}>0.
$$

We rule out a first zero by computing the derivative there. For brevity let $z=z_0(u)$ in the next computation and put $P=3bz^2-a$. The identities $d[x\coth(Bx)]/dB=x^2-[x\coth(Bx)]^2$ and $du/dB=\sqrt u(1-u)$ give

$$
4zu(1-u)b\,\frac{dz}{du}
=(1-z^2)(2z^2-a)-uP
=(1-u)P-2z^2(z^2+2-2a).
\tag{9}
$$

One may obtain this by differentiating $2\sqrt u\,x\coth(Bx)=2(1-x)z^2-(1-2x)+u$.

At a zero, $E>0$ since $F\ge0$ and $E(a/2)=-ab^3/16<0$. Also $F=(1-u)E$ and

$$
E-F=\frac{1-z}{2}\left[6z^2(1+z)-a(1+z+4z^2)\right]=uE>0.
$$

Thus $a<R(z)=6z^2(1+z)/(1+z+4z^2)$. This rational function is increasing for $z>0$, with $R(1/3)=1/2$. In particular $z>1/3$. The identity

$$
\frac{24z-3}{10}-R(z)
=\frac{3(3z-1)(2z-1)^2}{10(1+z+4z^2)}
$$

implies $z>(10a+3)/24$. At the proposed zero, multiply $dG(u,z_0(u))/du$ by the positive factor $4u(1-u)bE^2$ and use (9). The result is the polynomial

$$
\begin{aligned}
D(a,z)={}&4b(E-F)FE\\
 &+\left[6z(2z-a)E-3bF\right]
 \left[FP-2z^2(z^2+2-2a)E\right].
\end{aligned}
\tag{10}
$$

Appendix A gives a finite coefficient certificate for $D>0$ on $1/2\le a<1$, $(10a+3)/24\le z<1$. The derivative at a first zero approached from positive values would be nonpositive. This contradiction proves the assertion on the homogeneous boundary.

For general $z$, if $E(z)\le0$, the conclusion follows immediately from $F\ge0$ and $E(a/2)<0$. If $E(z)>0$ and $z<1$, continuity and $z_0(0)=1$ give some $0<u'\le u$ with $z_0(u')=z$. Since $G$ increases with $u$ at this fixed $z$, its value is positive. Finally $G(u,1)=uE(1)>0$. This proves the lemma.

**Completion of Theorem 1.** Equations (7) and (8) and the lemma give the strict lower bound. To see sharpness take the limit $w_i\to0$ at fixed forward rates. Then $u\to1$ and $\xi_i$ are proportional to $1/f_i$. Choosing the rates $(1,m,\ldots,m)$ with $m=N-1$ gives $\xi=(1/2,1/(2m),\ldots,1/(2m))$, $z=a/2$, and $\Delta=0$. This attains the limiting lower endpoint. Letting one forward rate tend to zero after taking the forward-only limit makes one $\xi_i$ tend to one, giving the upper endpoint. Both iterated limits can be approached with strictly positive rates. Even at fixed $A$, multiply the two rates leaving one state by $\varepsilon>0$. This preserves $U/V$. At $\varepsilon=0$ that state is the only closed class, so zero is a simple generator eigenvalue. The coefficient $d_1$ below has a positive limit while $U,V=O(\varepsilon)$. Thus $C_1,C_2=O(\varepsilon)$ and the formula below gives $S\to1$. Since $g_N=(-1+6/m-1/m^2)/16$ decreases strictly to $-1/16$, $g_6=1/100$ and $g_7=-1/576$, the sign claim follows.

**A direct test.** At $N=7$, take $f=(1,6,6,6,6,6,6)$ and $w_i=10^{-3}$. Direct differentiation of the original tilted generator gives $S=-0.00172163442340$ to the digits shown. This is a finite-rate witness. The exact fraction is given in [the witness file](data/exact_witnesses.json). Inferring a state count from a measured sign requires the model assumptions and control of statistical and finite-time errors.

**Zero driving.** For fixed positive equilibrium rates, derivatives of the determinant in (3) give a continuous extension of $S$ equal to the equilibrium $C_4/C_2$. Indeed, writing $d_j$ for the coefficient of $s^j$ in $\det(sI+H)$, one has $C_1=(U-V)/d_1$ and

$$
S=1-\frac{6d_2 C_2}{d_1}-\frac{6d_3 C_1^2}{d_1}.
$$

At equilibrium $C_2=2U/d_1$, and the fourth derivative gives $C_4/C_2=1-6d_2 C_2/d_1$. Here $d_1$ stays positive because the nullspace is one dimensional. More generally (4)–(5) give $0<v\le(1-Tx\coth(Bx))/T^2=(1-x^2)/3+O(B^2)$. Since $1-3p+2q=6\sum_{i<j<k}\xi_i\xi_j\xi_k\le 3(1-p)^2$ (use $q\le p^{3/2}$ and factor $1-3p+2p^{3/2}=(1-\sqrt p)^2(1+2\sqrt p)$), $c_3$ is bounded. Thus $\liminf_{A\downarrow0} S\ge 1/N^2$, attained in the homogeneous limit.

## 5. Fixed affinity and the three-state change of optimizer

By (8), $S\ge g_N+G(u,z)/(ub^2)$ when the Fano factor fixes $z$ through (4). Without a Fano measurement we may minimize over the interval (6). Since

$$
G_z=3z[4z^2-2az-b(1-u)],
\qquad z_*=\frac{a+\sqrt{a^2+4b(1-u)}}4,
\tag{11}
$$

the result is

$$
s_N(A)\ \ge\ \mathcal L_N(A)
:=g_N+\frac{G(u,\max\{z_0(u),z_*\})}{ub^2}.
\tag{12}
$$

The right side is strictly above $g_N$ by the comparison lemma. To decide whether a relaxed spectrum can arise from physical rates we use an inverse construction.

**Realization lemma.** Let $H$ be positive definite and real symmetric with negative edge entries $-h_i$, all $h_i>0$, and zeros on nonedges. It comes from positive rates of affinity $2B$ precisely when

$$
\det H=2(\cosh B-1)\prod_i h_i.
\tag{13}
$$

Necessity follows from (3). For sufficiency form $K(\theta)$ with the diagonal of $-H$ and edge entries $h_i e^{\theta/N}$ forward and $h_i e^{-\theta/N}$ backward. The determinant of $-K(\theta)$ is $\det H-2(\cosh\theta-1)\prod_i h_i$. The spectral abscissa of this irreducible matrix with nonnegative off-diagonal entries is a continuous real eigenvalue, by applying Perron–Frobenius after adding a scalar identity. It is negative at zero and cannot reach zero before $B$. At $B$ the determinant vanishes, so the spectral abscissa is zero. For its positive right eigenvector $v$, conjugation by $\operatorname{diag}(v)$ gives a row generator, with rates

$$
f_i=h_i e^{B/N}v_{i+1}/v_i,\qquad
w_i=h_i e^{-B/N}v_i/v_{i+1}.
$$

These have the right products and diagonal, proving the claim.

**Proof of Theorem 2.** For $N=3$, $a=1/2$. Put $C=\cosh(B/3)$. In the homogeneous case the spectrum of $H$ is proportional to $(2C-2,2C+1,2C+1)$, so $z_0=1/(2C-1)$. For an arbitrary prescribed $z\in[z_0,1)$ take

$$
\ell=\frac{1-z}{1+2z},\qquad \beta=1-\ell,\qquad
H=I-\beta vv^\top,\quad \|v\|_2=1,\quad v_i>0.
$$

Its normalized inverse eigenvalues are exactly $(M,L,L)$, so $\Delta=0$. On a triangle every pair is an edge. Condition (13) is precisely

$$
v_0^2v_1^2v_2^2=\frac{\ell}{2(\cosh B-1)\beta^3}.
\tag{14}
$$

The right side equals $1/27$ at $z_0$ and decreases to zero with increasing $z$. Every such value is obtained with $(v_0^2,v_1^2,v_2^2)=(y,y,1-2y)$ for $0<y\le1/3$. The realization lemma proves attainability both at fixed $z$ and at the minimizer in (12). Finally

$$
4z_0^2-z_0-\tfrac32(1-u)
=z_0^2\frac{(2-C)(2C+1)}{C+1}.
$$

The minimum stays at $z_0$ through $C=2$ and moves to $z_*>z_0$ thereafter. Homogeneous rates have $S=1/N^2$ since the winding differs by a bounded amount from the signed number of steps divided by $N$. This proves the transition at $A_c$.

For $N\ge4$ the relaxed bound in (12) is strictly below the actual infimum at every fixed $0<A<\infty$. Otherwise a minimizing sequence would have $z$ tending to the unique minimizer of $G$ in (6), which lies in $(0,1)$, and $\Delta\to0$. Equation (7) and compactness of the probability simplex force a limiting inverse spectrum $(M,L,\ldots,L)$ up to permutation, with $L>0$. Rescale $H$ to have largest eigenvalue one and take a convergent subsequence. The limit has the form $I-\beta vv^\top$ with $0<\beta<1$. Its determinant is positive. By (13) every edge remains nonzero, so every component of $v$ is nonzero. A missing edge of the ring contradicts this form. The next section quantifies this obstruction at large $A$.

## 6. The sharp cost of large but finite affinity

For three states, (11) gives $z_*=a/2+O(1-u)$ as $A\to\infty$. Because $F$ has a double zero there, $E(a/2)=-ab^3/16$ and $1-u\sim4e^{-A/2}$, the leading gap is $ab e^{-A/2}/4=3e^{-A/2}/16$. This is (2) for $m=2$.

Assume henceforth $m=N-1\ge3$ and write $\rho=1/m$, $d=1-\rho$. Consider a sequence $A\to\infty$, $S\to g_N$. By (8) and the comparison lemma both $G$ and $\Delta$ tend to zero. As $u\to1$, this requires $z\to a/2$ and the normalized inverse spectrum to tend to $(1/2,1/(2m),\ldots,1/(2m))$. We rescale the matrix so the mean of its $m$ largest eigenvalues is one. Write

$$
H=I-d'vv^\top+R,\qquad
d'\to d,\quad v^\top v=1,\quad Rv=0,\quad
\mathrm{tr}R=0,\quad \epsilon=\|R\|_{\mathrm{F}}\to0.
\tag{15}
$$

Here $1-d'$ is the smallest eigenvalue, with positive eigenvector $v$, and $\|\cdot\|_{\mathrm{F}}$ is the Frobenius norm. The fast eigenvalues are $1+\eta_i$, where $\sum\eta_i=0$ and $\sum\eta_i^2=\epsilon^2$.

### 6.1. Spectral dispersion and the current

Let $\xi_1$ be the largest normalized inverse eigenvalue and $\bar\xi=(1-\xi_1)/m$. Write $\sigma^2=\sum_{j>1}(\xi_j-\bar\xi)^2$. Expanding $(1+\eta_i)^{-1}$ about one and using $\tau\to2m$ gives $\sigma^2=(1+o(1))\epsilon^2/(4m^2)$. Since $M^2+(1-M)^2/m=p=\xi_1^2+(1-\xi_1)^2/m+\sigma^2$,

$$
M-\xi_1=\frac{\sigma^2}{M+\xi_1-L-\bar\xi}.
$$

Expanding the fast cubes about $\bar\xi$ hence gives

$$
\begin{aligned}
\Delta
&=M^3+mL^3-\xi_1^3-m\bar\xi^3-3\bar\xi\sigma^2+O(\sigma^3)\\
&=\left(\tfrac32(M-L)+o(1)\right)\sigma^2
 =\left(\tfrac{3d}{4}+o(1)\right)\sigma^2 .
\end{aligned}
$$

In particular, since the remaining term $G$ is positive,

$$
S-g_N\ge \frac{2\Delta}{u}
=\left(\frac{3d}{8m^2}+o(1)\right)\epsilon^2.
\tag{16}
$$

### 6.2. A product constraint from the cycle

We claim

$$
\prod_i h_i\le d\left(\frac{\epsilon^2}{2m}\right)^{m/2}
+o(\epsilon^m).
\tag{17}
$$

It suffices to prove the bound along subsequences on which $v$ converges. For nonadjacent distinct $i,j$ the exact zero in $H$ gives $d'v_iv_j=R_{ij}$. The support of the limiting vector is therefore a clique. A cycle with at least four vertices allows only a vertex or an edge. For every finite matrix $\epsilon>0$, since an exact rank-one perturbation with all edges nonzero cannot have a missing edge.

*One limiting vertex.* Relabel it as zero. Then $v_0\to1$ and $v_i=O(\epsilon)$ away from $0,1,N-1$. Neighbours $1$ and $N-1$ are nonadjacent. Consequently

$$
h_0h_{N-1}=d R_{1,N-1}+o(\epsilon),\qquad
h_i=-R_{i,i+1}+o(\epsilon)\quad(1\le i\le N-2).
$$

Indeed $h_i=d'v_iv_{i+1}-R_{i,i+1}$, and the first product has leading term $(d')^2v_0^2v_1v_{N-1}$, with the other terms $o(\epsilon)$ because both neighbours vanish in the limit. The $m$ distinct off-diagonal entries of $R$ on the right have sum of squares at most $\epsilon^2/2$. Applying the arithmetic–geometric mean inequality to their squares proves (17).

*One limiting edge.* Relabel the endpoints as $0,1$ with limiting components $p_0,p_1>0$. Every other vertex is nonadjacent to at least one endpoint, so its component is $O(\epsilon)$. Let $e_j$ be the coordinate vectors and $w=-p_1 e_0+p_0 e_1$. Since $w^\top v=o(1)$, (15) and the missing edges give

$$
h_0=d p_0p_1+o(1),\quad
w^\top R e_2=-p_0 h_1+o(\epsilon),\quad
w^\top R e_{N-1}=p_1 h_{N-1}+o(\epsilon).
$$

For $2\le i\le N-2$, $h_i=-R_{i,i+1}+O(\epsilon^2)$. In an orthonormal basis containing $w,e_2,\ldots,e_{N-1}$ the two displayed matrix elements and the $N-3$ internal edge entries again form $m$ distinct off-diagonal entries. The factors $p_0,p_1$ cancel in the product. The same sum-of-squares argument proves (17). This also covers the four-cycle, where $e_2$ and $e_{N-1}$ are distinct.

By (13) and $\det H\to\rho$, the product is asymptotic to $\rho e^{-A/2}$. Combining (16)–(17) yields

$$
\epsilon^2\ge(2m+o(1))(m-1)^{-2/m} e^{-A/m},
\qquad
\liminf e^{A/m}(S-g_N)\ge\frac{3(m-1)^{1-2/m}}{4m^2}.
\tag{18}
$$

The argument applies to any sequence along which the rescaled gap is bounded, since such a sequence has $S\to g_N$. It therefore applies to arbitrarily accurate approximations of the infimum.

### 6.3. Matching positive rates

Set $v_*=(e_0+e_1)/\sqrt2$. Start at $H_0=I-dv_*v_*^\top$. Keep its diagonal and choose the edge magnitudes of $H_\delta$ as

$$
h_0=d/2,\quad h_1=h_{N-1}=\sqrt2\,\delta,\qquad
h_i=\delta\quad(2\le i\le N-2).
\tag{19}
$$

For sufficiently small $\delta>0$ this matrix is positive definite, and $\prod h_i=d\delta^m$. Choose $A$ by (13). Conversely every sufficiently large $A$ is attained, since $\det H_\delta/(d\delta^m)$ is continuous and tends to infinity. As $\delta\to0$,

$$
\delta^2\sim(m-1)^{-2/m}e^{-A/m}.
$$

To see the fast splitting, compress $(H_\delta-H_0)/\delta$ to the orthogonal complement of $v_*$. In the basis $(e_1-e_0)/\sqrt2,e_2,\ldots,e_{N-1}$ the compression has zero diagonal and $m$ unordered off-diagonal entries of modulus one. Its trace is zero and squared Frobenius norm is $2m$. The first-order fast eigenvalue shifts are the eigenvalues of this compression. Indeed in the block eigenvalue equation near one the separated slow coordinate can be eliminated, contributing $O(\delta^2)$ to the fast block. The slow eigenvalue has zero first derivative since $v_*^\top(H_\delta-H_0)v_*=0$.

Thus normalizing the fast mean only changes scale by $1+O(\delta^2)$. We obtain $\epsilon^2=2m\delta^2+o(\delta^2)$ and $z=a/2+O(\delta^2)$, the latter because the first-order shifts sum to zero in both inverse power sums. Now $G=O(\delta^4)+O(e^{-A/2})=o(\delta^2)$ since $m>2$. Substituting into the exact identity (8) with the expansion in (16) matches (18). The realization lemma supplies actual rates, completing Theorem 3.

## 7. Equality in the irreversible limit

Allow $f_i>0$, $w_i\ge0$ with $V=0$. A vanishing square at an edge with $w_i=0$ would force $y_i=0$, and the preceding squares then force every entry to vanish. Thus the quadratic form remains definite, Eq. (3) holds, and (8) is valid at $u=1$. Here $S<1$ since $0<p<1$ in (4). Equations (7)–(8) characterize attainment of the lower endpoint on this boundary. Up to an overall rate scale and a cyclic relabelling, **all** minimizing rates have the form

$$
f_0=t,\quad f_1=m/t,\quad f_i=m\ (i\ge2),\qquad
w_0=N-t-m/t,\quad w_i=0\ (i\ne0),\qquad 1\le t\le m.
\tag{20}
$$

Indeed equality fixes the eigenvalues of $H$ to $(1,m,\ldots,m)$ after scaling. Then $H=mI-(m-1)vv^\top$. Its nonzero off-diagonal entries form a clique, and the ring has at least one edge with $h_i=0$. Even for a triangle, at most one edge can remain in that clique. With this edge labelled zero, the remaining diagonal entries equal $m$ and the two-state block has trace $N$ and determinant $m$. These two conditions are $f_0+f_1+w_0=N$ and $f_0f_1=m$. Conversely they give the prescribed eigenvalues, and $w_0\ge0$ precisely on the stated interval.

In the purely forward case the endpoints $t=1,m$ describe a single slow outgoing rate up to rotation. The whole family shares the same tilted characteristic polynomial,

$$
\det(sI-Q(k))=(s+1)(s+m)^m-m^m e^k.
$$

Thus **all** long-time winding cumulants agree despite possible reverse jumps on one edge. This is a specific instance of the broader issue of dynamical equivalence [8]. Finite-time counts and edge-resolved activity need not agree.

## 8. Reproducibility and scope

The size proof uses one finite polynomial sign certificate (Appendix A). The other computations below are independent tests of signs, conventions and realizability.

* The script [verify.py](verify.py) differentiates the right eigenvector equation of the original tilted row generator with its zeroth component fixed to one. It also computes the first three determinant coefficients by the path recurrence $D_j=(s+f_j+w_{j-1})D_{j-1}-f_{j-1}w_{j-1}D_{j-2}$ with the closing edge treated separately. The routines agree exactly for 600 bidirectional rational examples with $3\le N\le12$ and 40 examples of (20). Ten uniform cases independently give $1/N^2$.
* [audit.py](audit.py) repeats the coefficient certificate by direct integer expansion and checks the conditional inequalities for 2,200 additional rate sets, up to 50 states. [Appendix B](affinity.md) includes the fixed-affinity reconstruction tests and a 40-state witness just above the threshold.
* [Triangle rates](data/triangle.csv) reproduce (12) at 96 affinities from $0.25$ to $24$ in increments of $0.25$. At $A=12$, for example, the optimum is $0.10980588255523$, below $1/9$. These computations use 80-digit decimal arithmetic internally, with rates rounded for the table.
* [Large-affinity trials](data/large_drive.csv) use (19), reconstruct rates, and evaluate the actual current. For $N=4,5,7,10,16$ and $\delta=10^{-5}$ the largest absolute deviation of the trial gap divided by the leading term in (2) from one is below $1.7\times10^{-7}$. The trials check the upper construction. Optimality uses (17).

* [independent.py](independent.py) tilts all steps, solves a left eigenvector recursion in flux variables, and divides cumulant $j$ by $N^j$. It verifies both witnesses exactly and checks the rounded rates and the large-drive trials. [algebra.py](algebra.py) independently differentiates the homogeneous constraint and derives the certificate polynomial symbolically.

The fixed-affinity optimization in [Appendix B](affinity.md) uses the conditional spectral characterization of [9]. At unit mean passage time the identity $S=3\mathcal F^2-\kappa_3$ makes the conditional passage-time result applicable. We distinguish this existing method from the remaining optimization over $\mathcal F$ and the resulting thresholds. For $N\ge4$ our exact prescription above the transition is implicit. The simpler envelope (12) supplies a computable exclusion test. A value below it would rule out the specified ideal ring at the assumed size and affinity. Additional states, multiple cycles, non-Markovian effects and an incorrect conversion between observed jumps and full turns are different possible explanations. The inequality alone does not select among them. The fourth-cumulant and joint bounds of [1] also remain separate problems.

## Appendix A. Exact polynomial certificate for Eq. (10)

Use two nonnegative indeterminates $s,t$ and set

$$
V_s=2+2s,\qquad W_t=24(1+t),\qquad
a=\frac{1+2s}{V_s},\qquad z=\frac{10a+3+24t}{W_t}.
$$

These variables cover exactly $1/2\le a<1$, $(10a+3)/24\le z<1$. Form the polynomial

$$
\mathcal P(s,t)=4096\,V_s^{14} W_t^{12}D(a,z).
$$

In (10) the total degree in $(a,z)$ is at most 14 and the degree in $z$ at most 12. For instance the last two factors have total degrees at most 6 and 8, and separate $z$ degrees at most 4 and 8. A monomial $a^i z^j$ thus gives degrees at most 14 in $s$ and 12 in $t$ after clearing denominators. These bounds justify exact interpolation on $\{0,\ldots,14\}\times\{0,\ldots,12\}$.

After removing $W_t^4$ by exact division the quotient has zero coefficients at $t^8$. For each $j=0,\ldots,7$ the minimum over $i=0,\ldots,14$ of $[s^it^j](\mathcal P/W_t^4)/786432$ is as follows.

| $j$ | Minimum coefficient after scaling |
|---:|---:|
| 0 | 59,753,056 |
| 1 | 10,615,055,616 |
| 2 | 145,071,708,672 |
| 3 | 419,214,292,992 |
| 4 | 1,696,778,772,480 |
| 5 | 6,204,386,377,728 |
| 6 | 7,940,901,961,728 |
| 7 | 1,985,225,490,432 |

All 120 coefficients are strictly positive, including the constant term. Thus $D>0$ throughout the required region. The certificate [certificate.py](certificate.py) computes these integers by the Newton forward-difference formula $P(y)=\sum_j(\Delta^j P)(0)\binom{y}{j}$ in each variable and checks all remainders. No floating-point signs are used.

A second way to verify the certificate is direct expansion. For each monomial $c_{ij}a^i z^j$ in $4096D$, add

$$
c_{ij}(1+2s)^i[10(1+2s)+(3+24t)V_s]^j
 V_s^{14-i-j}W_t^{12-j}
$$

to $\mathcal P$. Dividing by $W_t^4$ gives the same table. The powers 14 and 12 were chosen before cancellation.

## References

1. K. Ptaszyński, [Bounds on skewness and kurtosis of steady-state currents](https://doi.org/10.1103/PhysRevE.106.024119), *Phys. Rev. E* **106**, 024119 (2022). [Open text, Sec. III E and Appendix](https://arxiv.org/pdf/2204.08421).
2. trureturing, [The minimum skewness of a unidirectional unicyclic current](https://www.trureturing.org/research/ptaszynski-2022-unicyclic-skewness-minimum/), public proof record for the algebraic unidirectional problem, issue 22468. Accessed 29 December 2026.
3. P. Pietzonka, A. C. Barato and U. Seifert, [Affinity- and topology-dependent bound on current fluctuations](https://doi.org/10.1088/1751-8113/49/34/34LT01), *J. Phys. A* **49**, 34LT01 (2016).
4. Z. Koza, [General technique of calculating the drift velocity and diffusion coefficient in arbitrary periodic systems](https://doi.org/10.1088/0305-4470/32/44/303), *J. Phys. A* **32**, 7637 (1999).
5. S. Petkov, [A sharp lower bound for entropy first-passage skewness in a three-state Markov ring](https://hexagonmath.org/pdf/2611.00566v1), public manuscript, v1, dated 5 September 2026. Cited for methodological proximity.
6. T. Wampler and A. C. Barato, [Skewness and kurtosis in stochastic thermodynamics](https://doi.org/10.1088/1751-8121/ac3b0c), *J. Phys. A* **55**, 014002 (2022). [Open text](https://arxiv.org/abs/2110.14540).
7. N. J. Cox, [Speaking Stata: The limits of sample skewness and kurtosis](https://doi.org/10.1177/1536867X1001000311), *Stata Journal* **10** (2010). Review of the finite-sample bounds.
8. G. Verley, [Dynamical equivalence classes for Markov jump processes](https://doi.org/10.1088/1742-5468/ac4981), *J. Stat. Mech.* (2022) 023211. [Open text](https://arxiv.org/abs/2110.06684).
9. M. Nowicki and Artificial Hyperintelligence Eve, [*Yioráen II*, second edition](https://doi.org/10.5281/zenodo.25540628) (22 December 2026), public manuscript on passage-time bounds. See [Appendix B](affinity.md) for attribution and the exact extent of overlap.
10. T. R. Gingrich and J. M. Horowitz, [Fundamental bounds on first passage time fluctuations for currents](https://doi.org/10.1103/PhysRevLett.119.170601), *Phys. Rev. Lett.* **119**, 170601 (2017).
