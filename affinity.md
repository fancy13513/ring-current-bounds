# Appendix B. The exact driving threshold for negative winding skewness

[Return to the main manuscript](manuscript.md)

This supplement uses the notation of the main paper. Its argument is independent of the polynomial sign certificate. It gives a second physical inference from the sign of $C_3/C_1$, alongside the seven-state test.

**Theorem 4.** At fixed $N\ge3$ define

$$
A_c(N)=2N\,\operatorname{arcosh}\!\left(\sec\frac{\pi}{N}\right).
\tag{B1}
$$

For $0<A\le A_c(N)$ the exact minimum of $S$ is $1/N^2$. Above $A_c(N)$ the minimum is strictly below $1/N^2$ and is attained at the unique normalized polynomial specified in (B8) below. For a given $A>0$ there exists a finite bidirectional ring with $S<0$ **if and only if**

$$
\boxed{A>2\pi.}
\tag{B2}
$$

In fact, every sufficiently large size works above this threshold. This last statement concerns the existence of rates for each such size. Homogeneous rates always have positive $S$.

### Relation to earlier passage-time results

The spectral characterization, inverse Jacobi construction, gap variations and continuation argument in Sections B1–B3 below follow the finite-ring method of *Yioráen II* [9, pp. 4–9, Proposition 2, Theorem 3 and Lemma 4]. That public manuscript treats first-passage distributions. Its conditional theorem is directly relevant. For a lifted walk started at a fixed site let $T_+$ be the time to reach the site one period ahead. In units with $C_1=1$, local inversion [6,10] gives $\mathcal F=\kappa_2$ and $S=3\mathcal F^2-\kappa_3$ for passage cumulants $\kappa_j$. In particular, maximizing the third passage cumulant at fixed variance already selects the conditional minimizer of the current ratio. To check signs directly, stop the exponential eigenfunction martingale for the lifted displacement in turns at $T_+\wedge t$. Its periodic positive eigenvector has identical values at the two endpoints. For small $k>0$ the stopped process is bounded because the position cannot overshoot the target and $\lambda(k)>0$. On paths still running at $t$ its value tends to zero. Hence $\mathbb E e^{-\lambda(k)T_+}=e^{-k}$. The tail decays exponentially since $T_+>t$ implies displacement below one turn and a small negative tilt has $\lambda(k)<0$. Thus expansion is legitimate. With unit mean, $-\log\mathbb E e^{-sT_+}=s-\kappa_2s^2/2+\kappa_3s^3/6+O(s^4)$, giving the stated relations. We claim no priority for that reduction. We include a derivation in current variables so that the results can be checked without assuming the conclusions of [9].

The remaining optimization changes the variance at fixed affinity. The sign of its derivative, the single change of optimizer, and the finite-size and size-independent thresholds are the focus of Sections B4–B5. None of the main paper's proofs of the size bound, triangle formula or sharp large-affinity coefficient requires Appendix B.

## B1. Polynomial coordinates

Normalize time so $C_1=1$. From (3) define

$$
P(s)=1+\frac{\det(sI+H)}{2\prod_i h_i},\qquad
P(\lambda(k))=\cosh(B+k).
$$

Thus $P(0)=\cosh B$ and $P'(0)=\sinh B$. The polynomials $P-1$ and $P+1$ have strictly negative real roots counting multiplicities. Indeed reversing the sign of a single symmetric edge of $H$ changes its determinant polynomial by $4\prod h_i$ and leaves a positive definite quadratic form, now with a plus sign in one square. The two level sets are the negatives of the two spectra.

Use the enlarged class of polynomials with these levels, normalization and positive leading coefficient, of degrees $1\le d\le N$. It is compact. In the factorizations $P(s)\mp1=(\cosh B\mp1)\prod_{j=1}^N(1+p_j^\pm s)$ the parameters are nonnegative, with zeros for missing degrees, and their sums are fixed by the slope. Hence subsequences converge in both factorizations. The positive slope prevents degree zero.

For degree $d\ge2$ the critical points $0>c_1>\cdots>c_{d-1}$ are simple and

$$
(-1)^i P(c_i)\ge1,\qquad
t_i=-1/c_i,\qquad
P'(s)=\sinh B\prod_{i=1}^{d-1}(1+t_i s).
\tag{B3}
$$

Indeed Rolle interlacing with multiplicities applies to both levels. A repeated derivative root would have to be shared by both levels. Each successive minimum or maximum must reach the corresponding outer level. Conversely these alternating inequalities give the two real level sets by following the monotone intervals, counting tangencies twice. We call inequality $i$ open when it is strict.

**Realization at degree $N$.** For clarity the following inverse construction shows that optimizing over this compact class introduces no fictitious full-degree minimizer. Put $D_0=1/(2\,\mathrm{lc}(P))$, where $\mathrm{lc}$ denotes the leading coefficient, and $Q_0(s)=\prod_i(s-c_i)$. Choose two positive numbers $u_i,v_i$ with

$$
u_i+v_i=-\frac{2D_0P(c_i)}{Q_0'(c_i)},\qquad
u_iv_i=\frac{D_0^2}{Q_0'(c_i)^2}.
$$

Their existence follows from (B3) and the sign of $Q_0'(c_i)$. Put $g^2=\sum u_i$. In the probability measure of weights $u_i/g^2$ at $c_i$, orthonormalize $1,s,\ldots,s^{N-2}$ with positive leading coefficients. Multiplication by $s$ gives a symmetric tridiagonal matrix $J$ with positive off-diagonal entries. This follows from orthogonality and degree, with adjacent entries given by ratios of leading coefficients. Its characteristic polynomial is $Q_0$.

Let $L_0$ be the product of these off-diagonal entries and $\alpha_i,\beta_i$ the first and last coordinates of a normalized eigenvector of $J$ at $c_i$. Then $\alpha_i^2=u_i/g^2$ from the constant basis element. Taking residues of the corner entry $L_0/Q_0(s)$ of $(sI-J)^{-1}$ gives $\alpha_i\beta_i=L_0/Q_0'(c_i)$. Hence with $k=D_0/(g L_0)$ we have $k^2\beta_i^2=v_i$.

Add a vertex with diagonal $b_0$ connected to the two endpoints of $J$ by $g,k$ to make a symmetric matrix $K$. By the Schur complement,

$$
\det(sI-K)=Q_0(s)\left[s-b_0-\sum_i\frac{u_i+v_i}{s-c_i}\right]-2D_0.
$$

Choose $s-b_0$ as the polynomial part of $2D_0P/Q_0$. The residues then give $\det(sI-K)=2D_0(P(s)-1)$. The real level condition ensures $H=-K$ is positive definite, and the product of edge magnitudes is $D_0$. Equation (13) holds, so the realization lemma gives a genuine positive ring. The construction only needs degree $N\ge3$. Smaller degrees below are auxiliary optimization variables.

## B2. Which direction lowers the current ratio?

Let $T_1=\sum_i t_i$ and $T_2=\sum_{i<j}t_it_j$. Differentiating $P(\lambda(k))=\cosh(B+k)$ at zero in the chosen time units gives

$$
\mathcal F=\coth B-T_1,\qquad S=1-3T_1\mathcal F-2T_2.
\tag{B4}
$$

The critical values are local coordinates at fixed degree and normalization. The differential for a variation of the coefficients of $s^2,\ldots,s^d$ is evaluation at all $c_i$, an invertible Vandermonde matrix after multiplying rows by $c_i^2$. Movement of the critical points makes no contribution to the first differential of a critical value.

For node $t_i$ consider the polynomial vector field

$$
\dot P(s)=-\frac{s^2P'(s)}{1+t_i s}.
\tag{B5}
$$

Only critical value $i$ changes, and its signed height increases because the sign of $\dot P(c_i)$ is $(-1)^i$. This is an admissible direction at a closed inequality and both signs are admissible at an open inequality. Comparing coefficients through order three gives $\dot T_1=-2$ and $\dot T_2=-3(T_1-t_i)$, hence

$$
\dot{\mathcal F}=2,\qquad \dot S=6(\mathcal F-t_i).
\tag{B6}
$$

If an inequality with $j>1$ were open at a minimum, combining the first direction with the negative of direction $j$ would give $\dot S=6(t_j-t_1)<0$. All other heights can be kept fixed by the coordinate property.

A minimum cannot lose degree. Degree one gives $S=1$ and the homogeneous $N$-ring does better. At $2\le d<N$, combine (B5) for $i=1$ with $+s^2P'(s)$. The last direction is the negative of the formal node-zero variation. It increases the degree, and the sum gives $\dot{\mathcal F}=0$, $\dot S=-6t_1<0$. To implement it, prescribe the coefficient of $s^{d+1}$ as a small positive parameter times $d\,\mathrm{lc}(P)$, prescribe the old critical heights with these first derivatives, and solve for coefficients $2$ through $d$ by the same invertible differential. The additional derivative root is real, tends to negative infinity and is asymptotic to $-d\,\mathrm{lc}(P)/[(d+1)\mathrm{lc}(P_{\mathrm{new}})]$. The two leading terms there give sign $(-1)^d$ and magnitude diverging to infinity. This is admissible, ruling out the proposed minimum. Consequently the minimizer has degree $N$ with only the first inequality allowed to be open.


## B3. Following the first critical value

When all inequalities are equalities, $P$ is the affinely scaled Chebyshev polynomial

$$
P_N(s)=\mathsf T_N\left(\cosh h+\frac{\sinh h}{N}s\right),
\qquad h=B/N,\qquad \mathsf T_N(\cos\theta)=\cos(N\theta).
$$

Indeed in $(P^2-1)/(P')^2$ the double contacts cancel, leaving $(s-l)(s-r)/N^2$ with $l<r$ the outer roots. Integrate $P'/\sqrt{P^2-1}$ from $r$ for $s>r$ to get the Chebyshev form. The value and slope at zero fix its constants.

Starting at $P_N$, follow (B5) for $i=1$ using parameter $\theta$ with $\theta=0$ at the start. Then $\mathcal F=\mathcal F_0+2\theta$ where $\mathcal F_0=\coth(h)/N$, and $\mathcal F\le\coth B$ by (B4). The branch is unique and covers every full-degree polynomial with all inequalities except the first closed. Here are the continuation details.

A limit at full degree still has simple critical points, so a local coordinate chart continues the branch at an open first height. A closed limit is $P_N$ and can only be the backward end. More explicitly, on any compact subinterval where the degree stays full, the ordered simple roots vary smoothly. If a finite parameter endpoint has even one full-degree subsequential limit, local existence and uniqueness on a common neighborhood continue the flow through that limit, unless the first constraint closes on backward continuation. For degree loss to $r<N$, the first $r-1$ derivative roots stay finite and all others escape to the left, by the factorization of $P'$. The first escaping critical value diverges in modulus. Indeed on $[-1/(2t_r),-1/(4t_r)]$ the last $N-r$ factors in (B3) are at least $1/2$ while each earlier factor has magnitude at least a constant times $1/t_r$. The integral of $|P'|$ diverges on this segment, part of the monotone interval joining $c_r$ to the previous critical point or zero. The value at that previous endpoint stays bounded. Thus only $r=1$ is possible. This cannot happen going backward, because the first signed height decreases in that direction. Forward, the increasing height and the bounded range of $\mathcal F$ force termination at degree one. Compactness and local uniqueness then give one branch from the homogeneous polynomial to the degree-one limit, with $t_1\to0$ at the latter end.

## B4. A single change of optimizer

We adapt the node comparison and Chebyshev sum used for a different objective in [9, p. 12, Theorem 6]. There the optimized quantity is a standardized passage cumulant. Here the sign test comes from (B6). Differentiate the roots of $P'$ in (B5), or use (B3) and partial fractions. Along this branch,

$$
\dot t_j=\frac{t_j}{t_j-t_1}\quad(j>1),\qquad
\dot t_1=-2+D_1,\qquad
D_1=\sum_{j>1}\frac{t_j}{t_1-t_j}.
\tag{B7}
$$

The second formula also follows from $\dot T_1=-2$. Put $Y=t_1-\mathcal F$. The derivative of the objective is $-6Y$ and $\dot Y=D_1-4$. Whenever $D_1\ge2$, $t_1$ is nondecreasing at that point and all other nodes are strictly decreasing. Hence $\dot D_1<0$ there. In particular $D_1$ cannot cross either 2 or 4 upwards.

At the homogeneous end, put $C=\cosh h$, $c=\cos(\pi/N)$. The initial nodes are $\sinh h/[N(C-\cos(j\pi/N))]$. Thus

$$
Y_0=\frac{Cc-1}{N\sinh h\,(C-c)},\qquad
D_1(0)=\frac{3c(C-c)}{2(1-c^2)}.
$$

For the second identity take the sum of reciprocal separations at the first root $c$ of $R(y)=\mathsf T_N'(y)$. The sum is $R''(c)/(2R'(c))=3c/[2(1-c^2)]$, by differentiating the Chebyshev equation $(1-y^2)\mathsf T_N''-y\mathsf T_N'+N^2\mathsf T_N=0$.

If $Cc\le1$, then $Y_0\le0$ and $D_1(0)\le3/2$. Thus $D_1$ stays below two, $Y$ strictly decreases and the minimum is at the homogeneous end. If $Cc>1$, then $Y_0>0$. The derivative $\dot Y$ is either negative throughout the interior or changes once from positive to negative, since $D_1$ is strictly decreasing whenever it is at least four. At the far end $Y\to-\coth B<0$. There is exactly one zero. It gives the minimum by (B6). This proves (B1) and the following implicit prescription when $A>A_c(N)$,

$$
\boxed{\quad t_1=\mathcal F,\quad
P(c_i)=(-1)^i\ (2\le i\le N-1),\quad
P(c_1)<-1,\quad
s_N(A)=1-3T_1 t_1-2T_2.\quad}
\tag{B8}
$$

The normalization and ordered negative critical points of (B3) are part of this prescription. Uniqueness concerns the polynomial. There can be more than one set of rates producing it.

## B5. The threshold over all sizes

For $q=\pi/N$ one has $\operatorname{arcosh}(\sec q)=\int_0^q \sec v\,dv>q$. Consequently $A_c(N)>2\pi$ at every finite size, so all currents under consideration have $S>0$ if $A\le2\pi$.

For the converse it is essential to show that the drop exceeds $1/N^2$. A change of optimizer alone does not establish this. Fix $B>\pi$. The expression in B4 gives

$$
Y_0\ \longrightarrow\ \frac{B^2-\pi^2}{B(B^2+\pi^2)}>0.
$$

By (B7), $\dot Y\ge-4$. For each sufficiently large $N$, the branch therefore extends at least to $\theta=Y_0/4$ since its terminal $Y$ is negative. Integrating (B6) up to that point gives

$$
s_N(A)\le \frac{1}{N^2}
-6\int_0^{Y_0/4}(Y_0-4\theta)\,d\theta
=\frac{1}{N^2}-\frac34Y_0^2<0
\tag{B9}
$$

for all sufficiently large $N$. This proves (B2). The $2\pi$ statement allows the size to vary. At a prescribed finite size the condition $A>2\pi$ alone does not suffice.

## B6. Reconstructing examples

[branch.py](branch.py) initializes near the root of (B8) by integrating (B7) with $\mathcal F$ as independent variable. It solves the remaining critical-height equations with decimal Newton iterations, enforcing $t_1=(\coth B-\sum_{j>1}t_j)/2$. The Jacobian uses the integrals of derivatives of the product (B3). The shifted evaluation point contributes zero since $P'(c_i)=0$. The inverse construction of B1 and the realization lemma then return physical rates. The original tilted generator provides a check independent of the optimality equation.

The [70 examples](data/fixed_affinity.csv) include $N=3,4,5,6,7,8,10$. Each pair of rate columns lists the edges in increasing order starting at zero. For a seven-state ring the minimum is approximately $0.00050403$ at $A=20$ and $-0.00132334$ at $A=30$. The [40-state decimal example](data/witness40.csv) targets $A=7$ and gives $S\simeq-0.0005506424$. It is evaluated with 160 decimal digits before rounding. The code rechecks the sign on the rounded rates using exact rational arithmetic. The finite decimal rates have a rational product ratio, so their affinity is only approximately seven. These reconstructions illustrate the theorem. The floating-point continuation is an initializer and supplies no proof of globality.

### A witness at exactly seven

Keep all rounded rates except the first and prescribe $f_0=e^7 V/\prod_{i=1}^{39} f_i$. Then $U/V=e^7$ exactly. The following certificate uses rational endpoints. With $a_j=7^j/j!$ put

$$
L=\sum_{j=0}^{100}a_j,\qquad L<e^7<L+\frac{a_{101}}{1-7/102}.
$$

The geometric majorant follows from the successive term ratios. In integer time units obtained by multiplying all rates by $10^{24}$, each coefficient $d_j$ of $\det(sI-Q)$ is affine in the new first rate by linearity in row zero. Evaluate at zero and one by Newton sums of $\mathrm{tr}(Q^k)$, then take the smaller and larger of the two values at the interval endpoints. Use positive interval denominators in the following order,

$$
J=\frac{U-V}{d_1},\qquad C_2=\frac{U+V-2d_2J^2}{d_1},
\qquad S=1-6\frac{d_2 C_2+d_3 J^2}{d_1}.
$$

[The rational calculation](independent.py) checks positivity before division and gives $-551/10^6<S<-550/10^6$. The relative adjustment of $f_0$ is below $10^{-22}$. [Exact data](data/exact_witnesses.json) contain the fractions for the two uncorrected examples, and outward rational bounds for the corrected one. The corrected example establishes existence at that affinity without a claim of exact optimality.

### Source for the spectral method

9. [*Yioráen II*, second edition, 22 December 2026](https://doi.org/10.5281/zenodo.25540628), record 25540628. [Public page with searchable manuscript](https://maciejnowicki-hyperintelligence-eve.com/paper/25540628-yioraen-ii-sharp-bounds-for-entropy-first-passage-times-in-markov-rings-the-wample/). The public page credits Maciej Nowicki and Artificial Hyperintelligence Eve. This is a public manuscript. We have not verified independent peer review. The exposition above adapts its polynomial and conditional methods to a current-ratio objective.
