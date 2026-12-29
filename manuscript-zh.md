# 双向马尔可夫环上电流三阶累积量的锐界

**研究稿 · 2026 年 12 月 29 日 · 未经同行评议**

本稿借助人工智能完成研究和复核。文献检索有范围限制，本文不主张首创。

### 摘要

考察有 $N\ge3$ 个状态、任意正近邻速率的连续时间马尔可夫环。以整圈为单位，记长期电流的第 $j$ 阶累积量率为 $C_j$。本文证明比值 $S=C_3/C_1$ 在非零驱动下的锐下确界为 $g_N=-(N^2-8N+8)/[16(N-1)^2]$，并刻画不可逆边界上的全部等号情形。负值至少需要七态，七态已经足够。固定亲和力时，齐次最优在 $2N\operatorname{arcosh}(\sec(\pi/N))$ 处结束。允许状态数变化时，出现负值的严格门槛为 $A>2\pi$。我们还给出三态显式解及固定状态数时强驱动修正项的精确系数。证明结合方差界、有限样本偏度不等式及环上缺边的约束。多项式符号由整数证书保证。亲和力部分采用文献 [9] 的临界值变分方法。

## 1. 问题和结论

一个分子马达在走完一圈前可能多次退步。反向跳跃能否使三阶电流累积量比同样状态数的单向环更负？这关系到能否从偏度推断隐藏的状态数。

最直接的基准是 Ptaszyński [1，第 III E 节，式 (21)、(76)]。该文选取一条特殊边并优化单向速率族，得到候选下端点。其双向实验覆盖 $N\le6$。候选公式及其变号点已有出处。文献 [2] 给出单向情形的公开证明。方差界 [3] 限制二阶导数，但当二阶导数不同时，生成函数的点态比较不能直接推出三阶导数的大小关系。

状态按模 $N$ 编号。边 $i$ 的正向速率 $f_i$ 对应 $i\to i+1$，逆向速率 $w_i$ 对应 $i+1\to i$。除专门说明的边界外，所有速率均有限且严格为正。按平均流的方向定向，定义

$$
U=\prod_i f_i,\qquad V=\prod_i w_i,\qquad
A=\log(U/V)=2B>0.
$$

令 $X_t$ 为任一固定边上的净正向穿越数。更换计数边只相差一个有界的状态函数，长期生成函数相同。定义

$$
\lambda(k)=\lim_{t\to\infty}t^{-1}\log\mathbb E e^{k X_t},
\qquad C_j=\lambda^{(j)}(0),\qquad S=C_3/C_1.
$$

反向定向使两个奇阶累积量同时变号。改变时间单位不影响 $S$，但若把计数乘以 $c$，则该比值乘以 $c^2$。这里的“偏度”专指这个归一化三阶累积量，区别于标准化三阶中心矩。平衡时 $C_1=0$，比值没有定义。模型不包含旁路、平行通道、多环或时变速率。

**定理 1（状态数界）** 在上述条件下，

$$
\boxed{\quad g_N=-\frac{N^2-8N+8}{16(N-1)^2}< S < 1.\quad} \tag{1}
$$

固定 $N$ 而允许驱动变化时，两个端点分别是下确界和上确界。固定任意正亲和力时上确界仍为 1。遍历所有有限状态数的下确界为 $-1/16$。存在 $S<0$ 的速率当且仅当 $N\ge7$。

以 $s_N(A)$ 表示指定状态数和亲和力下的下确界。

**定理 2（三态）** 若 $0<A\le6\operatorname{arcosh}2$，则 $s_3(A)=1/9$。更高驱动下，非齐次正速率达到更小的最小值，具体见式 (12)。固定 Fano 因子时也能得到完整下边界。

**定理 3（强驱动）** 对每个固定的 $m=N-1\ge2$，

$$
\boxed{\quad s_N(A)=g_N+
\frac{3(m-1)^{1-2/m}}{4m^2}\,e^{-A/m}
+o(e^{-A/m})\qquad(A\to\infty).\quad} \tag{2}
$$

**定理 4（驱动门槛）** 附录 B 证明，当 $0<A\le A_c(N)=2N\operatorname{arcosh}(\sec(\pi/N))$ 时，最小值为 $1/N^2$。超过此点后，唯一的归一化最优多项式给出严格更小的值。允许状态数变化时，存在负值当且仅当 $A>2\pi$。两个必要条件分别是锐的，但合起来未必充分。例如 $N=7$ 且 $2\pi<A\le A_c(7)$ 时仍有 $S\ge1/49$。

![状态数下界与三态转变](figures.svg)

**图 1** 左图为不同状态数的下确界，变号发生在六态与七态之间。右图为三态最小值随亲和力的变化，空心圆为从重建速率独立计算的结果。右图纵轴从非零值起，以便看清微小差异。

## 2. 电流的谱表示

取行生成矩阵 $Q$。在 $Q(k)$ 中把所计边的正、逆向非对角元分别乘 $e^k,e^{-k}$，对角元不变。指数矩的演化由此矩阵生成。不可约性和 Perron–Frobenius 定理保证零点附近主特征值简单且解析，它就是 $\lambda(k)$。下面采用特征多项式方法 [4]。

定义实对称矩阵 $H$，对角元为 $f_i+w_{i-1}$，边元为 $-h_i=-\sqrt{f_iw_i}$，其他位置为零。于是

$$
y^\top H y=\sum_i(\sqrt{f_i}y_i-\sqrt{w_i}y_{i+1})^2.
$$

若非零向量使各平方同时为零，则 $U=V$，矛盾。因此 $H$ 正定。展开行列式时，互不相交的邻边对换给出的乘积相同，仅两个有向整环不同。三角形也满足

$$
\det(sI-Q(k))=\det(sI+H)+2\sqrt{UV}-Ue^k-Ve^{-k}.
\tag{3}
$$

令 $s=k=0$ 得 $\det H=2\sqrt{UV}(\cosh B-1)$。类似的对称倾斜见 Petkov [5]，该文及 [6] 研究到达给定阈值所需的随机时间。本文在固定时间统计净圈数。

设 $\lambda_i(H)$ 为特征值，$\tau=\mathrm{tr}(H^{-1})$，令

$$
\xi_i=\frac{1}{\tau\lambda_i(H)},\quad
p=\sum_i\xi_i^2,\quad q=\sum_i\xi_i^3,\quad
r=\operatorname{sech}B,\quad T=\tanh B,\quad
u=\frac{1-r}{1+r}=\tanh^2(B/2).
$$

各 $\xi_i>0$ 且和为一。将 $s=\lambda(k)$ 代入式 (3) 再除以 $\det H$，得到

$$
\prod_i (1+\tau\xi_i\lambda(k))
=\frac{\cosh(B+k)-1}{\cosh B-1}.
$$

左侧关于 $\tau\lambda$ 的前三阶导数在零处依次为 $1,1-p,1-3p+2q$。记 $v=(1-p)/(1-r)$，$c_3=(1-3p+2q)/(1-r)^2$，逐次求导得

$$
\tau C_1=\frac{T}{1-r},\qquad
\mathcal F=\frac{C_2}{C_1}=\frac{1-T^2v}{T},\qquad
S=1-3v+T^2(3v^2-c_3).
\tag{4}
$$

初等对称函数给出 $v>0,c_3\ge0$。下一节的方差界保证 $1-T^2v=(1+r)p-r>0$，所以 $S=1-3v(1-T^2v)-T^2c_3<1$。

## 3. 谱的两个约束

### 3.1 方差与允许区间

记平稳分布为 $\pi_i$，由守恒有每边的 $J=\pi_i f_i-\pi_{i+1}w_i=C_1>0$。定义 $\alpha_i=\log(\pi_i f_i/(\pi_{i+1}w_i))$，这些正数之和为 $2B$。记所计电流在各态的瞬时漂移为 $b^{\mathrm{loc}}$。因右侧平稳均值为零，泊松方程 $Q\phi=J\mathbf{1}-b^{\mathrm{loc}}$ 有解。

从平稳分布出发，给电流加上终态和初态的 $\phi$ 之差并减去 $Jt$ 后得到鞅。若计边零，则校正后正向跳跃量 $d_i=\mathbf{1}_{i=0}+\phi_{i+1}-\phi_i$，其和为一。校正有界，鞅方差按时间线性增长，故由 Cauchy–Schwarz 不等式，校正不改变方差率。计算期望二次变差并应用同一不等式及正半轴上 $\tanh$ 的凹性，得到 [3] 的环形界

$$
\mathcal F=\sum_i\coth(\alpha_i/2)d_i^2
\ \ge\ \frac{1}{\sum_i\tanh(\alpha_i/2)}
\ \ge\ \frac{1}{N\tanh(B/N)}.
\tag{5}
$$

齐次速率达到等号。反过来，等号要求所有 $\alpha_i$ 相等且 $d_i=1/N$。同向的单向平稳流因而在每条边相同。校正后的各态漂移为 $(f_i-w_{i-1})/N=J/(N\pi_i)$，又必须为 $J$，故 $\pi_i=1/N$，两方向上的速率分别齐次。

引入参数

$$
x=1/N,\quad a=\frac{1-2x}{1-x}=\frac{N-2}{N-1},\quad
b=2-a=\frac1{1-x},\quad p=x+(1-x)z^2.
$$

于是 $1/2\le a<1$，$0\le z<1$。将式 (4) 代入式 (5) 得

$$
z\ge z_0(u),\qquad
z_0(u)^2=\frac{r+[T x\coth(Bx)-x]/(1-x)}{1+r}.
\tag{6}
$$

齐次速率给出 $z_0$，它在 $0<u<1$ 上连续且为正。当 $u$ 从零趋向一时，两端极限分别为 1 和 0。

### 3.2 有限样本的矩不等式

固定 $p$，定义

$$
M=x+(1-x)z,\qquad L=x(1-z),\qquad
q_* = M^3+(N-1)L^3.
$$

有限样本偏度界 [7] 说明 $q\le q_*$。这里直接计算余项。对任一分量 $y$，由 $p\ge y^2+(1-y)^2/(N-1)$ 得 $y\le M$。向量 $(M,L,\ldots,L)$ 的和与平方和同原向量相同。展开三次多项式后相减即得

$$
\Delta=q_*-q=\sum_i(M-\xi_i)(\xi_i-L)^2\ge0.
\tag{7}
$$

若 $z>0$，等号要求恰有一个分量为 $M$，其他均为 $L$。有零分量的极限也满足此论证。再定义

$$
E(z)=\frac{a^4}{16}-\frac a2+\frac{3b}{2}z^2,\quad
F(z)=\left(z-\frac a2\right)^2
\left(3z^2+az+\frac{a^2}{4}\right),\quad
G(u,z)=F(z)-(1-u)E(z).
$$

利用 $1-3p+2q_*=(1-x)(1-2x)(1-z)^2(1+2z)$ 及 $F=3z^4-2az^3+a^4/16$ 化简式 (4)，得到恒等式

$$
\boxed{\quad S=g_N+\frac{G(u,z)}{u b^2}+\frac{2\Delta}{u}.\quad}
\tag{8}
$$

若放弃式 (6) 的约束，$G$ 可能为负。

## 4. 状态数界的证明

**比较引理** 当 $0<u<1$ 且 $z_0(u)\le z\le1$ 时，$G(u,z)>0$。

先取齐次边界 $z=z_0(u)$。由式 (6) 得 $1-z_0^2=2(1+x)u/3+O(u^2)$，故

$$
\lim_{u\downarrow0}\frac{G(u,z_0(u))}{u}
=b^2(x^2-g_N)=\frac{a^4}{16}>0.
$$

若存在第一个零点，沿边界的导数应非正。置 $P=3bz^2-a$。对 $2\sqrt u\,x\coth(Bx)=2(1-x)z^2-(1-2x)+u$ 求导，用 $(x\coth(Bx))'=x^2-(x\coth(Bx))^2$ 和 $du/dB=\sqrt u(1-u)$ 得

$$
4zu(1-u)b\,\frac{dz}{du}
=(1-z^2)(2z^2-a)-uP
=(1-u)P-2z^2(z^2+2-2a).
\tag{9}
$$

零点处 $F=(1-u)E$。由于 $F\ge0$ 且其唯一零点满足 $E(a/2)=-ab^3/16<0$，必有 $E>0$。又有

$$
E-F=\frac{1-z}{2}\left[6z^2(1+z)-a(1+z+4z^2)\right]=uE>0.
$$

故 $a<R(z)=6z^2(1+z)/(1+z+4z^2)$。该函数在正半轴递增且 $R(1/3)=1/2$，所以 $z>1/3$。再由

$$
\frac{24z-3}{10}-R(z)
=\frac{3(3z-1)(2z-1)^2}{10(1+z+4z^2)}
$$

得 $z>(10a+3)/24$。将沿齐次边界的全导数乘以正数 $4u(1-u)bE^2$，再代入式 (9) 与零点条件，得到

$$
\begin{aligned}
D(a,z)={}&4b(E-F)FE\\
 &+\left[6z(2z-a)E-3bF\right]
 \left[FP-2z^2(z^2+2-2a)E\right].
\end{aligned}
\tag{10}
$$

附录 A 用有限个整数证明 $D>0$，这与第一个零点的导数符号矛盾。一般情形若 $E\le0$，由 $F\ge0$ 和 $E(a/2)<0$ 可知严格为正。若 $E>0,z<1$，则由 $z_0(0)=1$ 及连续性，存在 $0<u'\le u$ 使 $z_0(u')=z$。固定该 $z$ 时 $G$ 随 $u$ 递增。最后 $G(u,1)=uE(1)>0$。引理得证。

**锐性** 式 (7)、(8) 和引理给出严格下界。令逆向速率趋于零，此时 $u\to1$，$\xi_i$ 与 $1/f_i$ 成比例。取 $m=N-1$，$f=(1,m,\ldots,m)$，则 $\xi=(1/2,1/(2m),\ldots)$，$z=a/2,\Delta=0$。所以 $g_N$ 可逼近。$g_N=(-1+6/m-1/m^2)/16$ 严格递减至 $-1/16$，而 $g_6=1/100$，$g_7=-1/576$。七态取 $f=(1,6,6,6,6,6,6)$ 和每个 $w_i=10^{-3}$，精确计算给出 $S\simeq-0.00172163442340$。

把 $\det(sI+H)$ 中 $s^j$ 的系数记为 $d_j$。直接微分式 (3) 得 $C_1=(U-V)/d_1$，$C_2=(U+V-2d_2 C_1^2)/d_1$ 及

$$
S=1-\frac{6d_2 C_2}{d_1}-\frac{6d_3 C_1^2}{d_1}.
$$

固定 $A$，把同一个状态的两个出发速率同时乘以 $\varepsilon>0$。当其趋于零，唯一闭类为该状态，故零特征值简单，$d_1$ 有正极限。此时 $U,V=O(\varepsilon)$，所以 $C_1,C_2\to0$，上式给出 $S\to1$。

**平衡极限** 趋于一组固定的正平衡速率时，$d_1>0$ 仍成立。此时 $C_2=2U/d_1$，四阶导数给出 $C_4/C_2=1-6d_2 C_2/d_1$，恰为比值的连续延拓。即使速率同时退化，式 (4)、(5) 给出 $0<v\le(1-Tx\coth(Bx))/T^2=(1-x^2)/3+O(B^2)$。由 $q\le p^{3/2}$ 得 $1-3p+2q\le(1-\sqrt p)^2(1+2\sqrt p)\le3(1-p)^2$，故 $c_3$ 有界，$\liminf_{A\downarrow0}S\ge1/N^2$。齐次极限取等号。

## 5. 固定亲和力和三态问题

式 (4) 表明测得 Fano 因子就确定了 $z$。此时可在式 (8) 中略去非负的 $\Delta$ 项。若未测定 Fano 因子，则在式 (6) 的区间上最小化。由

$$
G_z=3z[4z^2-2az-b(1-u)],
\qquad z_*=\frac{a+\sqrt{a^2+4b(1-u)}}4,
\tag{11}
$$

得到松弛下界

$$
s_N(A)\ \ge\ \mathcal L_N(A)
:=g_N+\frac{G(u,\max\{z_0(u),z_*\})}{ub^2}.
\tag{12}
$$

引理保证右侧严格大于 $g_N$。接下来判断松弛谱能否由实际速率实现。

**实现引理** 设正定实对称矩阵 $H$ 只有邻边上的非对角元非零，且均为负，记为 $-h_i$。它来自亲和力 $2B$ 的正速率环当且仅当

$$
\det H=2(\cosh B-1)\prod_i h_i.
\tag{13}
$$

必要性已由式 (3) 证明。构造矩阵 $K(\theta)$，取 $-H$ 的对角元和正逆向元 $h_i e^{\pm\theta/N}$。于是 $\det(-K(\theta))=\det H-2(\cosh\theta-1)\prod h_i$。加上充分大的标量单位矩阵后用 Perron–Frobenius 定理，知最大实部对应一个连续的实特征值。它在零处为负，在 $B$ 之前不能为零，且在 $B$ 处行列式消失，故此时最大实部恰为零。取相应的正右特征向量 $v$，作对角相似变换得行生成矩阵，其速率为

$$
f_i=h_i e^{B/N}v_{i+1}/v_i,\qquad
w_i=h_i e^{-B/N}v_i/v_{i+1}.
$$

它们满足所需的对角元与乘积条件。

**定理 2 的证明** 三态时 $a=1/2$。置 $C=\cosh(B/3)$，齐次谱正比于 $(2C-2,2C+1,2C+1)$，故 $z_0=1/(2C-1)$。给定 $z\in[z_0,1)$，令

$$
\ell=\frac{1-z}{1+2z},\qquad \beta=1-\ell,\qquad
H=I-\beta vv^\top,\quad \|v\|_2=1,\quad v_i>0.
$$

归一化逆谱恰为 $(M,L,L)$。三角形中任意两点相邻，式 (13) 化为

$$
v_0^2v_1^2v_2^2=\frac{\ell}{2(\cosh B-1)\beta^3}.
\tag{14}
$$

右侧在 $z_0$ 处等于 $1/27$，随后递减至零。取 $(v_0^2,v_1^2,v_2^2)=(y,y,1-2y)$，$0<y\le1/3$，便可实现全部这些值。再由

$$
4z_0^2-z_0-\tfrac32(1-u)
=z_0^2\frac{(2-C)(2C+1)}{C+1}.
$$

知 $C\le2$ 时最优点为 $z_0$，$C>2$ 时移至 $z_*$。齐次环的净步数是两个独立泊松计数之差，除以 $N$ 与净圈数只差有界量，所以 $S=1/N^2$。转变发生于 $6\operatorname{arcosh}2$。

对 $N\ge4$，有限正亲和力下式 (12) 严格低于实际下确界。否则取逼近序列，$z$ 必趋于区间内唯一的最小点且 $\Delta\to0$。由紧性和式 (7)，逆谱趋于 $(M,L,\ldots,L)$ 且 $L>0$。将最大特征值缩放为一并取收敛子列，极限必为 $I-\beta vv^\top$，其中 $0<\beta<1$。其行列式为正，由式 (13) 每条边都保持非零，迫使 $v$ 的所有分量非零，与环存在缺边矛盾。

## 6. 强驱动修正项

三态时 $z_*=a/2+O(1-u)$。由于 $F$ 在此极限有二重零点、$E(a/2)=-ab^3/16$ 且 $1-u\sim4e^{-A/2}$，首项为 $ab e^{-A/2}/4=3e^{-A/2}/16$，与式 (2) 一致。

以下固定 $m=N-1\ge3$，置 $\rho=1/m,d=1-\rho$。任取 $A\to\infty,S\to g_N$ 的序列。由式 (8) 和比较引理，$G,\Delta\to0$，故 $z\to a/2$，归一化逆谱趋于 $(1/2,1/(2m),\ldots)$。把最大的 $m$ 个特征值的均值缩放为一，写成

$$
H=I-d'vv^\top+R,\qquad
d'\to d,\quad v^\top v=1,\quad Rv=0,\quad
\mathrm{tr}R=0,\quad \epsilon=\|R\|_{\mathrm{F}}\to0.
\tag{15}
$$

这里 $1-d'$ 为最小特征值，$v$ 为其正单位特征向量，其余快特征值为 $1+\eta_i$，满足 $\sum\eta_i=0,\sum\eta_i^2=\epsilon^2$，下标 F 表示 Frobenius 范数。

### 6.1 谱的离散程度

设 $\xi_1$ 最大，$\bar\xi=(1-\xi_1)/m$，$\sigma^2=\sum_{j>1}(\xi_j-\bar\xi)^2$。展开 $(1+\eta_i)^{-1}$ 并用 $\tau\to2m$ 得 $\sigma^2=(1+o(1))\epsilon^2/(4m^2)$。由 $M^2+(1-M)^2/m=p=\xi_1^2+(1-\xi_1)^2/m+\sigma^2$ 得

$$
M-\xi_1=\frac{\sigma^2}{M+\xi_1-L-\bar\xi}.
$$

将快分量三次方在 $\bar\xi$ 附近展开得

$$
\begin{aligned}
\Delta
&=M^3+mL^3-\xi_1^3-m\bar\xi^3-3\bar\xi\sigma^2+O(\sigma^3)\\
&=\left(\tfrac32(M-L)+o(1)\right)\sigma^2
 =\left(\tfrac{3d}{4}+o(1)\right)\sigma^2 .
\end{aligned}
$$

因为 $G>0$，有

$$
S-g_N\ge \frac{2\Delta}{u}
=\left(\frac{3d}{8m^2}+o(1)\right)\epsilon^2.
\tag{16}
$$

### 6.2 缺边导致的乘积约束

下面证明

$$
\prod_i h_i\le d\left(\frac{\epsilon^2}{2m}\right)^{m/2}
+o(\epsilon^m).
\tag{17}
$$

只须沿 $v$ 收敛的子列证明。任意不相邻的两点满足 $d'v_iv_j=R_{ij}$，故极限向量的非零支集两两相邻。四态及更大的环只允许单个顶点或一条边。有限矩阵的 $\epsilon>0$，否则非零边与缺边无法共存。

**支集为单点** 将其编号为零。$v_0\to1$，除 $0,1,N-1$ 外其他分量均为 $O(\epsilon)$。因 $1,N-1$ 不相邻，且 $h_i=d'v_iv_{i+1}-R_{i,i+1}$，有

$$
h_0h_{N-1}=d R_{1,N-1}+o(\epsilon),\qquad
h_i=-R_{i,i+1}+o(\epsilon)\quad(1\le i\le N-2).
$$

第一式的主项为 $(d')^2v_0^2v_1v_{N-1}$。两个邻点分量均趋于零，故交叉项为 $o(\epsilon)$。右侧的 $m$ 个不同非对角元的平方和至多 $\epsilon^2/2$，对其平方使用算术–几何平均不等式得到式 (17)。

**支集为一条边** 将端点记为 $0,1$，极限分量为 $p_0,p_1>0$。其余点均与至少一个端点不相邻，分量为 $O(\epsilon)$。以 $e_i$ 为标准基，令 $w=-p_1e_0+p_0e_1$。由于 $w^\top v=o(1)$，结合缺边得

$$
h_0=d p_0p_1+o(1),\quad
w^\top R e_2=-p_0 h_1+o(\epsilon),\quad
w^\top R e_{N-1}=p_1 h_{N-1}+o(\epsilon).
$$

其余 $2\le i\le N-2$ 满足 $h_i=-R_{i,i+1}+O(\epsilon^2)$。在含 $w,e_2,\ldots,e_{N-1}$ 的正交归一基下，仍有 $m$ 个不同的非对角元。乘积中的 $p_0,p_1$ 抵消，按同样方法得证。四态时 $e_2,e_{N-1}$ 仍不同。

由式 (13) 和 $\det H\to\rho$，边乘积渐近为 $\rho e^{-A/2}$。联立式 (16)、(17) 得

$$
\epsilon^2\ge(2m+o(1))(m-1)^{-2/m} e^{-A/m},
\qquad
\liminf e^{A/m}(S-g_N)\ge\frac{3(m-1)^{1-2/m}}{4m^2}.
\tag{18}
$$

凡缩放后差值有界的序列均满足 $S\to g_N$，故这一论证适用于足够精确的下确界逼近序列。

### 6.3 达到首项的构造

取 $v_*=(e_0+e_1)/\sqrt2$，保持 $H_0=I-dv_*v_*^\top$ 的对角元不变，将 $H_\delta$ 的边模设为

$$
h_0=d/2,\quad h_1=h_{N-1}=\sqrt2\,\delta,\qquad
h_i=\delta\quad(2\le i\le N-2).
\tag{19}
$$

当 $\delta>0$ 充分小时矩阵正定，边乘积为 $d\delta^m$。用式 (13) 确定 $A$。行列式与边乘积之比连续并趋于无穷，故覆盖所有充分大的 $A$，且

$$
\delta^2\sim(m-1)^{-2/m}e^{-A/m}.
$$

把 $(H_\delta-H_0)/\delta$ 压缩到 $v_*^\perp$。取基 $(e_1-e_0)/\sqrt2,e_2,\ldots,e_{N-1}$，压缩矩阵的对角元为零，恰有 $m$ 对模为一的非对角元，故迹为零且 Frobenius 范数平方为 $2m$。在接近一的特征值方程中消去分离的慢坐标，只在快块引入 $O(\delta^2)$，所以快特征值的一阶修正即此压缩矩阵的特征值。慢特征值的一阶修正为零，因为 $v_*^\top(H_\delta-H_0)v_*=0$。

归一化只改变 $1+O(\delta^2)$ 的尺度。于是 $\epsilon^2=2m\delta^2+o(\delta^2)$，逆谱的前两个幂和均无一阶项，故 $z=a/2+O(\delta^2)$。当 $m>2$ 时，$G=O(\delta^4)+O(e^{-A/2})=o(\delta^2)$。把式 (16) 的渐近等式代回式 (8)，所得系数与式 (18) 一致。实现引理保证速率确实存在。定理 3 得证，该渐近式限于固定 $N$。

## 7. 不可逆边界的等号

允许 $f_i>0,w_i\ge0,V=0$。某条 $w_i=0$ 的边迫使二次型零向量的 $y_i=0$，沿前面的边递推知全为零，故正定性保留。式 (8) 在 $u=1$ 时成立，式 (4) 由 $0<p<1$ 给出 $S<1$。忽略整体速率缩放和循环重编号后，下端点的全部取等速率为

$$
f_0=t,\quad f_1=m/t,\quad f_i=m\ (i\ge2),\qquad
w_0=N-t-m/t,\quad w_i=0\ (i\ne0),\qquad 1\le t\le m.
\tag{20}
$$

由式 (7)、(8) 知取等谱可缩放为 $(1,m,\ldots,m)$，故 $H=mI-(m-1)vv^\top$。非零分量的支集两两相邻，且至少有一条边为零，因而即使三角形也至多保留一条非零边。标其为零号边，其余对角元为 $m$。二阶块的迹和行列式分别给出 $f_0+f_1+w_0=N$、$f_0f_1=m$。反之这两式给出所需的谱，$w_0\ge0$ 恰等价于 $1\le t\le m$。纯单向对应两个端点，旋转后都是单慢边。整个族的倾斜特征多项式为

$$
\det(sI-Q(k))=(s+1)(s+m)^m-m^m e^k.
$$

因此长期绕行累积量完全相同，尽管边上活动度和有限时间统计可能不同。相关的动力学等价问题见 [8]。

## 8. 复现和范围

原始右特征向量递推与行列式算法对 600 组双向、40 组不可逆取等及 10 组齐次样本作有理数核验。另有 2200 组条件不等式测试、96 组三态重建、70 组固定亲和力重建和 45 组强驱动构造。独立程序对所有步倾斜，求归一化左特征向量的导数，再将第 $j$ 阶累积量除以 $N^j$。两例负值均用三种算法精确核对。强驱动数值只验证构造，最优性依靠式 (17)。检验数据与命令见 README。本结论不覆盖四阶累积量和联合界，也不能区分测量误差、非马尔可夫性与隐藏状态等多种模型偏差。

## 附录 A　多项式证书

取非负变量 $s,t$ 并令

$$
V_s=2+2s,\qquad W_t=24(1+t),\qquad
a=\frac{1+2s}{V_s},\qquad z=\frac{10a+3+24t}{W_t}.
$$

恰好覆盖 $1/2\le a<1$ 和 $(10a+3)/24\le z<1$。构造

$$
\mathcal P(s,t)=4096\,V_s^{14} W_t^{12}D(a,z).
$$

式 (10) 中总次数至多 14，关于 $z$ 的次数至多 12。后两因子总次数至多 6 和 8，关于 $z$ 的次数至多 4 和 8。清分母后 $s,t$ 的次数分别至多 14 和 12，故可在整点网格 $\{0,\ldots,14\}\times\{0,\ldots,12\}$ 上用牛顿前向差分精确插值。

逐次整除 $W_t^4$ 后，$t^8$ 的 15 个系数全为零。下表列出每个 $t^j$ 对应的 15 个系数中的最小值除以 786432 后的结果。

| $j$ | 缩放后最小系数 |
|---:|---:|
| 0 | 59,753,056 |
| 1 | 10,615,055,616 |
| 2 | 145,071,708,672 |
| 3 | 419,214,292,992 |
| 4 | 1,696,778,772,480 |
| 5 | 6,204,386,377,728 |
| 6 | 7,940,901,961,728 |
| 7 | 1,985,225,490,432 |

全部 120 个系数均为正，且常数项为正。也可直接展开，对 $4096D$ 的每一个单项式 $c_{ij}a^iz^j$ 累加

$$
c_{ij}(1+2s)^i[10(1+2s)+(3+24t)V_s]^j
 V_s^{14-i-j}W_t^{12-j}
$$

再除以 $W_t^4$ 得相同结果。全表保存未经缩放的原始整数，符号判定不依赖浮点运算。

## 附录 B　固定亲和力下的最小值

令

$$
A_c(N)=2N\,\operatorname{arcosh}\!\left(\sec\frac{\pi}{N}\right).
\tag{B1}
$$

**定理 4** 当 $0<A\le A_c(N)$ 时，最小值恰为 $1/N^2$。当 $A>A_c(N)$ 时，最小值严格更小，由式 (B8) 唯一确定归一化多项式。给定 $A>0$，存在某个有限态双向环使 $S<0$ 的充要条件为

$$
\boxed{A>2\pi.}
\tag{B2}
$$

超过此门槛后，对每个充分大的有限状态数都存在这样的速率。齐次速率本身始终给出正值。

### 方法来源与观测量

B1 至 B3 采用公开稿 [9，第 4–9 页，命题 2、定理 3、引理 4] 的谱刻画、逆 Jacobi 构造、临界值变分和延拓方法。该稿研究首达时间。设从整数提升链上的固定起点到达前方一周期所用的时间为 $T_+$，按 $C_1=1$ 选取时间单位。局部反演 [6,10] 给出 $\mathcal F=\kappa_2$、$S=3\mathcal F^2-\kappa_3$，其中 $\kappa_j$ 是 $T_+$ 的累积量。因此给定方差时，最大化首达时间的三阶累积量已选出电流比值的条件最小点。B4 至 B5 需继续对方差进行优化。

为核对符号，在 $T_+\wedge t$ 停止由位移指数和周期正右特征向量构成的鞅，位移按圈计。两端特征向量值相同。小正 $k$ 时 $\lambda(k)>0$，且最近邻运动不能越过目标而不命中，所以停止鞅有界，未命中部分随时间趋于零，得到 $\mathbb E e^{-\lambda(k)T_+}=e^{-k}$。小负倾斜有 $\lambda(k)<0$，未命中意味着位移小于一圈，由指数矩估计知尾部指数衰减，可逐项展开。单位均值下 $-\log\mathbb E e^{-sT_+}=s-\kappa_2s^2/2+\kappa_3s^3/6+O(s^4)$，代入即得上述关系。

### B1　多项式坐标

由式 (3) 定义

$$
P(s)=1+\frac{\det(sI+H)}{2\prod_i h_i},\qquad
P(\lambda(k))=\cosh(B+k).
$$

于是 $P(0)=\cosh B$，$P'(0)=\sinh B$。$P-1,P+1$ 的全部根均为负实数，按重数计。前者来自 $H$，后者来自改变一条对称边的符号，这使行列式增加 $4\prod h_i$。二次型中一个平方改为和的平方，仍为正定。

允许次数 $1\le d\le N$，保留这两个水平集条件、归一化及正首项。所得集合紧，因为 $P(s)\mp1=(\cosh B\mp1)\prod_{j=1}^N(1+p_j^\pm s)$ 中参数非负，缺项补零，各自的和由斜率固定。两个分解可同时取收敛子列，正斜率又排除常数。次数至少二时，临界点 $0>c_1>\cdots>c_{d-1}$ 全部简单，且

$$
(-1)^i P(c_i)\ge1,\qquad
t_i=-1/c_i,\qquad
P'(s)=\sinh B\prod_{i=1}^{d-1}(1+t_i s).
\tag{B3}
$$

对两个水平集分别用带重数的 Rolle 交错性。重导数根必须同时是两个水平集的根，不可能。依次的极小和极大必须达到对应的外侧水平。反过来，沿各单调区间数根，切点计两次，即得两个水平集条件。下文称严格的不等式为“打开”。

**满次数实现** 设 $d=N$，记 $D_0=1/(2\,\mathrm{lc}(P))$，其中 $\mathrm{lc}$ 表示首项系数，$Q_0(s)=\prod_i(s-c_i)$。取正数 $u_i,v_i$ 满足

$$
u_i+v_i=-\frac{2D_0P(c_i)}{Q_0'(c_i)},\qquad
u_iv_i=\frac{D_0^2}{Q_0'(c_i)^2}.
$$

由式 (B3) 和 $Q_0'(c_i)$ 的符号，和为正且判别式非负。置 $g^2=\sum u_i$。在点 $c_i$ 上赋权 $u_i/g^2$，正交归一化 $1,s,\ldots,s^{N-2}$，要求首项系数为正。在该基下乘以 $s$ 得到实对称三对角矩阵 $J$。相邻元为正的首项系数之比，其余远离对角线的元因正交性为零。特征多项式为 $Q_0$。

令 $L_0$ 为相邻元的乘积，$\alpha_i,\beta_i$ 为对应单位特征向量首尾分量。常数基给出 $\alpha_i^2=u_i/g^2$，而 $(sI-J)^{-1}$ 的角元 $L_0/Q_0(s)$ 的留数给出 $\alpha_i\beta_i=L_0/Q_0'(c_i)$。取 $k=D_0/(gL_0)$ 则 $k^2\beta_i^2=v_i$。新增对角元为 $b_0$ 的顶点，以 $g,k$ 连接两端得到 $K$。由 Schur 补，

$$
\det(sI-K)=Q_0(s)\left[s-b_0-\sum_i\frac{u_i+v_i}{s-c_i}\right]-2D_0.
$$

令 $s-b_0$ 为 $2D_0P/Q_0$ 的多项式部分。比较留数得 $\det(sI-K)=2D_0(P(s)-1)$。因此 $H=-K$ 正定且边模乘积为 $D_0$，满足式 (13)。由实现引理得到正速率。仅满次数 $N\ge3$ 需要此构造。

### B2　下降方向和降次边界

令 $T_1=\sum_i t_i,T_2=\sum_{i<j}t_it_j$。在零处求导得

$$
\mathcal F=\coth B-T_1,\qquad S=1-3T_1\mathcal F-2T_2.
\tag{B4}
$$

固定次数和归一化后，临界值是局部坐标。系数 $s^2,\ldots,s^d$ 的微分在各 $c_i$ 处求值，对应 Vandermonde 矩阵各行乘 $c_i^2$，可逆。临界点移动不贡献一阶项。对节点 $i$ 取向量场

$$
\dot P(s)=-\frac{s^2P'(s)}{1+t_i s}.
\tag{B5}
$$

只有第 $i$ 个临界值改变，且其导数符号为 $(-1)^i$，所以带符号高度增加。闭合处允许正向，打开处允许双向。比较到三次项得 $\dot T_1=-2,\dot T_2=-3(T_1-t_i)$，所以

$$
\dot{\mathcal F}=2,\qquad \dot S=6(\mathcal F-t_i).
\tag{B6}
$$

若极小点存在 $j>1$ 的打开约束，则取第一方向减第 $j$ 方向，导数为 $6(t_j-t_1)<0$，由局部坐标可保持其他高度不动，矛盾。

一次情形 $S=1$，不如齐次环。若 $2\le d<N$，把第一方向加上 $s^2P'(s)$，等价于减去形式上的零节点方向。于是 $\dot{\mathcal F}=0,\dot S=-6t_1<0$。为实现它，把 $s^{d+1}$ 系数取为小正参数乘 $d\,\mathrm{lc}(P)$，按上述导数指定旧高度，用同一可逆微分解出二至 $d$ 次系数。多出的导数实根渐近于 $-d\,\mathrm{lc}(P)/[(d+1)\mathrm{lc}(P_{\mathrm{new}})]$，趋于负无穷。该处两主项合并给出符号 $(-1)^d$ 且模趋于无穷，故新方向可行。极小点必满次数且仅第一约束允许打开。

### B3　第一临界值分支

全部约束闭合时，

$$
P_N(s)=\mathsf T_N\left(\cosh h+\frac{\sinh h}{N}s\right),
\qquad h=B/N,\qquad \mathsf T_N(\cos\theta)=\cos(N\theta).
$$

这是因为 $(P^2-1)/(P')^2$ 中所有二重接触抵消，仅余 $(s-l)(s-r)/N^2$，其中 $l<r$ 为最外两根。在 $s>r$ 上从 $r$ 开始积分 $P'/\sqrt{P^2-1}$ 即得 Chebyshev 形式，零点处的值和斜率固定其参数。

由 $P_N$ 出发，沿第一向量场行进，以 $\theta$ 为参数，则 $\mathcal F=\mathcal F_0+2\theta$，其中 $\mathcal F_0=\coth(h)/N$，且 $\mathcal F\le\coth B$。满次数极限仍有简单临界点。若有限参数端点有满次数收敛子列，可在该极限的共同邻域内由局部存在唯一性延拓，除非反向行进时第一约束闭合，此时只能到达 $P_N$。

若极限降为 $r<N$ 次，由导数分解知前 $r-1$ 个导数根保持有限，其余逃向左侧。第一个逃逸临界值的模必趋于无穷。在区间 $[-1/(2t_r),-1/(4t_r)]$ 上，式 (B3) 的后 $N-r$ 个因子至少为 $1/2$，前面每个因子的模至少为某个正常数乘 $1/t_r$。该段属于第 $r$ 个临界点到其前一临界点或零的单调区间。$|P'|$ 的积分发散，而前一端点的值有界。故只有 $r=1$ 可能。反向时第一带符号高度下降，排除这一逃逸。正向时高度递增且参数区间有界，只能终止于一次极限。任一允许仅第一约束打开的满次数多项式反向均回到 $P_N$，故由唯一性得到一条完整分支，末端 $t_1\to0$。

### B4　唯一一次最优点转变

文献 [9，第 12 页，定理 6] 对标准化首达时间目标使用了节点比较和 Chebyshev 求和。这里改用式 (B6) 的电流目标。对式 (B5) 的导数根微分并用 $\dot T_1=-2$ 得

$$
\dot t_j=\frac{t_j}{t_j-t_1}\quad(j>1),\qquad
\dot t_1=-2+D_1,\qquad
D_1=\sum_{j>1}\frac{t_j}{t_1-t_j}.
\tag{B7}
$$

令 $Y=t_1-\mathcal F$，则 $\dot S=-6Y$，$\dot Y=D_1-4$。当 $D_1\ge2$ 时，$t_1$ 当下非减，其余节点严格下降，所以 $\dot D_1<0$。因而 $D_1$ 不可能向上越过 2 或 4。

齐次端取 $C=\cosh h,c=\cos(\pi/N)$。初始节点为 $\sinh h/[N(C-\cos(j\pi/N))]$，从而

$$
Y_0=\frac{Cc-1}{N\sinh h\,(C-c)},\qquad
D_1(0)=\frac{3c(C-c)}{2(1-c^2)}.
$$

第二式用到 $R=\mathsf T_N'$ 在第一根 $c$ 处的根间距倒数和 $R''(c)/(2R'(c))=3c/[2(1-c^2)]$，由微分 Chebyshev 方程 $(1-y^2)\mathsf T_N''-y\mathsf T_N'+N^2\mathsf T_N=0$ 可得。

若 $Cc\le1$，则 $Y_0\le0,D_1(0)\le3/2$，故 $D_1$ 始终小于二，$Y$ 严格递减，最优在齐次端。由式 (5) 的等号条件，达到这一多项式的速率齐次。若 $Cc>1$，则 $Y_0>0$。$\dot Y$ 在内部始终为负或只从正变负一次，而末端 $Y\to-\coth B<0$。于是恰有一个零点，由式 (B6) 得唯一最优多项式

$$
\boxed{\quad t_1=\mathcal F,\quad
P(c_i)=(-1)^i\ (2\le i\le N-1),\quad
P(c_1)<-1,\quad
s_N(A)=1-3T_1 t_1-2T_2.\quad}
\tag{B8}
$$

这里仍需满足归一化和式 (B3) 的节点排序条件。多项式唯一并不要求速率唯一。

### B5　允许状态数变化时的严格门槛

对 $q=\pi/N$，$\operatorname{arcosh}(\sec q)=\int_0^q\sec v\,dv>q$。所以每个有限状态数都有 $A_c(N)>2\pi$，当 $0<A\le2\pi$ 时必为正值。

反向还需证明下降幅度超过 $1/N^2$。固定 $B>\pi$，由 B4 节得

$$
Y_0\ \longrightarrow\ \frac{B^2-\pi^2}{B(B^2+\pi^2)}>0.
$$

由式 (B7) 有 $\dot Y\ge-4$。因末端 $Y<0$，对充分大的 $N$ 分支至少延伸到 $Y_0/4$。积分式 (B6) 得

$$
s_N(A)\le \frac{1}{N^2}
-6\int_0^{Y_0/4}(Y_0-4\theta)\,d\theta
=\frac{1}{N^2}-\frac34Y_0^2<0
\tag{B9}
$$

最后一个不等式对所有充分大的 $N$ 成立。故门槛严格，且量词为给定 $A$ 后允许选取有限状态数。

### B6　精确七单位亲和力的四十态例子

数值程序先用式 (B7) 延拓，再以十进制高精度牛顿法求解式 (B8)，用 B1 节的逆构造重建速率。固定亲和力表格保留有限位。四十态的 24 位小数速率本身具有有理数乘积比，所给亲和力仅近似 7。直接从原生成矩阵得到 $S\simeq-0.000550642397319384$。

保留其余速率，仅令 $f_0=e^7 V/\prod_{i=1}^{39}f_i$，则亲和力恰为 7。置 $a_j=7^j/j!$。由尾项比值的几何上界，

$$
L=\sum_{j=0}^{100}a_j,\qquad L<e^7<L+\frac{a_{101}}{1-7/102}.
$$

将速率统一乘 $10^{24}$。行列式对第零行线性，故 $\det(sI-Q)$ 的各系数 $d_j$ 是新 $f_0$ 的仿射函数。用 $\mathrm{tr}(Q^k)$ 的牛顿恒等式在自变量 0 和 1 处求值，再代入上述区间的两个端点并排序。按以下次序作有理区间运算，

$$
J=\frac{U-V}{d_1},\qquad C_2=\frac{U+V-2d_2J^2}{d_1},
\qquad S=1-6\frac{d_2 C_2+d_3 J^2}{d_1}.
$$

程序核验分母和 $C_2$ 的正性，给出 $-551/10^6<S<-550/10^6$，相对修正小于 $10^{-22}$。这证明恰好 $A=7$ 时存在负值，未声称该修正例精确达到最优。原始分数及修正后的有理外包区间见 [精确数据](data/exact_witnesses.json)。

## 参考文献

1. K. Ptaszyński, [Bounds on skewness and kurtosis of steady-state currents](https://doi.org/10.1103/PhysRevE.106.024119), *Phys. Rev. E* **106**, 024119 (2022). [Open text, Sec. III E and Appendix](https://arxiv.org/pdf/2204.08421).
2. trureturing, [The minimum skewness of a unidirectional unicyclic current](https://www.trureturing.org/research/ptaszynski-2022-unicyclic-skewness-minimum/), public proof record for the algebraic unidirectional problem, issue 22468. Accessed 29 December 2026.
3. P. Pietzonka, A. C. Barato and U. Seifert, [Affinity- and topology-dependent bound on current fluctuations](https://doi.org/10.1088/1751-8113/49/34/34LT01), *J. Phys. A* **49**, 34LT01 (2016).
4. Z. Koza, [General technique of calculating the drift velocity and diffusion coefficient in arbitrary periodic systems](https://doi.org/10.1088/0305-4470/32/44/303), *J. Phys. A* **32**, 7637 (1999).
5. S. Petkov, [A sharp lower bound for entropy first-passage skewness in a three-state Markov ring](https://hexagonmath.org/pdf/2611.00566v1), public manuscript, v1, dated 5 September 2026. Cited for methodological proximity.
6. T. Wampler and A. C. Barato, [Skewness and kurtosis in stochastic thermodynamics](https://doi.org/10.1088/1751-8121/ac3b0c), *J. Phys. A* **55**, 014002 (2022). [Open text](https://arxiv.org/abs/2110.14540).
7. N. J. Cox, [Speaking Stata: The limits of sample skewness and kurtosis](https://doi.org/10.1177/1536867X1001000311), *Stata Journal* **10** (2010). Review of the finite-sample bounds.
8. G. Verley, [Dynamical equivalence classes for Markov jump processes](https://doi.org/10.1088/1742-5468/ac4981), *J. Stat. Mech.* (2022) 023211. [Open text](https://arxiv.org/abs/2110.06684).
9. M. Nowicki and Artificial Hyperintelligence Eve, [*Yioráen II*, second edition](https://doi.org/10.5281/zenodo.25540628) (22 December 2026), public manuscript on passage-time bounds. [公开全文](https://maciejnowicki-hyperintelligence-eve.com/paper/25540628-yioraen-ii-sharp-bounds-for-entropy-first-passage-times-in-markov-rings-the-wample/)。方法归属及应用范围详见附录 B。
10. T. R. Gingrich and J. M. Horowitz, [Fundamental bounds on first passage time fluctuations for currents](https://doi.org/10.1103/PhysRevLett.119.170601), *Phys. Rev. Lett.* **119**, 170601 (2017).
