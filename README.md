# Ring current bounds · 双向环形网络电流偏度下界

[English paper (PDF)](manuscript.pdf) · [中文论文（PDF）](manuscript-zh.pdf) · [Proof audit / 复核报告](REVIEW.md) · [Exact witnesses](data/exact_witnesses.json)

This AI-assisted research draft concerns the net number of turns of a continuous-time Markov chain on a single nearest-neighbour ring. It has not been peer reviewed. The equations and reproducible checks are offered for scrutiny. No priority claim is made.

## Main result

For $N\ge3$ with finite positive forward and reverse rates, orient the ring so the affinity $A=\log(\prod_i f_i/\prod_i w_i)$ is positive. Let $C_j$ denote cumulants per unit time of net crossings of a single edge. In units of whole turns,

$$
-\frac{N^2-8N+8}{16(N-1)^2}< \frac{C_3}{C_1}<1.
$$

Both endpoints are sharp over all positive rates at that size. The first size permitting a negative value is seven. If size can vary, a negative value is possible exactly for $A>2\pi$. For a specified size these tests alone do not determine the sign. The transition away from a homogeneous optimum occurs at $2N\operatorname{arcosh}(\sec(\pi/N))$. See the paper for the three-state formula, the fixed-size high-affinity correction and the equality family when reverse edges can vanish.

![Size bound and three-state transition](figures.svg)

**中文摘要**　以整圈为计数单位，本文研究稳态电流的三阶与一阶累积量率之比。双向正速率下，两个端点均只能逼近。允许逆向边消失后，下端点可以取到。固定状态数的变号条件与允许状态数变化的亲和力门槛有不同的量词。平衡时比值无定义，连续延拓见第 4 节。首达时间的标准化偏度是另一个观测量。

## Reading guide

- [English main text and Appendix A](manuscript.md) give the size bound, triangle, strong driving and boundary equality. [Appendix B](affinity.md) proves the exact fixed-affinity results. Both are in the English PDF.
- [中文全文](manuscript-zh.md) 包含两个附录，式号与英文稿一致。[复核报告](REVIEW.md) 说明证明依赖、已知文献、边界条件及剩余风险。
- The direct benchmark is [Ptaszyński, Phys. Rev. E 106, 024119 (2022)](https://doi.org/10.1103/PhysRevE.106.024119), Sec. III E. The [unidirectional proof record](https://www.trureturing.org/research/ptaszynski-2022-unicyclic-skewness-minimum/) addresses forward rates. Appendix B adapts the conditional spectral method from [Yioráen II](https://doi.org/10.5281/zenodo.25540628). [Petkov](https://hexagonmath.org/pdf/2611.00566v1) considers an entropy first-passage statistic.

## Reproduce the results · 复现

Use a clean checkout with the supplied data. Run these commands from the project root. The core checks use only the standard library, tested with CPython 3.14.7. They do not write to the release files. Use LF line endings for the SHA-256 check.

~~~sh
python -B certificate.py
python -B verify.py
python -B audit.py
python -B branch.py
python -B branch.py --witness
python -B independent.py
python -B figure.py
python -B check_files.py
~~~

| Command file | What to expect |
|---|---|
| [certificate.py](certificate.py) | Exact interpolation and division, 120 positive coefficients and 15 zero coefficients at degree eight in the second variable |
| [verify.py](verify.py) | 600 rational bidirectional examples, 40 equality examples, 10 homogeneous cases, seven-state test, recovered triangle and strong-drive tables |
| [audit.py](audit.py) | Direct integer expansion of every coefficient and 2,200 conditional checks |
| [branch.py](branch.py) | 70 fixed-affinity reconstructions, or the 40-state reconstruction with the witness option |
| [independent.py](independent.py) | Exact left versus right eigenvector checks, 120 further cases, 24 transition probes, rational enclosures at exactly seven, and rounded table checks |
| [figure.py](figure.py) | Recreates the SVG in memory and checks all 96 triangle entries |
| [check_files.py](check_files.py) | Checks hashes of the published files against [SHA256SUMS](SHA256SUMS) |

The four original CSV tables are preserved. Decimal solvers use the fixed grids in the scripts. Their convergence and precision are not guaranteed outside these grids. A last-digit mismatch on another Python or math library version requires inspection. Optional exports refuse to replace existing output.

~~~sh
python -B verify.py --export new-tables
python -B branch.py new-fixed.csv
python -B branch.py --witness new-witness.csv
python -B figure.py new-figure.svg
~~~

For an optional symbolic audit and optional PDF rebuild in an isolated Python environment, use

~~~sh
python -m pip install sympy==1.14.0
python -B algebra.py
python -m pip install pypandoc_binary==1.17 typst==0.15.2
python -B compile_paper.py
~~~

The last command writes both PDFs. Use it on a copy to preserve release hashes. The layout uses Libertinus Serif, Arial, Microsoft YaHei and Noto Serif SC with SimSun as a fallback. Font substitution and compiler versions can change pagination. No font files are distributed separately.

## Data conventions · 数据口径

- [triangle.csv](data/triangle.csv) contains 96 exact-formula predictions evaluated through reconstructed rates. [large_drive.csv](data/large_drive.csv) contains 45 trial gaps and ratios to the predicted leading term. The trials test the construction.
- [fixed_affinity.csv](data/fixed_affinity.csv) stores rates in edge order starting at zero. The reverse column on edge $i$ gives the jump from $i+1$ to $i$. Affinities in these tables are targets before decimal rounding.
- [witness40.csv](data/witness40.csv) contains the rounded rational rates. [exact_witnesses.json](data/exact_witnesses.json) stores fractions as strings. Keys 7 and 40 contain the uncorrected rational results. Key 40_at_exact_A7 gives outward rational enclosures after adjusting the first forward rate to impose $A=7$ exactly.
- [coefficients.csv](data/coefficients.csv) gives the full integer coefficients of $\mathcal P/W_t^4$ before the illustrative division by 786432 in Appendix A.

四十态 CSV 的有限小数仅给出接近 7 的亲和力。恰好 $A=7$ 的构造保留其余 79 个速率，并取 $f_0=e^7\prod_i w_i/\prod_{i>0} f_i$。有理区间证书给出 $-0.000551<S<-0.000550$。这两个例子的角色是证明存在性。全局最小值的证明见附录 B。

See [LICENSE](LICENSE) for code and research-material terms.
