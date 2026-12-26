# PC-13936 · Pair-constrained skewness after a repulsive Bose gas quench

For the [interval counting problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-013936/) I find the first three derivatives at zero counting field, **conditional on the pair-constrained Euler saddle**, including its change of velocities. I have no finite-field solution. The input is the action in [Horváth and Bertini, Eqs. (59)–(64)](https://arxiv.org/abs/2609.09139). I differentiate the on-shell action at a smooth window before taking its box limit. This assumes the saddle governs these derivatives, with a smooth perturbative branch at the homogeneous solution, and commutation of the macroscopic, smoothing and cumulant limits for the observable. The calculation does not establish those assumptions microscopically.

[Horváth and Rylands, Eqs. (28)–(31), (53)–(57)](https://arxiv.org/abs/2312.02929) already give a rapidity interpolation and finite-coupling curves. [arXiv:2411.14406](https://arxiv.org/abs/2411.14406) and [arXiv:2507.05954](https://arxiv.org/abs/2507.05954) address the hydrodynamic regime of separated ends. Here the point is to **evaluate the cubic term of the finite-ratio action itself**. Its current vertex involves two velocities and integrals between shifted endpoints. Replacing this vertex by a count of independent rays needs justification.

## Formula

Use bare energy $k^2$, coupling $c>0$, density $d$, time scaled to one and window $B=1_{[0,r]}$. Indices $i,j$ are real rapidities with measure $dk$. Products of scalar fields are pointwise, operator products include integration. Set
$$
 T_{ij}=\frac{c}{\pi(c^2+(k_i-k_j)^2)},\quad
 h=(1-T n)^{-1}1,\quad s=h/(2\pi),\quad
 \rho=sn,\quad \chi=sn(1-n),
$$
$$
 v=\frac{(1-T n)^{-1}(2k)}{h},\qquad P=(1-T n)^{-1}T .
$$
Here $n=1/(1+\eta)$ is the homogeneous filling. In the notation of Eq. (54) above at zero tilt the equivalent stable expression is
$$
 \eta(k)=\frac{k^2(1+4k^2/c^2)}
 {4d^2\,|{}_0F_1(2+2ik/c\,;\,4d/c)|^2}.
$$
This follows by factoring the leading power and gamma function from the two conjugate Bessel functions.

Put $p_i=(1-2|v_i|/r)_+$, $F_u(y)=B(y+u)+B(y-u)$ and
$$
 M(u,w)=\int F_u^2 F_w\,dy,\quad
 D_{uw}(y)=\int_{y+u-w}^{y}F_w(b)\,db,
\quad J(u,w)=\int B'(y+u)F_u(y)D_{uw}(y)\,dy.
$$
All are elementary. A primitive of $F_w$ is $[y+w]_0^r+[y-w]_0^r$, with brackets denoting clipping. Expand $F_u^2$ into the two boxes plus twice their intersection to evaluate $M$. For $J$ subtract the value of $F_u D_{uw}$ at $r-u$ from that at $-u$, taking the midpoint of each jumping factor. Indeed the coincident self-product $B' B$ is $(B^2)'/2$ under regularization, and $D$ is continuous. Other boundary coincidences occur on null rapidity sets and the expression uses the integrated limit.

Writing the expansion per length as $\sum_{m=1}^3 C_m\lambda^m/m!+o(\lambda^3)$, I obtain
$$
 C_1=d,\qquad C_2=\int \chi_i h_i^2(1+p_i)\,dk_i,
$$
$$
 \begin{split}
 C_3={}&\int\chi_i h_i^3(1-2n_i)(1+3p_i)\,dk_i\\
 &+\frac{3}{2r}\iint W_{ij}
     [ M(v_i,v_j)+4J(v_i,v_j)]\,dk_i\,dk_j,\qquad
 W_{ij}=2\pi\chi_i h_i P_{ij}\chi_j h_j .
 \end{split} \tag{1}
$$
$M$ and $J$ are bounded in absolute value by constants times $r$ (each primitive ranges over $[0,2r]$). At finite $c,d$ the dressing inverse on bounded functions exists by $\sup_k(Tn)(k)<1$, using decay at infinity and $n<1$ almost everywhere. The $k^{-4}$ filling tail makes the displayed integrals finite.

## Calculation

Use the **linear** normal coordinates $\xi=(1-nT)\delta\rho$ at the base state, so $\delta s=P\xi$ and $\delta\rho=\xi+n\delta s$. The pair constraint is exactly evenness of $\xi$ at the initial time. The cost is half the thermodynamic relative entropy integrated in space. Its quadratic term is $\int \xi^2/(4\chi)$. The final charge to first order, before division by $r$, is $\int h_i B(y+v_i)\xi_i(y,0)\,dy\,dk_i$. Projecting onto even variations gives the coefficient of $\lambda$ in the optimizer,
$$
 b_i(y)=\chi_i h_i F_{v_i}(y).
$$
This gives $C_2$ by $\int F_{v_i}^2=2r(1+p_i)$. At order three the unknown second-order optimizer cancels by stationarity of the quadratic optimization.

For the entropy part take the third directional derivative of $s\log s-\rho\log\rho-(s-\rho)\log(s-\rho)$. It equals
$$
 (1-2n)\xi^3/\chi^2+3\xi^2(P\xi)/(s\chi).
$$
Insert $b$ and multiply by $1/(2r)$. Since $\int F_u^3=2r+6(r-2|u|)_+$ this gives the first line of (1) and its $M$ term.

For the current part let $f=\rho v$. The local equations are $s=1/(2\pi)+T\rho$ and $sf=\rho(k/\pi+Tf)$. Expanding the latter product to second order gives
$$
 [(1-nT)\delta f]_i=
 v_i\xi_i+Q_i,\qquad
 Q_i=\frac{\xi_i}{s_i}\int P_{ij}(v_j-v_i)\xi_j\,dk_j
$$
through quadratic order. In particular the linear flux is $(1-nT)^{-1}v\xi$. Solve the resulting forced transport equation with source $-\partial_x Q_i$ on the linear solution $\xi_i(x,t)=b_i(x-v_i t)$. Integrating once by parts against the transported final box gives the correction to the charge,
$$
 \int_0^1 dt\int h_i B'(y+v_i)Q_i(y+v_i t,t)\,dy\,dk_i .
$$
The factor $(v_j-v_i)\int_0^1 F_{v_j}(y+(v_i-v_j)t)\,dt$ equals $D_{v_i v_j}(y)$ even at coincident velocities. Multiplying this quadratic charge by $6/r$ gives the $J$ term of (1). The factor six comes from the extra counting field in the objective. This step retains correlations between the two ends.

The two-velocity kernel has a further exact simplification. Let $p(w)=(1-2|w|/r)_+$ and $b(u)=1_{\{2|u|<r\}}$ away from the thresholds. Then for nonzero velocities
$$
 \frac{M+4J}{2r}=1+p(w)+b(u)\left[1+p(w)+\operatorname{sgn}(uw)(p(w)-1)\right]. \tag{2}
$$
Indeed put $I(a,b)=\int_a^b F_w(y)\,dy$. For $u>0$, symmetry about the midpoint gives $M=2I(-u,r-u)+2b(u)I(u,r-u)$ and $J=I(-w,-u)/2+(1/2+b(u))I(w,u)$. The sum becomes $2I(-w,r-w)+2b(u)I(w,r-w)$. The first integral equals $r(1+p(w))$. The second equals $2rp(w)$ for $w>0$ and $2r$ for $w<0$. Reflection of both velocities proves the other case.

There is a strict analytic test of the local allocation in the table. Denote the comparator by $C_3^{\rm loc}$. Then
$$
 \lim_{r\to\infty}r(C_3-C_3^{\rm loc})=
 6\iint_{v_i v_j<0}W_{ij}(|v_i|+|v_j|)\,dk_i\,dk_j>0 .
$$
In fact $W$ is symmetric. Symmetrize the difference of the two kernels. When $2\max(|u|,|w|)<r$ the difference is zero for equal signs and $6(|u|+|w|)/r$ for opposite signs. Otherwise both kernels are bounded and $r\le2\max(|u|,|w|)$. Dominated convergence applies since the filling has finite first moment and $v-2k$ is bounded (use $vh=2k+(1-Tn)^{-1}T(2kn)$ and boundedness of $k(T\rho)(k)$). Strict positivity follows from the positive bare kernel and opposite velocities at large opposite rapidities. This is a difference between two prescriptions within hydrodynamics.

## Checks and numerical prediction

For a nonzero pair of velocities and $r$ sufficiently small, the shifted boxes of opposite signs are disjoint for each fixed velocity. Except at coincident shifts $M=0$ and $J=r/2$ in this limit, as follows by evaluating the primitive at the two endpoints. For $r$ large, $M/r\to8$ and $J/r\to0$. Thus the mixed factor in (1) tends to $3$ and $12$ respectively. In the impenetrable limit $P$ drops out, $n=4d^2/(k^2+4d^2)$, $v=2k$, and direct integration with $a=r/(8d)$ gives
$$
 C_3=\frac d4+\frac{3d}{2\pi}
 \left[\arctan a+\frac{a}{1+a^2}-\frac{2\log(1+a^2)}a\right].
$$
This agrees with the free interpolation in Eq. (57).

Here are values at $c=d=1$. The last column is a **specified comparator** obtained by replacing $3(M+4J)/(2r)$ by $3(1+3p_i)$, i.e. allocating the mixed stationary thermodynamic derivative to one rapidity and interpolating locally. The allocation of a double integral is consequential. I do not identify this comparator with every convention for Eq. (29).

| $r$ | $C_2$ | $C_3$ from (1) | local interpolation |
|---:|---:|---:|---:|
| 1 | 0.500322 | 0.248764 | 0.248391 |
| 4 | 0.574773 | 0.159855 | 0.103991 |
| 8 | 0.753809 | 0.452858 | 0.382866 |
| 16 | 0.874107 | 0.718150 | 0.679705 |

Run `python -B -I -X utf8 check.py` with NumPy, SciPy and threadpoolctl. The [output](check_output.txt) compares three tangent-mapped quadratures split at zero and the two overlap thresholds. The separate entropy and current pieces converge more slowly than their sum. Checks include directly perturbed nonlinear flux solves, split-time integrals, the free expression and the thermodynamic sum rules $d,d/2,d/4$. Refinement is an empirical check. No microscopic error estimate or solution at nonzero counting field is asserted.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1, threadpoolctl 3.6.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
