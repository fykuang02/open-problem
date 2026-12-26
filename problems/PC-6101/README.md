# PC-6101 · The finite-step longitudinal pole and the weight of the uniform source

**Conditional result.** At the stationary $R$-step saddle of the truncated replica theory the growing part of the response has a pole in a *longitudinal* direction with source weight of order $1/R$. I compute the exact finite-$R$ response and its joint small-momentum, large-$R$ limit. A positive stabilizing correction with a gap comparable to $R^{-2}$ gives order $R$ in the periodic uniform mode. Corrections of the same norm can give much larger responses when the residual gap is smaller. I give a test for whether that softening is visible to this source. This leaves the self-energy of the short-range model undetermined.

[Moore](https://arxiv.org/pdf/2103.02973) posed the competing estimates. [De Dominicis et al.](https://arxiv.org/pdf/cond-mat/0408088) derived the continuum $1/p$ singularity. The [previous analysis of PC-6101](https://github.com/OpenRSI-Foundation/physics-commons/issues/7504) supplies an alternative continuum inversion, including a field crossover and the distinction between a window and a periodic box. It mentions the heuristic $N^{1/6}$ for the periodic case. Here I keep the discrete stationary hierarchy through the **inversion at zero momentum** and examine which corrections would justify such a power. The saddle comes from [De Dominicis and Di Francesco, Eqs. (2.5)–(2.7)](https://arxiv.org/pdf/cond-mat/0301066). The finite-step motivation is [Aspelmeier et al., Sec. 2 and Appendix A](https://arxiv.org/pdf/0711.3445), who estimate stabilization in SK. Their estimate for a replicon self-energy does not specify the longitudinal operator here.

## 1. Which matrix is being inverted?

Adopt the question's relation between the growing part of the third derivative and the connected $G$ sum in a fixed sector. In the positive-overlap RSB prescription, consider the uniform pair source for the fluctuation matrix indexed by unordered replica pairs. For a fixed pair, the numbers of pairs coinciding, sharing one index and sharing none are $1,2(n-2),(n-2)(n-3)/2$. As $n\to0$ the row sum therefore weights the three pair averages by $1,-4,3$. This is the longitudinal combination in the question. Block permutation symmetry restricts the response to vectors constant on levels, as in the previous analysis. I consider only this connected fluctuation response, assuming no additional growing term from changing the sector or from disconnected saddle averages.

Use $u,w>0$, $0<4u\tau<w^2$, and the truncated cubic and quartic normalization in which the zero-source equations for increasing step values $q_r$ and level weights $m_r=x_{r+1}-x_r$ are
$$
 F_r=-2\tau q_r+w\left(2\bar q q_r+\sum_{j<r}m_j(q_r-q_j)^2\right)
       -\frac{2u}{3}q_r^3=0,\qquad \bar q=\sum_{j=0}^R m_j q_j.
$$
These are the zero-replica Parisi product equations. Take the discrete branch with $q_0=0$,
$$
 q_r=r h,\quad h=Q/R,\quad
 \tau-wQ+u(1-1/(6R^2))Q^2=0,
 \quad x_r=(u/w)(2r-1)h\quad(1\le r\le R),
$$
where $Q$ is the smaller root and $x_0=0,\ x_{R+1}=1$. Here $h$ denotes a step height, never the magnetic field. In particular $Q<w/(2u)$, $m_0=u h/w$, the interior weights equal $2m_0$, and $m_R>m_0$. Substitution gives $\bar q=Q-uQ^2/w$ and $\sum_{j<r}m_j(q_r-q_j)^2=(u h^3/w)(2r^3+r)/3$, hence $F_r=0$.

Differentiate with respect to the overlap entries at fixed hierarchy. Off-diagonal entries are $2w m_j\min(q_r,q_j)$. After including that kernel also on the diagonal the remaining diagonal is
$$
 -2\tau-2u q_r^2+2w\left(\bar q+\sum_{j<r}m_j(q_r-q_j)\right)
 =-u h^2/3,
$$
since the sum is $u q_r^2/w$. In the orthonormal level basis put $v_r=\sqrt{m_r}$, $s=u h^2$, and write the inverse propagator, first allowing a scalar correction $\Sigma$,
$$
 A=s b I+K,\qquad b=(p^2+\Sigma)/s-1/3,\qquad
 K_{rj}=2w v_r v_j\min(q_r,q_j),\qquad \chi=v^T A^{-1}v.
$$
In this expression $p^2$ is a spatial Laplacian eigenvalue. Level 0 decouples with eigenvalue $s b$ and residue $m_0$. On levels $1,\ldots,R$, the matrix $\min(r,j)$ factors as a lower triangular sum operator times its transpose. The inverse sum operator is first differencing of norm at most 2, so $K$ there is bounded below by $2w h m_0/4=s/2$. Thus even at the bare $p=0$ there is exactly one negative eigenvalue in this block including level 0. The uncorrected inverse at that point is a formal saddle diagnostic, not a stable covariance.

## 2. Exact transfer formula

For $b\ge-1/3$, $b\ne0$, set $y_r=s b (A^{-1}v)_r/v_r$, $a=2w m_R/(u h)>2$. The equations are
$$
 y_0=1,\quad b(2y_r-y_{r-1}-y_{r+1})+4y_r=0\quad(1\le r<R),
 \qquad b(y_R-y_{R-1})+a y_R=0 .
$$
They follow by taking second differences of the minimum kernel and a backward difference at $R$. The $r=1$ row of the original system gives the response, including the decoupled component,
$$
 w h\,\chi=\frac1b+\frac{1-y_1}{2},\qquad
 y_1=\frac{\lambda+\kappa\lambda^{2R-2}}{1+\kappa\lambda^{2R-1}},
\quad
 \lambda=\frac{b}{(1+\sqrt{1+b})^2},\qquad
 \kappa=\frac{b-(b+a)\lambda}{b+a-b\lambda}.
$$
Indeed the recurrence has solutions proportional to $\lambda^r+\kappa\lambda^{2R-1-r}$ after imposing the last boundary. This includes $R=1$.

Since $|\lambda|<1$, $|\kappa|<1$ (the denominator plus and minus the numerator are $(a+2b)(1-\lambda)$ and $a(1+\lambda)$), the joint crossover is
$$
 \left|w h\,\chi-\frac{\sqrt{1+b}}{b}\right|
 \le \frac{(1-\lambda^2)|\lambda|^{2R-2}}{2(1-|\lambda|^{2R-1})}.
$$
In particular the bare zero mode has $w h\,\chi\to-\sqrt6$. It encounters a pole at $p^2=s/3$ on the way to the continuum regime. For $s\ll p^2+\Sigma\ll1$ with $p^2+\Sigma\to0$ the response is asymptotic to $\sqrt u/(w\sqrt{p^2+\Sigma})$. The error is relatively small because $R/\sqrt b\to\infty$ and $1-\lambda^2=O(1/\sqrt b)$.

## 3. What stabilization would suffice?

At zero momentum allow a general symmetric correction $E$ to $K-s I/3$. If in the quadratic form order
$$
 c s I\ \preceq\ E-s I/3\ \preceq\ C s I,\qquad 0<c<C<\infty
$$
uniformly, inverse monotonicity and the transfer formula at $b=c,C$ give $\chi=\Theta(R)$. This condition suffices even for mixing among levels. If $R\asymp L^{d/6}$ as in the SK-motivated hypothesis, this gives $L^{d/6}$ in the periodic zero mode. The assumption on $E$ is substantial. A scalar correction $s(1/3+\delta_R)$ with $\delta_R\downarrow0$ has the same order of norm yet gives $\chi\sim1/(w h\delta_R)$. Rounding a nearly marginal hierarchy could thus matter.

A small residual gap alone is also insufficient. Partition a corrected positive matrix and source at level 0 as
$$
 A=\begin{pmatrix}D&z^T\\z&C_1\end{pmatrix},\qquad v=(v_0,v_+).
$$
The exact extra term over $v_+^T C_1^{-1}v_+$ is
$$
 \frac{(v_0-z^T C_1^{-1}v_+)^2}{D-z^T C_1^{-1}z}.
$$
For example take $C_1=K_{++}+sI$ and the unit vector $e_1$ of level 1. Choose
$$
 z=\frac{v_0 e_1}{e_1^T C_1^{-1}v_+},\qquad
 D=z^T C_1^{-1}z+\delta_R s .
$$
The denominator in the definition of $z$ is $v_1 y_1/s$ at $b=1$, with $y_1$ tending to a positive number. Hence $\|z\|=O(s)$ and $D=O(s)$ for $0<\delta_R\le1$. The residual Schur complement is arbitrarily small but the extra response is exactly zero and $\chi=\Theta(R)$. The smallest eigenvalue is comparable to $\delta_R s$ by block triangular elimination with $\|C_1^{-1}z\|=O(1)$. This is a linear-algebra obstruction to inferring the exponent from a gap. The example does not assert that such a correction is generated by replica diagrams.

## 4. Spatial boundary conditions and scope

For an explicit contrast, keep the same spatially homogeneous hierarchy and the two-sided correction bound mode by mode, and impose Dirichlet conditions on the **fluctuation field** in a cube. The uniform response is the weighted average of modal responses, with weights the squared projections of a unit constant onto Laplacian eigenvectors. The first eigenvalue is $4d\sin^2(\pi/(2(L+1)))$ and its weight tends to $(8/\pi^2)^d$ by summing the first sine in each direction. For $R\gg L$, the first mode gives a lower bound of order $L$, and the scalar comparison at the lowest momentum bounds all modes above by order $L$. Thus the same correction assumption gives $\Theta(L)$ for this boundary model. With periodic conditions the constant projects exclusively onto the zero mode. A boundary that selects a spin sector need not implement these Dirichlet fluctuation conditions.

The $L^4$ transfer uses a different, intergroup observable with the metastate average taken before squaring, as in [Read](https://arxiv.org/pdf/1407.4136). Its $p^{-4}$ singularity supplies neither the longitudinal source residue nor its stabilization. The conditional powers above are for the equilibrium connected combination only. Proving which applies to the microscopic selected sector would require deriving its effective hierarchy, correction and boundary couplings and controlling additional infrared terms.

[check.py](check.py) differentiates the unsimplified saddle by complex steps, solves the resulting full longitudinal matrices and checks the transfer formula on both sides of the pole. It also verifies the mixed-residue cancellation and sine projection. [Recorded output](check_output.txt) shows the crossover and residual tests.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
